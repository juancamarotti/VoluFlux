#include "cfd/io/vtk_writer.hpp"

#include <fstream>
#include <limits>
#include <stdexcept>
#include <unordered_map>

#include "cfd/fluid/compressible/ideal_gas.hpp"

namespace cfd::io {
namespace {

/// @brief Open `file` for writing with full double precision.
std::ofstream open_output(const std::filesystem::path& file) {
    std::ofstream out(file);
    if (!out) throw std::runtime_error(file.string() + ": cannot open for writing");
    out.precision(std::numeric_limits<double>::max_digits10);
    return out;
}

/// @brief Throw if the stream failed.
void check(const std::ofstream& out, const std::filesystem::path& file) {
    if (!out) throw std::runtime_error(file.string() + ": write failed");
}

/// @brief Write the XML header, points and cell polygons of `fluid`.
void write_polygons(std::ofstream& out, const ModelPart& fluid) {
    const auto& node_ids = fluid.NodeIds();
    const auto& cell_ids = fluid.CellIds();
    std::unordered_map<NodeId, std::size_t> point_index;
    point_index.reserve(node_ids.size());
    for (std::size_t k = 0; k < node_ids.size(); ++k) point_index.emplace(node_ids[k], k);

    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n"
        << "<UnstructuredGrid>\n<Piece NumberOfPoints=\"" << node_ids.size() << "\" NumberOfCells=\""
        << cell_ids.size() << "\">\n";

    out << "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (NodeId id : node_ids) {
        const Vec2& x = fluid.GetNode(id).Coordinates();
        out << x[0] << ' ' << x[1] << " 0\n";
    }
    out << "</DataArray>\n</Points>\n<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for (CellId id : cell_ids) {
        for (NodeId n : fluid.GetCell(id).NodeIds()) out << point_index.at(n) << ' ';
        out << '\n';
    }
    out << "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    std::size_t offset = 0;
    for (CellId id : cell_ids) out << (offset += fluid.GetCell(id).NodeIds().size()) << '\n';
    out << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (std::size_t k = 0; k < cell_ids.size(); ++k) out << "7\n";  // VTK_POLYGON
    out << "</DataArray>\n</Cells>\n";
}

/// @brief Write a scalar DataArray of `n` values given by `value(k)`.
template <class F>
void write_scalar(std::ofstream& out, const char* name, std::size_t n, F&& value) {
    out << "<DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";
    for (std::size_t k = 0; k < n; ++k) out << value(k) << '\n';
    out << "</DataArray>\n";
}

/// @brief Write fluid fraction, cell ID and cell kind, and close the file.
void write_cell_info(std::ofstream& out, const ModelPart& fluid, const fv::CartesianGrid& grid) {
    const auto& cell_ids = fluid.CellIds();
    write_scalar(out, "fluid_fraction", cell_ids.size(),
                 [&](std::size_t k) { return grid.FluidFraction(fluid.GetCell(cell_ids[k])); });
    out << "<DataArray type=\"Int64\" Name=\"cell_id\" format=\"ascii\">\n";
    for (CellId id : cell_ids) out << id << '\n';
    out << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"cell_kind\" format=\"ascii\">\n";
    for (CellId id : cell_ids) out << (fluid.GetCell(id).Kind() == CellKind::Cut ? 1 : 0) << '\n';
    out << "</DataArray>\n</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
}

}  // namespace

void write_vtu(const std::filesystem::path& file, const ModelPart& fluid, const fluid::compressible::FluidSolution& solution,
               double gamma, const fv::CartesianGrid& grid) {
    const auto& cell_ids = fluid.CellIds();
    std::vector<fluid::compressible::Primitive> W;
    W.reserve(cell_ids.size());
    for (CellId id : cell_ids) W.push_back(fluid::compressible::to_primitive(solution.State(id), gamma));

    std::ofstream out = open_output(file);
    write_polygons(out, fluid);
    out << "<CellData Scalars=\"density\" Vectors=\"velocity\">\n";
    const auto scalar = [&](const char* name, auto&& value) {
        out << "<DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";
        for (std::size_t k = 0; k < cell_ids.size(); ++k) out << value(k) << '\n';
        out << "</DataArray>\n";
    };
    scalar("density", [&](std::size_t k) { return W[k].rho; });
    out << "<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (const fluid::compressible::Primitive& w : W) out << w.u << ' ' << w.v << " 0\n";
    out << "</DataArray>\n";
    scalar("pressure", [&](std::size_t k) { return W[k].p; });
    scalar("total_energy_density", [&](std::size_t k) { return solution.State(cell_ids[k])[3]; });
    write_cell_info(out, fluid, grid);
    check(out, file);
}

void write_vtu(const std::filesystem::path& file, const ModelPart& fluid,
               const fluid::incompressible::IncompressibleSolution& solution, std::span<const double> divergence,
               const fv::CartesianGrid& grid, std::span<const double> eddy_viscosity) {
    const auto& cell_ids = fluid.CellIds();
    if (divergence.size() != cell_ids.size()) throw std::invalid_argument("write_vtu: divergence size mismatch");
    if (!eddy_viscosity.empty() && eddy_viscosity.size() != cell_ids.size())
        throw std::invalid_argument("write_vtu: eddy viscosity size mismatch");
    std::ofstream out = open_output(file);
    write_polygons(out, fluid);
    out << "<CellData Scalars=\"pressure\" Vectors=\"velocity\">\n";
    out << "<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (CellId id : cell_ids) out << solution.Velocity(id)[0] << ' ' << solution.Velocity(id)[1] << " 0\n";
    out << "</DataArray>\n";
    write_scalar(out, "pressure", cell_ids.size(), [&](std::size_t k) { return solution.Pressure(cell_ids[k]); });
    write_scalar(out, "divergence", cell_ids.size(), [&](std::size_t k) { return divergence[k]; });
    if (!eddy_viscosity.empty())
        write_scalar(out, "eddy_viscosity", cell_ids.size(), [&](std::size_t k) { return eddy_viscosity[k]; });
    write_cell_info(out, fluid, grid);
    check(out, file);
}

void write_pvd(const std::filesystem::path& file, const std::vector<std::pair<double, std::string>>& snapshots) {
    std::ofstream out = open_output(file);
    out << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\">\n<Collection>\n";
    for (const auto& [time, name] : snapshots)
        out << "<DataSet timestep=\"" << time << "\" part=\"0\" file=\"" << name << "\"/>\n";
    out << "</Collection>\n</VTKFile>\n";
    check(out, file);
}

}  // namespace cfd::io
