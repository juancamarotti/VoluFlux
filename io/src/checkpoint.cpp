#include "cfd/io/checkpoint.hpp"

#include <algorithm>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace cfd::io {
namespace {

constexpr const char* kFormat = "VoluFlux-checkpoint-1";
constexpr const char* kCompressible = "compressible_euler";
constexpr const char* kIncompressible = "incompressible_navier_stokes";

/// A number that changes with the cells: areas weighted with their position in the list and in space.
double mesh_fingerprint(const ModelPart& part) {
    double sum = 0.0, weight = 1.0;
    for (CellId id : part.CellIds()) {
        const Cell& c = part.GetCell(id);
        sum += c.Area() * (weight + 0.7 * c.Centroid()[0] + 0.3 * c.Centroid()[1]);
        weight += 1e-3;
    }
    return sum;
}

}  // namespace

Checkpoint::Checkpoint(const fluid::compressible::FluidSolution& solution, Snapshots snapshots)
    : solver_(kCompressible),
      step_(solution.Step()),
      time_(solution.Time()),
      mesh_(mesh_fingerprint(solution.Part())),
      snapshots_(std::move(snapshots)) {
    values_.reserve(4 * solution.Field().Size());
    for (const auto& U : solution.Field().Values()) values_.insert(values_.end(), U.begin(), U.end());
}

Checkpoint::Checkpoint(const fluid::incompressible::IncompressibleSolution& solution, Snapshots snapshots)
    : solver_(kIncompressible),
      step_(solution.Step()),
      time_(solution.Time()),
      mesh_(mesh_fingerprint(solution.Part())),
      snapshots_(std::move(snapshots)) {
    const auto u = solution.VelocityField().Values();
    const auto p = solution.PressureField().Values();
    const auto q = solution.FaceVelocityField().Values();
    values_.reserve(2 * u.size() + p.size() + q.size());
    for (const Vec2& v : u) values_.insert(values_.end(), v.begin(), v.end());
    values_.insert(values_.end(), p.begin(), p.end());
    values_.insert(values_.end(), q.begin(), q.end());
    // The turbulence variable only if a model uses it.
    const auto t = solution.TurbulenceField().Values();
    if (std::any_of(t.begin(), t.end(), [](double v) { return v != 0.0; })) values_.insert(values_.end(), t.begin(), t.end());
}

Checkpoint::Checkpoint(const std::filesystem::path& file) {
    std::ifstream in(file, std::ios::binary);
    if (!in) throw std::runtime_error(file.string() + ": no saved state to continue from");
    const auto fail = [&] { throw std::runtime_error(file.string() + ": not a valid saved state"); };
    std::string format;
    std::size_t snapshots = 0, values = 0;
    in >> format >> solver_ >> step_ >> time_ >> mesh_ >> snapshots >> values;
    if (!in || format != kFormat) fail();
    for (std::size_t k = 0; k < snapshots; ++k) {
        std::pair<double, std::string> s;
        if (!(in >> s.first >> s.second)) fail();
        snapshots_.push_back(std::move(s));
    }
    in.get();  // the line end before the binary block
    const auto start = in.tellg();
    if (!in || std::filesystem::file_size(file) - static_cast<std::uintmax_t>(start) != values * sizeof(double)) fail();
    values_.resize(values);
    in.read(reinterpret_cast<char*>(values_.data()), static_cast<std::streamsize>(values * sizeof(double)));
    if (!in) fail();
}

void Checkpoint::Write(const std::filesystem::path& file) const {
    const std::filesystem::path temporary = file.string() + ".tmp";
    {
        std::ofstream out(temporary, std::ios::binary);
        out.precision(std::numeric_limits<double>::max_digits10);
        out << kFormat << ' ' << solver_ << ' ' << step_ << ' ' << time_ << ' ' << mesh_ << ' ' << snapshots_.size() << ' '
            << values_.size() << '\n';
        for (const auto& [time, name] : snapshots_) out << time << ' ' << name << '\n';
        out.write(reinterpret_cast<const char*>(values_.data()),
                  static_cast<std::streamsize>(values_.size() * sizeof(double)));
        out.close();
        if (!out) throw std::runtime_error(temporary.string() + ": write failed");
    }
    std::filesystem::rename(temporary, file);
}

void Checkpoint::Require(const std::string& solver, const ModelPart& part, std::size_t values) const {
    if (solver_ != solver)
        throw std::runtime_error("cannot continue: the saved state is from solver '" + solver_ + "', not '" + solver + "'");
    if (values_.size() != values || mesh_ != mesh_fingerprint(part))
        throw std::runtime_error("cannot continue: the saved state belongs to another grid or solid");
}

void Checkpoint::Restore(fluid::compressible::FluidSolution& solution) const {
    const auto& ids = solution.Part().CellIds();
    Require(kCompressible, solution.Part(), 4 * ids.size());
    for (std::size_t i = 0; i < ids.size(); ++i) std::copy_n(&values_[4 * i], 4, solution.State(ids[i]).begin());
    solution.ResumeAt(time_, step_);
}

void Checkpoint::Restore(fluid::incompressible::IncompressibleSolution& solution) const {
    const auto u = solution.VelocityField().Values();
    const auto p = solution.PressureField().Values();
    const auto q = solution.FaceVelocityField().Values();
    const auto t = solution.TurbulenceField().Values();
    const std::size_t laminar = 2 * u.size() + p.size() + q.size();
    const bool turbulent = values_.size() == laminar + t.size();
    Require(kIncompressible, solution.Part(), turbulent ? values_.size() : laminar);
    const double* value = values_.data();
    for (Vec2& v : u) {
        std::copy_n(value, 2, v.begin());
        value += 2;
    }
    std::copy_n(value, p.size(), p.begin());
    std::copy_n(value + p.size(), q.size(), q.begin());
    if (turbulent)
        std::copy_n(value + p.size() + q.size(), t.size(), t.begin());
    else
        std::fill(t.begin(), t.end(), 0.0);
    solution.ResumeAt(time_, step_);
}

}  // namespace cfd::io
