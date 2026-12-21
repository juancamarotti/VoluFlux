#include "cfd/io/diagnostics_writer.hpp"

#include <limits>
#include <stdexcept>

namespace cfd::io {

DiagnosticsWriter::DiagnosticsWriter(const std::filesystem::path& file, bool append)
    : out_(file, append ? std::ios::app : std::ios::out) {
    if (!out_) throw std::runtime_error(file.string() + ": cannot open for writing");
    out_.precision(std::numeric_limits<double>::max_digits10);
    if (append) return;
    out_ << "step,time,dt,min_density,min_pressure,total_mass,force_x,force_y\n" << std::flush;
}

void DiagnosticsWriter::Append(std::size_t step, double time, double dt, const Diagnostics& d) {
    out_ << step << ',' << time << ',' << dt << ',' << d.min_density << ',' << d.min_pressure << ',' << d.total_mass << ',' << d.force_x << ',' << d.force_y
         << '\n'
         << std::flush;
    if (!out_) throw std::runtime_error("diagnostics.csv: write failed");
}

}  // namespace cfd::io
