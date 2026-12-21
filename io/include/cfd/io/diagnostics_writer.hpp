#pragma once
/// @file
/// @brief CSV log of per-step diagnostics.

#include <cstddef>
#include <filesystem>
#include <fstream>

#include "cfd/io/diagnostics.hpp"

namespace cfd::io {

/// @brief Writes `diagnostics.csv` with the header
///        `step,time,dt,min_density,min_pressure,total_mass,force_x,force_y`.
///        Rows are flushed immediately, so the file is usable after a failure.
class DiagnosticsWriter {
public:
    /// @brief Create (truncate) the file and write the header, or append to an existing file.
    /// @param file The CSV file.
    /// @param append True to continue an existing file (see trim_log()).
    /// @throws std::runtime_error if the file cannot be opened.
    explicit DiagnosticsWriter(const std::filesystem::path& file, bool append = false);

    /// @brief Append one row; `dt` is the accepted step (0 for the initial row).
    /// @throws std::runtime_error if writing fails.
    void Append(std::size_t step, double time, double dt, const Diagnostics& d);

private:
    std::ofstream out_;
};

}  // namespace cfd::io
