#pragma once
/// @file
/// @brief Preparing a CSV log for a continued run.

#include <cstddef>
#include <filesystem>

namespace cfd::io {

/// @brief Drop the rows of a CSV log after step `last_step` (first column), so
///        that a run continued from there can append its rows.
/// @throws std::runtime_error if the file cannot be read or written.
void trim_log(const std::filesystem::path& file, std::size_t last_step);

}  // namespace cfd::io
