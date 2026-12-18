#pragma once
/// @file
/// @brief Reading and validating run configuration files.

#include <filesystem>
#include <string>

#include "cfd/io/run_config.hpp"

namespace cfd::io {

/// @brief Read and validate a JSON run configuration.
///
/// Relative output directories are resolved against the directory containing
/// `file`. Unknown keys and unknown names (solver, flux, integrator, boundary
/// and initial-condition types) are rejected.
/// @throws ConfigError if the file cannot be read or is invalid; the message
///         names the file and the JSON path.
RunConfig load_run_config(const std::filesystem::path& file);

/// @brief Validate JSON text; relative output paths are resolved against `base_dir`.
/// @throws ConfigError for malformed or invalid content.
RunConfig parse_run_config(const std::string& json_text, const std::filesystem::path& base_dir);

}  // namespace cfd::io
