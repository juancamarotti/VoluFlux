#pragma once
/// @file
/// @brief Exception for invalid run configurations.

#include <stdexcept>
#include <string>

/// @brief Configuration parsing and result output (VTK, CSV).
namespace cfd::io {

/// @brief Thrown for unreadable, malformed or invalid configuration files.
///        The message starts with the JSON path of the offending entry,
///        e.g. `solver.flux: unknown value 'hllc' (expected: rusanov)`.
class ConfigError : public std::runtime_error {
public:
    /// @brief Create the exception with a diagnostic message.
    explicit ConfigError(const std::string& what) : std::runtime_error(what) {}
};

}  // namespace cfd::io
