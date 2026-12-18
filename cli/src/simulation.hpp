#pragma once
/// @file
/// @brief Run driver of the command-line application.

#include <ostream>

#include "cfd/io/run_config.hpp"

namespace cfd::cli {

/// @brief Build the mesh, initialize and advance the flow to the end time,
///        writing snapshots, a `.pvd` collection and `diagnostics.csv`.
///
/// Snapshots: the initial state, every `write_every` steps, and the final state
/// if not already written. Progress, mesh statistics and warnings go to `log`.
/// @throws std::exception subclasses for invalid geometry, inadmissible states
///         and I/O failures; output written so far is kept.
void run_simulation(const io::RunConfig& config, std::ostream& log);

}  // namespace cfd::cli
