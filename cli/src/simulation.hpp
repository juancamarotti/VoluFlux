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
/// if not already written. With each snapshot the complete state goes to
/// `checkpoint.bin`, from which a run can continue. Progress, mesh statistics and warnings go to `log`.
/// @param config The run.
/// @param log Receives the messages.
/// @param resume Continue from `checkpoint.bin` in the output directory. Grid,
///        solid and solver must be the same; the end time may be later.
/// @throws std::exception subclasses for invalid geometry, inadmissible states
///         and I/O failures; output written so far is kept.
void run_simulation(const io::RunConfig& config, std::ostream& log, bool resume = false);

/// @brief End the run after the current step, with a snapshot and a checkpoint.
///        May be called from a signal handler.
void request_stop() noexcept;

}  // namespace cfd::cli
