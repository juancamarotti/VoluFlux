#pragma once
/// @file
/// @brief State of a run, saved so that a stopped run can continue.

#include <cstddef>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"
#include "cfd/fluid/incompressible/incompressible_solution.hpp"

namespace cfd::io {

/// @brief Complete state of a run after a step. A run continued from it gives
///        exactly the results of a run that was never stopped.
class Checkpoint {
public:
    /// @brief (time, file name) of the snapshots written so far.
    using Snapshots = std::vector<std::pair<double, std::string>>;

    /// @brief State of a compressible run.
    Checkpoint(const fluid::compressible::FluidSolution& solution, Snapshots snapshots);
    /// @brief State of an incompressible run.
    Checkpoint(const fluid::incompressible::IncompressibleSolution& solution, Snapshots snapshots);
    /// @brief Read a file written by Write().
    /// @throws std::runtime_error if the file is missing, damaged or of another format.
    explicit Checkpoint(const std::filesystem::path& file);

    /// @brief Write the file. It is replaced only once complete, so a crash
    ///        while writing keeps the previous checkpoint.
    /// @throws std::runtime_error if writing fails.
    void Write(const std::filesystem::path& file) const;

    /// @brief Copy the state into `solution`.
    /// @throws std::runtime_error if the checkpoint is of the other solver or another mesh.
    void Restore(fluid::compressible::FluidSolution& solution) const;
    /// @copydoc Restore(fluid::compressible::FluidSolution&) const
    void Restore(fluid::incompressible::IncompressibleSolution& solution) const;

    /// @brief Number of completed steps.
    std::size_t Step() const noexcept { return step_; }
    /// @brief Snapshots written up to this state.
    const Snapshots& WrittenSnapshots() const noexcept { return snapshots_; }

private:
    /// @brief Throw unless solver and mesh match.
    void Require(const std::string& solver, const ModelPart& part, std::size_t values) const;

    std::string solver_;
    std::size_t step_ = 0;
    double time_ = 0.0;
    double mesh_ = 0.0;  ///< Fingerprint of the mesh, see mesh_fingerprint() in the source.
    Snapshots snapshots_;
    std::vector<double> values_;
};

}  // namespace cfd::io
