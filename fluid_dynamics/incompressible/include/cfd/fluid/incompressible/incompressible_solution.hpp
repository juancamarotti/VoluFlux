#pragma once
/// @file
/// @brief Velocity and pressure of an incompressible flow, stored apart from the mesh.

#include <cstddef>

#include "cfd/core/cell_field.hpp"
#include "cfd/core/face_field.hpp"
#include "cfd/core/model_part.hpp"
#include "cfd/core/types.hpp"

namespace cfd::fluid::incompressible {

class IncompressibleSolver;

/// @brief Cell-centred velocity and pressure, plus the normal velocity of
///        every face, of one root model part.
///
/// The face velocity q_f is the velocity component along the face normal
/// (Face::Normal(), pointing out of the owner). It is the transported, discretely
/// divergence-free velocity; the cell velocity is its cell-centred counterpart.
/// Boundary faces hold the normal velocity of the wall (zero: walls are
/// impermeable).
class IncompressibleSolution {
public:
    /// @brief Zero velocity and pressure on every cell and face of `fluid`.
    /// @throws std::invalid_argument if `fluid` is not a root part with frozen topology.
    explicit IncompressibleSolution(const ModelPart& fluid);

    /// @brief Cell velocity.
    /// @throws std::out_of_range for an unknown cell ID.
    Vec2& Velocity(CellId id) { return velocity_.At(id); }
    /// @copydoc Velocity(CellId)
    const Vec2& Velocity(CellId id) const { return velocity_.At(id); }

    /// @brief Cell pressure.
    /// @throws std::out_of_range for an unknown cell ID.
    double& Pressure(CellId id) { return pressure_.At(id); }
    /// @copydoc Pressure(CellId)
    double Pressure(CellId id) const { return pressure_.At(id); }

    /// @brief Normal velocity of a face, along Face::Normal().
    /// @throws std::out_of_range for an unknown face ID.
    double& FaceVelocity(FaceId id) { return face_velocity_.At(id); }
    /// @copydoc FaceVelocity(FaceId)
    double FaceVelocity(FaceId id) const { return face_velocity_.At(id); }

    /// @brief Cell velocities in `CellIds()` order.
    CellField<Vec2>& VelocityField() noexcept { return velocity_; }
    /// @copydoc VelocityField()
    const CellField<Vec2>& VelocityField() const noexcept { return velocity_; }
    /// @brief Cell pressures in `CellIds()` order.
    CellField<double>& PressureField() noexcept { return pressure_; }
    /// @copydoc PressureField()
    const CellField<double>& PressureField() const noexcept { return pressure_; }
    /// @brief Face normal velocities in `FaceIds()` order.
    FaceField<double>& FaceVelocityField() noexcept { return face_velocity_; }
    /// @copydoc FaceVelocityField()
    const FaceField<double>& FaceVelocityField() const noexcept { return face_velocity_; }

    /// @brief Working variable ν̃ of the turbulence model in `CellIds()` order
    ///        (0 without a model).
    CellField<double>& TurbulenceField() noexcept { return turbulence_; }
    /// @copydoc TurbulenceField()
    const CellField<double>& TurbulenceField() const noexcept { return turbulence_; }

    /// @brief Simulated time.
    double Time() const noexcept { return time_; }
    /// @brief Number of completed steps.
    std::size_t Step() const noexcept { return step_; }
    /// @brief Model part the solution belongs to.
    const ModelPart& Part() const noexcept { return *part_; }

    /// @brief Set time and step count of a restored state (continuing a stopped run).
    void ResumeAt(double time, std::size_t step) noexcept {
        time_ = time;
        step_ = step;
    }

private:
    friend class IncompressibleSolver;

    const ModelPart* part_;
    CellField<Vec2> velocity_;
    CellField<double> pressure_;
    FaceField<double> face_velocity_;
    CellField<double> turbulence_;
    double time_ = 0.0;
    std::size_t step_ = 0;
};

}  // namespace cfd::fluid::incompressible
