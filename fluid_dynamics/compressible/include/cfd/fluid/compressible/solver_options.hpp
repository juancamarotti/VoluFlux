#pragma once
/// @file
/// @brief Numerical choices of CompressibleEulerSolver.

#include "cfd/fluid/compressible/flux_scheme.hpp"
#include "cfd/fluid/compressible/wall_pressure_model.hpp"

namespace cfd::fluid::compressible {

/// @brief State used on each side of a face.
enum class Reconstruction {
    Constant,  ///< Cell average (first order in space).
    Linear,    ///< Least-squares gradient of the primitive variables with the
               ///< Barth-Jespersen limiter (second order in smooth regions).
};

/// @brief Time integrator of CompressibleEulerSolver::Advance().
enum class TimeIntegrator {
    ForwardEuler,  ///< One stage, first order.
    SspRk2,        ///< Two-stage strong-stability-preserving Runge-Kutta (Heun), second order.
};

/// @brief Numerical choices of CompressibleEulerSolver; the defaults are the
///        first-order scheme of the specification.
struct SolverOptions {
    FluxScheme flux = FluxScheme::Rusanov;                  ///< Internal and far-field faces.
    WallPressureModel wall_pressure = WallPressureModel::Reflected;  ///< Slip-wall pressure p*.
    Reconstruction reconstruction = Reconstruction::Constant;       ///< Face states.
    TimeIntegrator integrator = TimeIntegrator::ForwardEuler;       ///< Time stepping.
};

}  // namespace cfd::fluid::compressible
