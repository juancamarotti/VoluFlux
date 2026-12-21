#pragma once
/// @file
/// @brief Physical and numerical parameters of IncompressibleSolver.

#include <cstddef>

namespace cfd::fluid::incompressible {

/// @brief Physical and numerical parameters of IncompressibleSolver.
struct IncompressibleOptions {
    /// @brief Face values of the convected velocity.
    enum class Convection {
        Upwind,  ///< First order: the upwind cell value.
        Linear   ///< Second order: upwind cell value plus its limited least-squares gradient.
    };
    /// @brief Time integration of the predictor-projection step.
    enum class TimeIntegrator {
        ForwardEuler,  ///< One predictor and projection per step (first order).
        SspRk2         ///< Two-stage strong-stability-preserving Runge-Kutta (Heun), two projections per step.
    };
    /// @brief Preconditioner of the conjugate-gradient pressure solve.
    enum class PressurePreconditioner {
        Multigrid,          ///< AlgebraicMultigrid: iterations nearly independent of the grid size.
        IncompleteCholesky  ///< IncompleteCholesky: cheaper iterations, but more of them on finer grids.
    };

    /// @brief Turbulence model.
    enum class Turbulence {
        None,            ///< Laminar flow, or everything resolved.
        SpalartAllmaras  ///< One equation for an eddy viscosity (SpalartAllmaras), integrated to the wall.
    };

    double density = 1.0;                  ///< ρ (> 0).
    double viscosity = 0.01;               ///< Kinematic viscosity ν (≥ 0).
    double pressure_tolerance = 1e-10;     ///< Relative residual of the pressure solve.
    std::size_t max_pressure_iterations = 0;  ///< Conjugate-gradient limit (0: 2 × cells + 100).
    PressurePreconditioner preconditioner = PressurePreconditioner::Multigrid;  ///< Pressure preconditioner.
    double min_cosine = 0.1;               ///< Geometry check, see ProjectionGeometry.
    /// Mass check after each step: every cell's net flux |Σ_f A_f q_f| must be
    /// at most this times the largest cell flux magnitude Σ_f A_f |q_f|.
    double mass_tolerance = 1e-8;
    /// Correct face gradients and face interpolation where the line between the
    /// cell centroids is skewed to the face (cut and merged cells; no effect on
    /// regular cells).
    bool skew_correction = true;
    Convection convection = Convection::Upwind;                    ///< Convection scheme.
    TimeIntegrator integrator = TimeIntegrator::ForwardEuler;      ///< Time integration (Linear needs SspRk2).
    Turbulence turbulence = Turbulence::None;                      ///< Turbulence model (needs ν > 0).
    /// Model variable ν̃/ν of entering and of initial fluid (> 0: from exactly 0 no
    /// turbulence can grow). 3 to 5 is usual for a flow that is turbulent from the start.
    double inflow_turbulence = 3.0;
};

}  // namespace cfd::fluid::incompressible
