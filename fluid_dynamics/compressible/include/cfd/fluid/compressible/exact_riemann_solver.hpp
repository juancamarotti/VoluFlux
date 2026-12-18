#pragma once
/// @file
/// @brief Exact solution of the 1D Riemann problem for the ideal-gas Euler equations.

#include "cfd/fluid/compressible/primitive.hpp"

namespace cfd::fluid::compressible {

/// @brief Exact self-similar solution of a Riemann problem in x (Toro,
///        "Riemann Solvers and Numerical Methods for Fluid Dynamics", ch. 4).
///
/// The left and right states meet at x = x0 at t = 0. The x velocity `u` is the
/// normal velocity; the tangential velocity `v` is carried unchanged on each
/// side of the contact. Used as the reference solution for verification.
class ExactRiemannSolver {
public:
    /// @brief Solve for the star region (Newton iteration on the pressure).
    /// @param left State for x < x0 (admissible).
    /// @param right State for x > x0 (admissible).
    /// @param gamma Ratio of specific heats (> 1).
    /// @throws std::invalid_argument for inadmissible states or gamma, or if the
    ///         data generate a vacuum.
    /// @throws std::runtime_error if the pressure iteration does not converge.
    ExactRiemannSolver(const Primitive& left, const Primitive& right, double gamma);

    double StarPressure() const noexcept { return p_star_; }  ///< Pressure between the nonlinear waves.
    double StarVelocity() const noexcept { return u_star_; }  ///< Contact velocity.

    /// @brief State at similarity coordinate `xi = (x - x0) / t`.
    Primitive Sample(double xi) const;

private:
    /// @brief Pressure function f_K(p) of one side and its derivative.
    void PressureFunction(double p, const Primitive& s, double c, double& f, double& df) const;

    Primitive left_, right_;
    double gamma_;
    double c_left_, c_right_;  ///< Sound speeds of the initial states.
    double p_star_ = 0.0, u_star_ = 0.0;
};

}  // namespace cfd::fluid::compressible
