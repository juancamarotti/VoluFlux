#pragma once
/// @file
/// @brief Local formulas of the Spalart-Allmaras turbulence model.

namespace cfd::fluid::incompressible {

/// @brief Spalart-Allmaras one-equation turbulence model, fully turbulent form
///        (without the trip and `f_t2` terms):
///
/// `∂ν̃/∂t + ∇·(u ν̃) = c_b1 S̃ ν̃ − c_w1 f_w (ν̃/d)² + (1/σ)[∇·((ν+ν̃)∇ν̃) + c_b2 |∇ν̃|²]`
///
/// with the wall distance d and the eddy viscosity `ν_t = ν̃ f_v1(ν̃/ν)`. This
/// class holds what depends on one cell only; IncompressibleSolver does the transport.
class SpalartAllmaras {
public:
    static constexpr double kSigma = 2.0 / 3.0;   ///< σ, diffusion.
    static constexpr double kKappa = 0.41;        ///< κ, von Kármán constant.
    static constexpr double kCb1 = 0.1355;        ///< c_b1, production.
    static constexpr double kCb2 = 0.622;         ///< c_b2, diffusion.
    static constexpr double kCv1 = 7.1;           ///< c_v1, viscous damping.
    static constexpr double kCw2 = 0.3;           ///< c_w2, wall destruction.
    static constexpr double kCw3 = 2.0;           ///< c_w3, wall destruction.
    /// c_w1, chosen so that production, diffusion and destruction balance in the log layer.
    static constexpr double kCw1 = kCb1 / (kKappa * kKappa) + (1.0 + kCb2) / kSigma;

    /// @brief Model for a fluid of kinematic viscosity `nu`.
    /// @throws std::invalid_argument unless `nu` is positive and finite.
    explicit SpalartAllmaras(double nu);

    /// @brief Eddy viscosity ν_t of the working variable `nu_tilde` (≥ 0).
    double EddyViscosity(double nu_tilde) const noexcept;

    /// @brief Modified vorticity S̃ = Ω + ν̃ f_v2/(κd)², kept above 0.3 Ω.
    /// @param nu_tilde Working variable (≥ 0).
    /// @param vorticity Magnitude Ω of the vorticity.
    /// @param distance Distance d to the nearest wall (> 0, may be infinite).
    double ModifiedVorticity(double nu_tilde, double vorticity, double distance) const noexcept;

    /// @brief Production c_b1 S̃ ν̃ (≥ 0). Parameters as in ModifiedVorticity().
    double Production(double nu_tilde, double vorticity, double distance) const noexcept;

    /// @brief Destruction divided by ν̃: c_w1 f_w ν̃/d² (≥ 0), a rate that the
    ///        solver treats implicitly. Parameters as in ModifiedVorticity().
    double DestructionRate(double nu_tilde, double vorticity, double distance) const noexcept;

private:
    double nu_;
};

}  // namespace cfd::fluid::incompressible
