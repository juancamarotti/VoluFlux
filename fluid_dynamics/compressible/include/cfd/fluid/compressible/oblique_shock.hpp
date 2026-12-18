#pragma once
/// @file
/// @brief Exact attached oblique shock (θ-β-M relation) for verification.

namespace cfd::fluid::compressible {

/// @brief Weak attached oblique shock turning a uniform supersonic flow by a
/// deflection angle θ, as in front of a wedge or a compression ramp.
///
/// Solves the θ-β-M relation
/// `tan θ = 2 cot β (M² sin² β − 1) / (M² (γ + cos 2β) + 2)`
/// for the weak-shock angle β (between the Mach angle and the angle of maximum
/// deflection) and applies the normal-shock relations to `M sin β`. Angles are
/// in radians and measured from the upstream flow direction.
class ObliqueShock {
public:
    /// @brief Shock for upstream Mach number `mach`, deflection `deflection` and ratio `gamma`.
    /// @param mach Upstream Mach number, > 1.
    /// @param deflection Flow deflection θ in radians, in [0, MaxDeflection(mach, gamma)).
    /// @param gamma Ratio of specific heats, > 1.
    /// @throws std::invalid_argument for invalid input or a deflection at or above
    ///         the maximum, where the shock detaches.
    ObliqueShock(double mach, double deflection, double gamma);

    /// @brief Largest deflection with an attached shock for `mach` and `gamma`.
    /// @param mach Upstream Mach number, > 1.
    /// @param gamma Ratio of specific heats, > 1.
    /// @throws std::invalid_argument for invalid input.
    static double MaxDeflection(double mach, double gamma);

    /// @brief Shock angle β from the upstream flow direction (weak solution).
    double ShockAngle() const noexcept { return beta_; }
    /// @brief Static pressure ratio p₂ / p₁ across the shock.
    double PressureRatio() const noexcept { return pressure_ratio_; }
    /// @brief Density ratio ρ₂ / ρ₁ across the shock.
    double DensityRatio() const noexcept { return density_ratio_; }
    /// @brief Mach number behind the shock.
    double DownstreamMach() const noexcept { return downstream_mach_; }

private:
    double beta_;
    double pressure_ratio_;
    double density_ratio_;
    double downstream_mach_;
};

}  // namespace cfd::fluid::compressible
