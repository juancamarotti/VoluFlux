#include "cfd/fluid/fluxes.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "cfd/fluid/ideal_gas.hpp"
#include "cfd/fluid/inadmissible_state.hpp"

namespace cfd::fluid {
namespace {

/// @brief Throw std::invalid_argument unless `n` has unit length.
void require_unit(const Vec2& n) {
    if (!(std::fabs(norm(n) - 1.0) <= 1e-12)) {
        std::ostringstream s;
        s << "face normal (" << n[0] << ", " << n[1] << ") is not a unit vector";
        throw std::invalid_argument(s.str());
    }
}

/// @brief Physical normal flux of an already converted state.
Conserved flux_of(const Conserved& U, const Primitive& W, const Vec2& n) {
    const double un = W.u * n[0] + W.v * n[1];
    return {U[0] * un, U[1] * un + W.p * n[0], U[2] * un + W.p * n[1], (U[3] + W.p) * un};
}

}  // namespace

Conserved normal_flux(const Conserved& U, const Vec2& n, double gamma) {
    require_unit(n);
    return flux_of(U, to_primitive(U, gamma), n);
}

double max_wave_speed(const Conserved& U, const Vec2& n, double gamma) {
    require_unit(n);
    const Primitive W = to_primitive(U, gamma);
    return std::fabs(W.u * n[0] + W.v * n[1]) + sound_speed(W, gamma);
}

Conserved rusanov_flux(const Conserved& left, const Conserved& right, const Vec2& n, double gamma) {
    require_unit(n);
    const Primitive WL = to_primitive(left, gamma), WR = to_primitive(right, gamma);
    const double lambda = std::max(std::fabs(WL.u * n[0] + WL.v * n[1]) + sound_speed(WL, gamma),
                                   std::fabs(WR.u * n[0] + WR.v * n[1]) + sound_speed(WR, gamma));
    const Conserved FL = flux_of(left, WL, n), FR = flux_of(right, WR, n);
    Conserved F{};
    for (std::size_t k = 0; k < F.size(); ++k) F[k] = 0.5 * (FL[k] + FR[k]) - 0.5 * lambda * (right[k] - left[k]);
    return F;
}

Conserved reflect(const Conserved& U, const Vec2& n) {
    const double mn = U[1] * n[0] + U[2] * n[1];  // ρ uₙ
    return {U[0], U[1] - 2.0 * mn * n[0], U[2] - 2.0 * mn * n[1], U[3]};
}

double wall_pressure(const Conserved& U, const Vec2& n, double gamma) {
    require_unit(n);
    const Primitive W = to_primitive(U, gamma);
    const double un = W.u * n[0] + W.v * n[1];
    const double lambda = std::fabs(un) + sound_speed(W, gamma);
    const double p_star = W.p + W.rho * un * un + lambda * W.rho * un;
    if (!(p_star > 0.0) || !std::isfinite(p_star)) {
        std::ostringstream s;
        s.precision(17);
        s << "nonphysical slip-wall pressure p* = " << p_star << " (interior p = " << W.p
          << ", normal velocity u.n = " << un << "): strong expansion away from the wall";
        throw InadmissibleState(s.str());
    }
    return p_star;
}

Conserved slip_wall_flux(const Conserved& U, const Vec2& n, double gamma) {
    const double p_star = wall_pressure(U, n, gamma);
    return {0.0, p_star * n[0], p_star * n[1], 0.0};
}

}  // namespace cfd::fluid
