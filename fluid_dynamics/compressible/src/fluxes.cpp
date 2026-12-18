#include "cfd/fluid/compressible/fluxes.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/inadmissible_state.hpp"

namespace cfd::fluid::compressible {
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

Conserved hllc_flux(const Conserved& left, const Conserved& right, const Vec2& n, double gamma) {
    require_unit(n);
    const Primitive WL = to_primitive(left, gamma), WR = to_primitive(right, gamma);
    const double unL = WL.u * n[0] + WL.v * n[1], unR = WR.u * n[0] + WR.v * n[1];
    const double cL = sound_speed(WL, gamma), cR = sound_speed(WR, gamma);

    // Einfeldt wave-speed estimates from Roe averages.
    const double sL = std::sqrt(WL.rho), sR = std::sqrt(WR.rho), w = 1.0 / (sL + sR);
    const double u = (sL * WL.u + sR * WR.u) * w, v = (sL * WL.v + sR * WR.v) * w;
    const double HL = (left[3] + WL.p) / WL.rho, HR = (right[3] + WR.p) / WR.rho;
    const double H = (sL * HL + sR * HR) * w;
    const double c = std::sqrt(std::max((gamma - 1.0) * (H - 0.5 * (u * u + v * v)), 0.0));
    const double un = u * n[0] + v * n[1];
    const double SL = std::min(unL - cL, un - c), SR = std::max(unR + cR, un + c);

    const Conserved FL = flux_of(left, WL, n), FR = flux_of(right, WR, n);
    if (SL >= 0.0) return FL;
    if (SR <= 0.0) return FR;

    const double mL = WL.rho * (SL - unL), mR = WR.rho * (SR - unR);  // mass fluxes relative to S_L, S_R
    const double S = (WR.p - WL.p + mL * unL - mR * unR) / (mL - mR);

    // Star state on side K: normal velocity S*, tangential velocity unchanged.
    const auto star = [&](const Conserved& U, const Primitive& W, double SK, double unK) {
        const double r = W.rho * (SK - unK) / (SK - S);
        const double du = S - unK;
        return Conserved{r, r * (W.u + du * n[0]), r * (W.v + du * n[1]),
                         r * (U[3] / W.rho + du * (S + W.p / (W.rho * (SK - unK))))};
    };
    Conserved F{};
    if (S >= 0.0) {
        const Conserved Us = star(left, WL, SL, unL);
        for (std::size_t k = 0; k < F.size(); ++k) F[k] = FL[k] + SL * (Us[k] - left[k]);
    } else {
        const Conserved Us = star(right, WR, SR, unR);
        for (std::size_t k = 0; k < F.size(); ++k) F[k] = FR[k] + SR * (Us[k] - right[k]);
    }
    return F;
}

Conserved numerical_flux(FluxScheme scheme, const Conserved& left, const Conserved& right, const Vec2& n,
                         double gamma) {
    return scheme == FluxScheme::Hllc ? hllc_flux(left, right, n, gamma) : rusanov_flux(left, right, n, gamma);
}

Conserved characteristic_boundary_state(const Conserved& interior, const Conserved& exterior, const Vec2& n,
                                        double gamma) {
    require_unit(n);
    const Primitive Wi = to_primitive(interior, gamma), We = to_primitive(exterior, gamma);
    const double uni = Wi.u * n[0] + Wi.v * n[1], une = We.u * n[0] + We.v * n[1];
    const double ci = sound_speed(Wi, gamma), ce = sound_speed(We, gamma);
    if (uni <= -ci) return exterior;  // supersonic inflow
    if (uni >= ci) return interior;   // supersonic outflow
    const double Zi = Wi.rho * ci, Ze = We.rho * ce;  // acoustic impedances
    const double un = (Wi.p - We.p + Zi * uni + Ze * une) / (Zi + Ze);
    const double p = We.p + Ze * (un - une);
    if (!(p > 0.0) || !std::isfinite(p)) throw InadmissibleState("characteristic boundary: non-positive pressure");
    const Primitive& src = un > 0.0 ? Wi : We;  // entropy and tangential velocity
    const double rho = src.rho * std::pow(p / src.p, 1.0 / gamma);
    const double uns = src.u * n[0] + src.v * n[1];
    return to_conserved({rho, src.u + (un - uns) * n[0], src.v + (un - uns) * n[1], p}, gamma);
}

Conserved reflect(const Conserved& U, const Vec2& n) {
    const double mn = U[1] * n[0] + U[2] * n[1];  // ρ uₙ
    return {U[0], U[1] - 2.0 * mn * n[0], U[2] - 2.0 * mn * n[1], U[3]};
}

double wall_pressure(const Conserved& U, const Vec2& n, double gamma, WallPressureModel model) {
    require_unit(n);
    const Primitive W = to_primitive(U, gamma);
    const double un = W.u * n[0] + W.v * n[1];
    const double c = sound_speed(W, gamma);
    double p_star;
    if (model == WallPressureModel::Exact) {
        if (un > 0.0) {  // shock reflected from the wall
            const double K = 0.5 * (gamma + 1.0) * W.rho * un * un;
            const double B = W.p * (gamma - 1.0) / (gamma + 1.0);
            p_star = W.p + 0.5 * (K + std::sqrt(K * K + 4.0 * K * (W.p + B)));
        } else {  // rarefaction; vacuum when the base is not positive
            const double base = 1.0 + 0.5 * (gamma - 1.0) * un / c;
            p_star = base > 0.0 ? W.p * std::pow(base, 2.0 * gamma / (gamma - 1.0)) : 0.0;
        }
    } else {
        p_star = W.p + W.rho * un * un + (std::fabs(un) + c) * W.rho * un;
    }
    if (!(p_star > 0.0) || !std::isfinite(p_star)) {
        std::ostringstream s;
        s.precision(17);
        s << "nonphysical slip-wall pressure p* = " << p_star << " (interior p = " << W.p
          << ", normal velocity u.n = " << un << "): strong expansion away from the wall";
        throw InadmissibleState(s.str());
    }
    return p_star;
}

Conserved slip_wall_flux(const Conserved& U, const Vec2& n, double gamma, WallPressureModel model) {
    const double p_star = wall_pressure(U, n, gamma, model);
    return {0.0, p_star * n[0], p_star * n[1], 0.0};
}

}  // namespace cfd::fluid::compressible
