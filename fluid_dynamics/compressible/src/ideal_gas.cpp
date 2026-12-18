#include "cfd/fluid/compressible/ideal_gas.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>

#include "cfd/fluid/compressible/inadmissible_state.hpp"

namespace cfd::fluid::compressible {
namespace {

/// @brief "(a, b, c, d)" with full precision, for diagnostics.
std::string format_state(const Conserved& U) {
    std::ostringstream s;
    s.precision(17);
    s << "(rho, rho*u, rho*v, rho*E) = (" << U[0] << ", " << U[1] << ", " << U[2] << ", " << U[3] << ")";
    return s.str();
}

/// @brief Pressure without admissibility checks.
double raw_pressure(const Conserved& U, double gamma) {
    const double kinetic = 0.5 * (U[1] * U[1] + U[2] * U[2]) / U[0];
    return (gamma - 1.0) * (U[3] - kinetic);
}

}  // namespace

void validate_gamma(double gamma) {
    if (!(gamma > 1.0) || !std::isfinite(gamma)) {
        std::ostringstream s;
        s << "gamma must be finite and greater than 1 (got " << gamma << ")";
        throw std::invalid_argument(s.str());
    }
}

std::optional<std::string> admissibility_error(const Conserved& U, double gamma) {
    for (std::size_t k = 0; k < U.size(); ++k)
        if (!std::isfinite(U[k]))
            return "non-finite conserved component " + std::to_string(k) + " in state " + format_state(U);
    if (!(U[0] > 0.0)) return "non-positive density in state " + format_state(U);
    const double p = raw_pressure(U, gamma);
    if (!(p > 0.0) || !std::isfinite(p)) {
        std::ostringstream s;
        s.precision(17);
        s << "non-positive pressure p = " << p << " in state " << format_state(U);
        return s.str();
    }
    return std::nullopt;
}

bool is_admissible(const Conserved& U, double gamma) { return !admissibility_error(U, gamma).has_value(); }

Primitive to_primitive(const Conserved& U, double gamma) {
    if (auto err = admissibility_error(U, gamma)) throw InadmissibleState("inadmissible state: " + *err);
    return {U[0], U[1] / U[0], U[2] / U[0], raw_pressure(U, gamma)};
}

Conserved to_conserved(const Primitive& W, double gamma) {
    if (!std::isfinite(W.rho) || !std::isfinite(W.u) || !std::isfinite(W.v) || !std::isfinite(W.p) ||
        !(W.rho > 0.0) || !(W.p > 0.0)) {
        std::ostringstream s;
        s.precision(17);
        s << "inadmissible primitive state (rho, u, v, p) = (" << W.rho << ", " << W.u << ", " << W.v << ", "
          << W.p << "): requires finite values with rho > 0 and p > 0";
        throw InadmissibleState(s.str());
    }
    const double kinetic = 0.5 * W.rho * (W.u * W.u + W.v * W.v);
    return {W.rho, W.rho * W.u, W.rho * W.v, W.p / (gamma - 1.0) + kinetic};
}

double sound_speed(const Primitive& W, double gamma) { return std::sqrt(gamma * W.p / W.rho); }

}  // namespace cfd::fluid::compressible
