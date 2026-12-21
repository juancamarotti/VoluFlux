#include "cfd/fluid/incompressible/spalart_allmaras.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd::fluid::incompressible {

SpalartAllmaras::SpalartAllmaras(double nu) : nu_(nu) {
    if (!(nu > 0.0) || !std::isfinite(nu))
        throw std::invalid_argument("SpalartAllmaras: the viscosity must be positive and finite");
}

double SpalartAllmaras::EddyViscosity(double nu_tilde) const noexcept {
    const double chi = nu_tilde / nu_, chi3 = chi * chi * chi;
    return nu_tilde * chi3 / (chi3 + kCv1 * kCv1 * kCv1);
}

double SpalartAllmaras::ModifiedVorticity(double nu_tilde, double vorticity, double distance) const noexcept {
    const double chi = nu_tilde / nu_;
    const double fv1 = EddyViscosity(nu_tilde) / std::max(nu_tilde, 1e-300);
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double kd = kKappa * distance;
    return std::max(vorticity + nu_tilde / (kd * kd) * fv2, 0.3 * vorticity);
}

double SpalartAllmaras::Production(double nu_tilde, double vorticity, double distance) const noexcept {
    return kCb1 * ModifiedVorticity(nu_tilde, vorticity, distance) * nu_tilde;
}

double SpalartAllmaras::DestructionRate(double nu_tilde, double vorticity, double distance) const noexcept {
    if (!(nu_tilde > 0.0) || std::isinf(distance)) return 0.0;
    const double s = ModifiedVorticity(nu_tilde, vorticity, distance), kd = kKappa * distance;
    const double limit = 10.0;  // of r, as in the original model
    const double r = nu_tilde < limit * s * kd * kd ? nu_tilde / (s * kd * kd) : limit;
    const double g = r + kCw2 * (std::pow(r, 6) - r);
    const double c6 = std::pow(kCw3, 6);
    const double fw = g * std::pow((1.0 + c6) / (std::pow(g, 6) + c6), 1.0 / 6.0);
    return kCw1 * fw * nu_tilde / (distance * distance);
}

}  // namespace cfd::fluid::incompressible
