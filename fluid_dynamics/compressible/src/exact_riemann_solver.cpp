#include "cfd/fluid/compressible/exact_riemann_solver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "cfd/fluid/compressible/ideal_gas.hpp"

namespace cfd::fluid::compressible {

ExactRiemannSolver::ExactRiemannSolver(const Primitive& left, const Primitive& right, double gamma)
    : left_(left), right_(right), gamma_(gamma) {
    validate_gamma(gamma);
    for (const Primitive* s : {&left, &right})
        if (!(s->rho > 0.0) || !(s->p > 0.0) || !std::isfinite(s->u) || !std::isfinite(s->v))
            throw std::invalid_argument("ExactRiemannSolver: states must be finite with rho > 0 and p > 0");
    c_left_ = sound_speed(left, gamma);
    c_right_ = sound_speed(right, gamma);
    const double du = right.u - left.u;
    if (2.0 * (c_left_ + c_right_) / (gamma - 1.0) <= du)
        throw std::invalid_argument("ExactRiemannSolver: the initial data generate a vacuum");

    // Primitive-variable estimate as the starting guess.
    double p = 0.5 * (left.p + right.p) - 0.125 * du * (left.rho + right.rho) * (c_left_ + c_right_);
    p = std::max(p, 1e-8 * std::min(left.p, right.p));
    for (int it = 0; it < 100; ++it) {
        double fl, dfl, fr, dfr;
        PressureFunction(p, left, c_left_, fl, dfl);
        PressureFunction(p, right, c_right_, fr, dfr);
        double next = p - (fl + fr + du) / (dfl + dfr);
        if (next <= 0.0) next = 0.5 * p;  // stay positive
        const bool converged = 2.0 * std::fabs(next - p) / (next + p) < 1e-15;
        p = next;
        if (converged) {
            PressureFunction(p, left, c_left_, fl, dfl);
            PressureFunction(p, right, c_right_, fr, dfr);
            p_star_ = p;
            u_star_ = 0.5 * (left.u + right.u) + 0.5 * (fr - fl);
            return;
        }
    }
    throw std::runtime_error("ExactRiemannSolver: pressure iteration did not converge");
}

void ExactRiemannSolver::PressureFunction(double p, const Primitive& s, double c, double& f, double& df) const {
    const double g = gamma_;
    if (p > s.p) {  // shock
        const double a = 2.0 / ((g + 1.0) * s.rho), b = (g - 1.0) / (g + 1.0) * s.p;
        const double q = std::sqrt(a / (p + b));
        f = (p - s.p) * q;
        df = q * (1.0 - 0.5 * (p - s.p) / (p + b));
    } else {  // rarefaction
        const double r = p / s.p;
        f = 2.0 * c / (g - 1.0) * (std::pow(r, (g - 1.0) / (2.0 * g)) - 1.0);
        df = std::pow(r, -(g + 1.0) / (2.0 * g)) / (s.rho * c);
    }
}

Primitive ExactRiemannSolver::Sample(double xi) const {
    const double g = gamma_;
    const double g6 = (g - 1.0) / (g + 1.0);
    if (xi <= u_star_) {  // left of the contact
        const Primitive& L = left_;
        const double c = c_left_, r = p_star_ / L.p;
        if (p_star_ > L.p) {  // left shock
            const double speed = L.u - c * std::sqrt((g + 1.0) / (2.0 * g) * r + (g - 1.0) / (2.0 * g));
            if (xi <= speed) return L;
            return {L.rho * (r + g6) / (g6 * r + 1.0), u_star_, L.v, p_star_};
        }
        const double head = L.u - c, tail = u_star_ - c * std::pow(r, (g - 1.0) / (2.0 * g));
        if (xi <= head) return L;
        if (xi >= tail) return {L.rho * std::pow(r, 1.0 / g), u_star_, L.v, p_star_};
        const double cf = 2.0 / (g + 1.0) * (c + 0.5 * (g - 1.0) * (L.u - xi));
        return {L.rho * std::pow(cf / c, 2.0 / (g - 1.0)), 2.0 / (g + 1.0) * (c + 0.5 * (g - 1.0) * L.u + xi), L.v,
                L.p * std::pow(cf / c, 2.0 * g / (g - 1.0))};
    }
    const Primitive& R = right_;  // right of the contact
    const double c = c_right_, r = p_star_ / R.p;
    if (p_star_ > R.p) {  // right shock
        const double speed = R.u + c * std::sqrt((g + 1.0) / (2.0 * g) * r + (g - 1.0) / (2.0 * g));
        if (xi >= speed) return R;
        return {R.rho * (r + g6) / (g6 * r + 1.0), u_star_, R.v, p_star_};
    }
    const double head = R.u + c, tail = u_star_ + c * std::pow(r, (g - 1.0) / (2.0 * g));
    if (xi >= head) return R;
    if (xi <= tail) return {R.rho * std::pow(r, 1.0 / g), u_star_, R.v, p_star_};
    const double cf = 2.0 / (g + 1.0) * (c - 0.5 * (g - 1.0) * (R.u - xi));
    return {R.rho * std::pow(cf / c, 2.0 / (g - 1.0)), 2.0 / (g + 1.0) * (-c + 0.5 * (g - 1.0) * R.u + xi), R.v,
            R.p * std::pow(cf / c, 2.0 * g / (g - 1.0))};
}

}  // namespace cfd::fluid::compressible
