#include <cmath>
#include <numbers>
#include <vector>

#include "cfd/fluid/compressible/exact_riemann_solver.hpp"
#include "cfd/fluid/compressible/fluxes.hpp"
#include "cfd/fluid/compressible/ideal_gas.hpp"
#include "cfd/fluid/compressible/inadmissible_state.hpp"
#include "cfd/fluid/compressible/oblique_shock.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fluid::compressible;

namespace {

constexpr double kGamma = 1.4;

/// @brief Check all four components of `a` against `b`.
void check_state(const Conserved& a, const Conserved& b, double tol) {
    for (std::size_t k = 0; k < 4; ++k) CHECK_NEAR(a[k], b[k], tol);
}

const std::vector<Primitive> kStates{
    {1.0, 0.0, 0.0, 1.0}, {1.0, 1.0, -1.0, 1.0}, {0.125, -0.3, 2.5, 0.1}, {5.0, 100.0, 3.0, 1e5}, {1e-3, 0.2, 0.0, 1e-4}};
const std::vector<Vec2> kNormals{{1.0, 0.0}, {0.0, -1.0}, {0.6, 0.8}, {-1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0)}};

void test_conversions() {
    for (const Primitive& W : kStates) {
        const Primitive back = to_primitive(to_conserved(W, kGamma), kGamma);
        CHECK_NEAR(back.rho, W.rho, 1e-14 * W.rho);
        CHECK_NEAR(back.u, W.u, 1e-13 * (1.0 + std::fabs(W.u)));
        CHECK_NEAR(back.v, W.v, 1e-13 * (1.0 + std::fabs(W.v)));
        CHECK_NEAR(back.p, W.p, 1e-12 * W.p);
    }
    const Conserved U = to_conserved({1.0, 1.0, 0.0, 1.0}, kGamma);
    check_state(U, {1.0, 1.0, 0.0, 3.0}, 1e-15);
    CHECK_NEAR(sound_speed({1.0, 0.0, 0.0, 1.0}, kGamma), std::sqrt(1.4), 1e-15);
}

void test_normal_flux() {
    // Reference: rho = 1, u = 1, v = 0, p = 1 gives F_x = (1, 2, 0, 4).
    const Conserved U{1.0, 1.0, 0.0, 3.0};
    check_state(normal_flux(U, {1.0, 0.0}, kGamma), {1.0, 2.0, 0.0, 4.0}, 1e-15);
    check_state(normal_flux(U, {0.0, 1.0}, kGamma), {0.0, 0.0, 1.0, 0.0}, 1e-15);
    CHECK_NEAR(max_wave_speed(U, {1.0, 0.0}, kGamma), 1.0 + std::sqrt(1.4), 1e-15);
}

void test_rusanov() {
    for (const Primitive& WL : kStates)
        for (const Vec2& n : kNormals) {
            const Conserved L = to_conserved(WL, kGamma);
            const Conserved F = normal_flux(L, n, kGamma);
            const double scale = 1.0 + std::fabs(F[0]) + std::fabs(F[1]) + std::fabs(F[2]) + std::fabs(F[3]);
            check_state(rusanov_flux(L, L, n, kGamma), F, 1e-14 * scale);  // consistency
            for (const Primitive& WR : kStates) {
                const Conserved R = to_conserved(WR, kGamma);
                const Conserved forward = rusanov_flux(L, R, n, kGamma);
                const Conserved backward = rusanov_flux(R, L, {-n[0], -n[1]}, kGamma);
                for (std::size_t k = 0; k < 4; ++k)
                    CHECK_NEAR(forward[k], -backward[k], 1e-14 * (1.0 + std::fabs(forward[k])));  // conservation
            }
        }
    // Left face of the spec's worked one-step regression, oriented in +x.
    const Conserved left = to_conserved({2.0, 1.0, -1.0, 1.0}, kGamma);
    const Conserved current = to_conserved({1.0, 1.0, -1.0, 1.0}, kGamma);
    check_state(current, {1.0, 1.0, -1.0, 3.5}, 1e-15);
    check_state(rusanov_flux(left, current, {1.0, 0.0}, kGamma),
                {2.59160798, 3.59160798, -2.59160798, 6.09160798}, 1e-8);
}

void test_hllc() {
    for (const Primitive& WL : kStates)
        for (const Vec2& n : kNormals) {
            const Conserved L = to_conserved(WL, kGamma);
            const Conserved F = normal_flux(L, n, kGamma);
            const double scale = 1.0 + std::fabs(F[0]) + std::fabs(F[1]) + std::fabs(F[2]) + std::fabs(F[3]);
            check_state(hllc_flux(L, L, n, kGamma), F, 1e-14 * scale);  // consistency
            for (const Primitive& WR : kStates) {
                const Conserved R = to_conserved(WR, kGamma);
                const Conserved forward = hllc_flux(L, R, n, kGamma);
                const Conserved backward = hllc_flux(R, L, {-n[0], -n[1]}, kGamma);
                for (std::size_t k = 0; k < 4; ++k)
                    CHECK_NEAR(forward[k], -backward[k], 1e-12 * (1.0 + std::fabs(forward[k])));  // conservation
            }
        }
    const Vec2 n{0.6, 0.8}, t{-0.8, 0.6};
    const auto state = [&](double rho, double un, double ut, double p) {
        return to_conserved({rho, un * n[0] + ut * t[0], un * n[1] + ut * t[1], p}, kGamma);
    };
    // Stationary contact and shear wave: exact flux (0, p n, 0); Rusanov diffuses mass across.
    const Conserved cL = state(1.0, 0.0, 0.3, 1.0), cR = state(0.125, 0.0, -0.7, 1.0);
    check_state(hllc_flux(cL, cR, n, kGamma), {0.0, n[0], n[1], 0.0}, 1e-14);
    CHECK(std::fabs(rusanov_flux(cL, cR, n, kGamma)[0]) > 0.1);
    // Contact moving with the flow: exact upwind flux of the side it comes from.
    const Conserved mL = state(1.0, 0.4, 0.0, 1.0), mR = state(0.125, 0.4, 0.0, 1.0);
    check_state(hllc_flux(mL, mR, n, kGamma), normal_flux(mL, n, kGamma), 1e-14);
    check_state(hllc_flux(mR, mL, {-n[0], -n[1]}, kGamma), normal_flux(mL, {-n[0], -n[1]}, kGamma), 1e-14);
    // Supersonic to the right: pure upwind.
    const Conserved sL = state(1.0, 3.0, 0.5, 1.0), sR = state(0.5, 2.5, -0.5, 0.8);
    check_state(hllc_flux(sL, sR, n, kGamma), normal_flux(sL, n, kGamma), 1e-14);
    // Sod states in +x (reference from an independent Python evaluation of the same formulas).
    const Conserved F = hllc_flux(to_conserved({1.0, 0.0, 0.0, 1.0}, kGamma),
                                  to_conserved({0.125, 0.0, 0.0, 0.1}, kGamma), {1.0, 0.0}, kGamma);
    check_state(F, {0.431067162607704, 0.48995445482769, 0.0, 1.1628640656485}, 1e-12);
    // numerical_flux() dispatches.
    check_state(numerical_flux(FluxScheme::Hllc, cL, cR, n, kGamma), hllc_flux(cL, cR, n, kGamma), 0.0);
    check_state(numerical_flux(FluxScheme::Rusanov, cL, cR, n, kGamma), rusanov_flux(cL, cR, n, kGamma), 0.0);
    CHECK_THROWS_WITH("unit vector", hllc_flux(cL, cR, {1.0, 1.0}, kGamma));
}

void test_slip_wall() {
    for (const Primitive& W : kStates)
        for (const Vec2& n : kNormals) {
            const Conserved U = to_conserved(W, kGamma);
            Conserved F;
            try {
                F = slip_wall_flux(U, n, kGamma);
            } catch (const InadmissibleState&) {
                continue;  // strong expansion; covered below
            }
            CHECK(F[0] == 0.0 && F[3] == 0.0);  // no mass or energy through the wall
            const Conserved R = reflect(U, n);
            CHECK_NEAR(R[0], U[0], 0.0);
            CHECK_NEAR(R[3], U[3], 0.0);
            const Conserved G = rusanov_flux(U, R, n, kGamma);
            const double scale = 1.0 + std::fabs(G[1]) + std::fabs(G[2]);
            check_state(F, G, 1e-13 * scale);
        }
    // Tangential flow: p* = p. Spec example: state (1, 1, -1, 1) on the wall (1, 1)/sqrt(2).
    const Vec2 n{1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0)};
    const Conserved U = to_conserved({1.0, 1.0, -1.0, 1.0}, kGamma);
    CHECK_NEAR(wall_pressure(U, n, kGamma), 1.0, 1e-15);
    const Conserved F = slip_wall_flux(U, n, kGamma);
    CHECK_NEAR(F[1] * std::sqrt(2.0), 1.0, 1e-15);  // integrated over length sqrt(2): (0, 1, 1, 0)
    CHECK_NEAR(F[2] * std::sqrt(2.0), 1.0, 1e-15);
    // Flow into the wall raises the pressure.
    CHECK(wall_pressure(to_conserved({1.0, 2.0, 0.0, 1.0}, kGamma), {1.0, 0.0}, kGamma) > 1.0);
}

void test_exact_wall_pressure() {
    // Wall Riemann problem: the mirror state on the far side gives u* = 0 and p*
    // at the wall; compare with an independent exact Riemann solver.
    const Vec2 n{0.6, 0.8}, t{-0.8, 0.6};
    const double rho = 1.4, p = 1.0;  // c = 1
    for (double un : {-4.0, -2.0, -1.0, -0.3, 0.0, 0.4, 1.0, 2.5, 6.0}) {
        const Conserved U = to_conserved({rho, un * n[0] + 0.7 * t[0], un * n[1] + 0.7 * t[1], p}, kGamma);
        const double exact = ExactRiemannSolver({rho, un, 0.0, p}, {rho, -un, 0.0, p}, kGamma).Sample(0.0).p;
        CHECK_NEAR(wall_pressure(U, n, kGamma, WallPressureModel::Exact), exact, 1e-9 * exact);
        const Conserved F = slip_wall_flux(U, n, kGamma, WallPressureModel::Exact);
        check_state(F, {0.0, exact * n[0], exact * n[1], 0.0}, 1e-9 * exact);
    }
    // Reflected model unchanged: u_n = 1 gives p + ρ + 2ρ.
    const Conserved U = to_conserved({rho, 1.0, 0.0, p}, kGamma);
    CHECK_NEAR(wall_pressure(U, {1.0, 0.0}, kGamma), 5.2, 1e-14);
    // Gas leaving at 1.5c: the reflected p* is negative, the exact one positive.
    const Conserved away = to_conserved({rho, -1.5, 0.0, p}, kGamma);
    CHECK_THROWS_WITH("nonphysical slip-wall pressure", wall_pressure(away, {1.0, 0.0}, kGamma));
    CHECK_NEAR(wall_pressure(away, {1.0, 0.0}, kGamma, WallPressureModel::Exact), std::pow(0.7, 7.0), 1e-14);
    // Vacuum beyond u_n = -2c/(γ-1) = -5c.
    const Conserved vacuum = to_conserved({rho, -5.5, 0.0, p}, kGamma);
    CHECK_THROWS_WITH("nonphysical slip-wall pressure",
                      wall_pressure(vacuum, {1.0, 0.0}, kGamma, WallPressureModel::Exact));
}

void test_characteristic_state() {
    const Vec2 n{0.6, 0.8};
    const auto un = [&](const Primitive& w) { return w.u * n[0] + w.v * n[1]; };
    const auto ut = [&](const Primitive& w) { return -w.u * n[1] + w.v * n[0]; };
    const auto entropy = [](const Primitive& w) { return w.p / std::pow(w.rho, kGamma); };
    const Primitive far{1.0, 0.3, 0.1, 1.0};
    const Conserved E = to_conserved(far, kGamma);
    check_state(characteristic_boundary_state(E, E, n, kGamma), E, 1e-13);  // consistency
    // Supersonic inflow and outflow.
    const Conserved fast_in = to_conserved({1.0, -3.0, -3.0, 1.0}, kGamma), fast_out = to_conserved({1.0, 3.0, 3.0, 1.0}, kGamma);
    check_state(characteristic_boundary_state(fast_in, E, n, kGamma), E, 0.0);
    check_state(characteristic_boundary_state(fast_out, E, n, kGamma), fast_out, 0.0);
    // Subsonic outflow and inflow: outgoing relation with the inside impedance,
    // incoming one with the outside impedance; entropy and tangential velocity
    // from the upwind side.
    for (const Primitive& inside : {Primitive{1.2, 0.4, -0.2, 1.3}, Primitive{0.9, -0.3, 0.5, 0.8}}) {
        const Conserved I = to_conserved(inside, kGamma);
        const Primitive b = to_primitive(characteristic_boundary_state(I, E, n, kGamma), kGamma);
        const double Zi = inside.rho * sound_speed(inside, kGamma), Ze = far.rho * sound_speed(far, kGamma);
        CHECK_NEAR(b.p - inside.p + Zi * (un(b) - un(inside)), 0.0, 1e-13);
        CHECK_NEAR(b.p - far.p - Ze * (un(b) - un(far)), 0.0, 1e-13);
        const Primitive& upwind = un(b) > 0.0 ? inside : far;
        CHECK_NEAR(entropy(b), entropy(upwind), 1e-13);
        CHECK_NEAR(ut(b), ut(upwind), 1e-13);
    }
    // A contact (same p and uₙ, other density) leaving: the boundary state is the interior one.
    const Conserved light = to_conserved({0.5, far.u, far.v, far.p}, kGamma);
    check_state(characteristic_boundary_state(light, E, n, kGamma), light, 1e-13);
}

void test_failures() {
    CHECK_THROWS_WITH("non-positive density", to_primitive({-1.0, 0.0, 0.0, 1.0}, kGamma));
    CHECK_THROWS_WITH("non-positive pressure", to_primitive({1.0, 2.0, 0.0, 1.0}, kGamma));  // kinetic > total
    CHECK_THROWS_WITH("non-finite conserved component 3", to_primitive({1.0, 0.0, 0.0, std::nan("")}, kGamma));
    CHECK_THROWS_WITH("inadmissible primitive", to_conserved({1.0, 0.0, 0.0, -1.0}, kGamma));
    CHECK(!is_admissible({0.0, 0.0, 0.0, 1.0}, kGamma) && is_admissible({1.0, 0.0, 0.0, 1.0}, kGamma));
    CHECK_THROWS_WITH("inadmissible state", rusanov_flux({1.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 0.0, -1.0}, {1, 0}, kGamma));
    CHECK_THROWS_WITH("not a unit vector", normal_flux({1.0, 0.0, 0.0, 3.0}, {2.0, 0.0}, kGamma));
    // Fast flow away from the wall: p* = 1 + 25 - (5 + c) * 5 < 0.
    CHECK_THROWS_WITH("nonphysical slip-wall pressure",
                      slip_wall_flux(to_conserved({1.0, -5.0, 0.0, 1.0}, kGamma), {1.0, 0.0}, kGamma));
    // The dedicated type is catchable separately from other errors.
    bool caught = false;
    try {
        to_primitive({-1.0, 0.0, 0.0, 1.0}, kGamma);
    } catch (const InadmissibleState&) {
        caught = true;
    }
    CHECK(caught);
    CHECK_THROWS_WITH("greater than 1", validate_gamma(1.0));
    CHECK_THROWS(validate_gamma(std::nan("")));
    validate_gamma(kDefaultGamma);
}

void test_oblique_shock() {
    const double deg = std::numbers::pi / 180.0;
    // Reference values (NACA 1135 tables / standard θ-β-M charts), γ = 1.4.
    const ObliqueShock a(2.0, 10.0 * deg, 1.4);
    CHECK_NEAR(a.ShockAngle() / deg, 39.3139, 1e-4);
    CHECK_NEAR(a.PressureRatio(), 1.70658, 1e-5);
    CHECK_NEAR(a.DensityRatio(), 1.45843, 1e-5);
    CHECK_NEAR(a.DownstreamMach(), 1.64052, 1e-5);
    const ObliqueShock b(3.0, 20.0 * deg, 1.4);
    CHECK_NEAR(b.ShockAngle() / deg, 37.7636, 1e-4);
    CHECK_NEAR(b.PressureRatio(), 3.77126, 1e-5);
    CHECK_NEAR(b.DownstreamMach(), 1.99413, 1e-5);
    CHECK_NEAR(ObliqueShock::MaxDeflection(2.0, 1.4) / deg, 22.9735, 1e-3);

    // No deflection: a Mach wave with no jump.
    const ObliqueShock mach_wave(2.0, 0.0, 1.4);
    CHECK_NEAR(mach_wave.ShockAngle(), std::asin(0.5), 1e-12);
    CHECK_NEAR(mach_wave.PressureRatio(), 1.0, 1e-12);

    CHECK_THROWS_WITH("detaches", ObliqueShock(2.0, 25.0 * deg, 1.4));
    CHECK_THROWS_WITH("Mach number", ObliqueShock(0.8, 5.0 * deg, 1.4));
    CHECK_THROWS(ObliqueShock(2.0, -1.0 * deg, 1.4));
    CHECK_THROWS(ObliqueShock(2.0, 10.0 * deg, 1.0));
}

}  // namespace

int main() {
    cfd_test::run("conversions", test_conversions);
    cfd_test::run("normal flux", test_normal_flux);
    cfd_test::run("rusanov", test_rusanov);
    cfd_test::run("hllc", test_hllc);
    cfd_test::run("slip wall", test_slip_wall);
    cfd_test::run("exact wall pressure", test_exact_wall_pressure);
    cfd_test::run("characteristic far field", test_characteristic_state);
    cfd_test::run("failures", test_failures);
    cfd_test::run("oblique shock", test_oblique_shock);
    return cfd_test::summary("test_euler_physics");
}
