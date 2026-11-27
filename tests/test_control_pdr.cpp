// =============================================================================
//  ADCS-1 :: tests/test_control_pdr.cpp
// -----------------------------------------------------------------------------
//  Unit tests for PDR Chapter 5 reconstructed control laws (control_pdr.hpp):
//    1. Magnetometer LPF step response converges to constant input.
//    2. Finite-difference B-dot and B-dot magnetic moment law m = -k * B_dot.
//    3. Reaction wheel desaturation torque L is perpendicular to b = B / ||B||
//       and equals m x B.
//    4. Linear & non-linear proportional regulators return zero torque at
//       q == q_desired (and q == -q_desired) with w == 0, and respect sign(0)==0.
//    5. Markley quaternion product consistency with attitude_matrix().
//  Returns 0 on pass, nonzero on failure.
// =============================================================================
#include <cmath>
#include <iostream>
#include <string>

#include "adcs/control_pdr.hpp"
#include "adcs/env_dynamics.hpp"
#include "adcs/matlab_shim.hpp"

namespace {

bool approx(double a, double b, double tol = 1e-12) {
    return std::fabs(a - b) <= tol;
}

int fail(const std::string& msg) {
    std::cerr << "FAIL: " << msg << "\n";
    return 1;
}

}  // namespace

int main() {
    using namespace adcs;

    // 1. Magnetometer LPF step response converges to constant input
    {
        const ml::Mat B_step = ml::Mat::col({2.5e-5, -1.2e-5, 3.8e-5});
        MagnetometerLPF lpf(PDR_LPF_A1_MEAN);

        // After 1 step from 0: B_hat = (1 - a1) * B_step
        const auto [B1, Bdot1] = lpf.update_with_bdot(B_step, 0.1);
        const double a2 = 1.0 - PDR_LPF_A1_MEAN;
        if (!approx(B1(1), a2 * B_step(1)) || !approx(Bdot1(1), a2 * B_step(1) / 0.1)) {
            return fail("LPF first step or B-dot finite difference mismatch");
        }

        // B-dot law: m = -k * B_dot
        const ml::Mat m = bdot_control_law(Bdot1, 2.0);
        if (!approx(m(1), -2.0 * Bdot1(1)) || !approx(m(2), -2.0 * Bdot1(2)) ||
            !approx(m(3), -2.0 * Bdot1(3))) {
            return fail("bdot_control_law m != -k * B_dot");
        }

        // After 200 steps, a1^200 ~= 1.7e-13 -> converges to B_step
        for (int k = 1; k < 200; ++k) {
            lpf.update(B_step);
        }
        if (ml::norm(lpf.B_hat - B_step) > 1e-12) {
            return fail("LPF step response did not converge to B_step: err=" +
                        std::to_string(ml::norm(lpf.B_hat - B_step)));
        }
    }

    // 2. Reaction wheel desaturation torque is perpendicular to b and equals m x B
    {
        const ml::Mat h = ml::Mat::col({1.2e-3, -0.8e-3, 2.1e-3});
        const ml::Mat B = ml::Mat::col({2.0e-5, 1.5e-5, -3.0e-5});
        const double k = 0.05;

        const ml::Mat b = B / ml::norm(B);
        const ml::Mat m = rw_desaturation_moment(h, B, k);
        const ml::Mat L = rw_desaturation_torque(h, B, k);
        const ml::Mat L_from_m = ml::cross(m, B);

        // L . b == 0
        const double proj = ml::dot(L, b);
        if (!approx(proj, 0.0, 1e-15)) {
            return fail("Desaturation torque not perpendicular to b: L.b=" + std::to_string(proj));
        }

        // L == m x B
        if (ml::norm(L - L_from_m) > 1e-15) {
            return fail("Desaturation torque L != m x B");
        }

        // Damping property: h . L <= 0
        if (ml::dot(h, L) >= 0.0) {
            return fail("Desaturation torque does not oppose h");
        }
    }

    // 3. Linear and non-linear proportional laws are zero at q == q_desired with w == 0
    {
        const ml::Mat qd = ml::Mat::col({0.5, -0.5, 0.5, 0.5});  // unit quaternion
        const ml::Mat w0 = ml::zeros(3, 1);

        const ml::Mat dq_same = error_quaternion(qd, qd);
        if (!approx(pointing_error_deg(dq_same), 0.0, 1e-10)) {
            return fail("pointing_error_deg(qd, qd) != 0");
        }
        const ml::Mat tau_lin = linear_proportional_control(dq_same, w0);
        const ml::Mat tau_nl = nonlinear_proportional_control(dq_same, w0);
        if (ml::norm(tau_lin) > 1e-15 || ml::norm(tau_nl) > 1e-15) {
            return fail("Controller torque non-zero at q == q_desired with w == 0");
        }

        // Also at q == -qd (same physical attitude)
        const ml::Mat dq_neg = error_quaternion(-qd, qd);
        if (ml::norm(linear_proportional_control(dq_neg, w0)) > 1e-15) {
            return fail("Linear controller torque non-zero at q == -q_desired with w == 0");
        }

        // MATLAB sign(0) == 0 check at 180 deg error (dq4 == 0) with w == 0
        const ml::Mat dq_180 = ml::Mat::col({1.0, 0.0, 0.0, 0.0});
        if (ml::norm(linear_proportional_control(dq_180, w0)) > 1e-15) {
            return fail("sign(0)==0 not preserved in linear_proportional_control");
        }
    }

    // 4. Markley quaternion product consistency: A(p (x) q) == A(p) * A(q)
    {
        const double s = 1.0 / std::sqrt(2.0);
        const ml::Mat p = ml::Mat::col({s, 0.0, 0.0, s});  // +90 deg about x
        const ml::Mat q = ml::Mat::col({0.0, s, 0.0, s});  // +90 deg about y
        const ml::Mat pq = quat_multiply_markley(p, q);
        const ml::Mat A_pq = attitude_matrix(pq);
        const ml::Mat A_prod = attitude_matrix(p) * attitude_matrix(q);
        double max_diff = 0.0;
        for (std::size_t i = 1; i <= 3; ++i) {
            for (std::size_t j = 1; j <= 3; ++j) {
                max_diff = std::max(max_diff, std::fabs(A_pq(i, j) - A_prod(i, j)));
            }
        }
        if (max_diff > 1e-14) {
            return fail("Markley quaternion composition A(p(x)q) != A(p)*A(q), diff=" +
                        std::to_string(max_diff));
        }
    }

    std::cout << "test_control_pdr: ALL PASSED\n";
    return 0;
}
