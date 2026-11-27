// =============================================================================
//  ADCS-1 :: control_pdr.cpp
// -----------------------------------------------------------------------------
//  RECONSTRUCTED FROM PDR EQUATIONS - no MATLAB source listing in the library.
//  Implementation of PDR Chapter 5 control laws (Sections 5.1.4, 5.2.1.1,
//  5.2.1.2, 5.3).
// =============================================================================
#include "adcs/control_pdr.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace adcs {

// -----------------------------------------------------------------------------
// magnetometer_lpf_step
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.1.4, p. 32):
//     B_hat_k = a1 * B_hat_{k-1} + a2 * B_k,  a2 = 1 - a1
// -----------------------------------------------------------------------------
ml::Mat magnetometer_lpf_step(const ml::Mat& B_hat_prev, const ml::Mat& B_k, double a1) {
    const double a2 = 1.0 - a1;
    return a1 * B_hat_prev + a2 * B_k;
}

// -----------------------------------------------------------------------------
// bdot_finite_diff
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.1.4, p. 32):
//     B_dot_k = (B_hat_k - B_hat_{k-1}) / t_samp
// -----------------------------------------------------------------------------
ml::Mat bdot_finite_diff(const ml::Mat& B_hat_k, const ml::Mat& B_hat_prev, double t_samp) {
    if (t_samp <= 0.0) {
        throw std::invalid_argument("bdot_finite_diff: t_samp must be > 0");
    }
    return (B_hat_k - B_hat_prev) / t_samp;
}

// -----------------------------------------------------------------------------
// bdot_control_law
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.1.2, p. 31):
//     m = -k * B_dot
// -----------------------------------------------------------------------------
ml::Mat bdot_control_law(const ml::Mat& B_dot, double k) {
    return (-k) * B_dot;
}

// -----------------------------------------------------------------------------
// MagnetometerLPF
// -----------------------------------------------------------------------------
MagnetometerLPF::MagnetometerLPF(double a1_coeff, const ml::Mat& B_hat_init)
    : a1(a1_coeff), a2(1.0 - a1_coeff), B_hat(B_hat_init) {}

ml::Mat MagnetometerLPF::update(const ml::Mat& B_k) {
    B_hat = magnetometer_lpf_step(B_hat, B_k, a1);
    return B_hat;
}

std::pair<ml::Mat, ml::Mat> MagnetometerLPF::update_with_bdot(const ml::Mat& B_k, double t_samp) {
    const ml::Mat B_hat_prev = B_hat;
    B_hat = magnetometer_lpf_step(B_hat_prev, B_k, a1);
    const ml::Mat B_dot = bdot_finite_diff(B_hat, B_hat_prev, t_samp);
    return {B_hat, B_dot};
}

// -----------------------------------------------------------------------------
// quat_conjugate
//   Scalar-last quaternion conjugate: [-q1, -q2, -q3, q4]'
// -----------------------------------------------------------------------------
ml::Mat quat_conjugate(const ml::Mat& q) {
    return ml::Mat::col({-q(1), -q(2), -q(3), q(4)});
}

// -----------------------------------------------------------------------------
// quat_multiply_markley
//   Scalar-last Markley & Crassidis (2014) quaternion product `p (x) q`:
//     vec = p4 * q_vec + q4 * p_vec - cross(p_vec, q_vec)
//     sca = p4 * q4 - dot(p_vec, q_vec)
//   Consistent with env_dynamics.hpp: A(p (x) q) = A(p) * A(q).
// -----------------------------------------------------------------------------
ml::Mat quat_multiply_markley(const ml::Mat& p, const ml::Mat& q) {
    const ml::Mat pv = ml::Mat::col({p(1), p(2), p(3)});
    const ml::Mat qv = ml::Mat::col({q(1), q(2), q(3)});
    const double ps = p(4);
    const double qs = q(4);

    const ml::Mat rv = ps * qv + qs * pv - ml::cross(pv, qv);
    const double rs = ps * qs - ml::dot(pv, qv);
    return ml::Mat::col({rv(1), rv(2), rv(3), rs});
}

// -----------------------------------------------------------------------------
// error_quaternion
//   RECONSTRUCTED FROM PDR EQUATIONS (Sections 5.2.1.1 & 5.2.1.2):
//     dq = q (x) q_desired^{-1}
// -----------------------------------------------------------------------------
ml::Mat error_quaternion(const ml::Mat& q, const ml::Mat& q_desired) {
    const double n2 = ml::dot(q_desired, q_desired);
    if (n2 == 0.0) {
        throw std::invalid_argument("error_quaternion: zero-norm q_desired");
    }
    const ml::Mat qd_inv = quat_conjugate(q_desired) / n2;
    return quat_multiply_markley(q, qd_inv);
}

// -----------------------------------------------------------------------------
// pointing_error_deg
//   theta_deg = 2 * acosd(min(1.0, |dq4|))
// -----------------------------------------------------------------------------
double pointing_error_deg(const ml::Mat& dq) {
    const double c = std::min(1.0, std::fabs(dq(4)));
    return 2.0 * ml::acosd(c);
}

// -----------------------------------------------------------------------------
// linear_proportional_control
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.2.1.1, p. 36):
//     tau = -kp * sign(dq4) * dq(1:3) - kd * w
//   Note: MATLAB sign(0) == 0 (preserved via ml::sign).
// -----------------------------------------------------------------------------
ml::Mat linear_proportional_control(const ml::Mat& dq, const ml::Mat& w,
                                    double kp, double kd) {
    const ml::Mat dq_vec = ml::Mat::col({dq(1), dq(2), dq(3)});
    const double s = ml::sign(dq(4));
    return (-kp * s) * dq_vec - kd * w;
}

// -----------------------------------------------------------------------------
// nonlinear_proportional_control
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.2.1.2, p. 39):
//     tau = -kp * sign(dq4) * dq(1:3) - kd * (1 + dq(1:3)' * dq(1:3)) * w
//   Note: MATLAB sign(0) == 0 (preserved via ml::sign).
// -----------------------------------------------------------------------------
ml::Mat nonlinear_proportional_control(const ml::Mat& dq, const ml::Mat& w,
                                       double kp, double kd) {
    const ml::Mat dq_vec = ml::Mat::col({dq(1), dq(2), dq(3)});
    const double s = ml::sign(dq(4));
    const double dq_sq = ml::dot(dq_vec, dq_vec);
    return (-kp * s) * dq_vec - (kd * (1.0 + dq_sq)) * w;
}

// -----------------------------------------------------------------------------
// clip_rw_torque
//   Clips each axis of tau to [-max_torque, +max_torque].
// -----------------------------------------------------------------------------
ml::Mat clip_rw_torque(const ml::Mat& tau, double max_torque) {
    ml::Mat out = tau;
    for (std::size_t i = 1; i <= out.numel(); ++i) {
        out(i) = std::clamp(out(i), -max_torque, max_torque);
    }
    return out;
}

// -----------------------------------------------------------------------------
// rw_desaturation_moment
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.3, p. 42):
//     b = B / ||B||
//     m = (k / ||B||) * cross(h, b)
// -----------------------------------------------------------------------------
ml::Mat rw_desaturation_moment(const ml::Mat& h, const ml::Mat& B, double k) {
    const double B_norm = ml::norm(B);
    if (B_norm == 0.0) {
        return ml::zeros(3, 1);
    }
    const ml::Mat b = B / B_norm;
    return (k / B_norm) * ml::cross(h, b);
}

// -----------------------------------------------------------------------------
// rw_desaturation_torque
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.3, p. 43):
//     b = B / ||B||
//     L = -k * (I3 - b * b') * h
// -----------------------------------------------------------------------------
ml::Mat rw_desaturation_torque(const ml::Mat& h, const ml::Mat& B, double k) {
    const double B_norm = ml::norm(B);
    if (B_norm == 0.0) {
        return ml::zeros(3, 1);
    }
    const ml::Mat b = B / B_norm;
    const ml::Mat P_perp = ml::eye(3) - b * ml::t(b);
    return (-k) * (P_perp * h);
}

// -----------------------------------------------------------------------------
// pdr_inertia_J
//   CubeSat inertia tensor from Team Anant's detumbling listing (Appendix 8.3).
// -----------------------------------------------------------------------------
ml::Mat pdr_inertia_J() {
    return ml::Mat(3, 3, {
         2190.0,  -4.324, -1.884,
         -4.324, 647.0,    3.476,
         -1.884,   3.476, 2227.0
    }) * 1e-5;
}

}  // namespace adcs
