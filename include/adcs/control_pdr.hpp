// =============================================================================
//  ADCS-1 :: control_pdr.hpp
// -----------------------------------------------------------------------------
//  RECONSTRUCTED FROM PDR EQUATIONS - no MATLAB source listing in the library.
//
//  Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
//    - Section 5.1.2 & 5.1.4 & 5.1.5 (pp. 30-32): Magnetometer discrete low-pass
//      filter, finite-difference B-dot estimator, and B-dot detumbling law.
//    - Section 5.2.1.1 (pp. 36-38): Linear proportional pointing regulator.
//    - Section 5.2.1.2 (pp. 39-41): Non-linear proportional pointing regulator.
//    - Section 5.3 (pp. 42-43): Reaction wheel magnetic desaturation controller.
//
//  ROLE IN THE ADCS
//  ----------------
//  Covers the three attitude-control laws described in Chapter 5 of Team
//  Anant's PDR that were tested in MATLAB by the team but whose `.m` listings
//  were not included in the PDR appendix:
//    1. Magnetometer low-pass filter + B-dot detumbling: smooths noisy
//       magnetometer readings and computes B-dot by backward finite difference
//       to command magnetorquer dipoles opposing post-deployment tumbling.
//    2. Reaction-wheel pointing regulation (linear and non-linear PD/quaternion
//       feedback): slews the CubeSat from worst-case post-detumbling rate and
//       180-deg attitude error to the desired orientation while staying within
//       reaction wheel torque (0.1 mN m) and momentum (3 mN m s) limits.
//    3. Reaction-wheel magnetic desaturation: commands magnetorquers to dump
//       accumulated wheel angular momentum using the geomagnetic field.
//
//  CONVENTIONS & UNITS
//  -------------------
//  * Quaternions are SCALAR-LAST: q = [q1, q2, q3, q4]' (q4 scalar), matching
//    env_dynamics.hpp and Markley & Crassidis (2014) (PDR Reference [4]).
//  * Markley & Crassidis quaternion composition `p (x) q` satisfies
//    A(p (x) q) = A(p) * A(q) with env_dynamics.hpp's attitude_matrix():
//        vec(p (x) q) = p4 * q_vec + q4 * p_vec - cross(p_vec, q_vec)
//        sca(p (x) q) = p4 * q4 - dot(p_vec, q_vec)
//  * Error quaternion: dq = q (x) q_desired^{-1}, so A(dq) = A(q) * A(q_d)'.
//  * MATLAB sign() semantics: sign(0) == 0 (adcs::ml::sign).
//  * SI units throughout: rad, rad/s, s, kg m^2, N m, N m s, A m^2, T.
// =============================================================================
#pragma once

#include <utility>

#include "adcs/matlab_shim.hpp"

namespace adcs {

// --- PDR Chapter 5 constants (RECONSTRUCTED FROM PDR EQUATIONS) --------------

// Section 5.1.5 (p. 32): mean LPF coefficient across 0.5%-4% magnetometer error
constexpr double PDR_LPF_A1_MEAN = 0.863;
// Section 5.1.6 (p. 34): Avanzini-Giulietti detumbling gain stated in PDR text
constexpr double PDR_BDOT_GAIN_K = 4.327e-6;

// Section 5.2.1.1 (p. 36): Linear proportional pointing regulator gains
constexpr double PDR_LIN_KP = 0.00003;   // [N m]
constexpr double PDR_LIN_KD = 0.00076;   // [N m s / rad]

// Section 5.2.1.2 (p. 39): Non-linear proportional pointing regulator gains
constexpr double PDR_NONLIN_KP = 0.00004;  // [N m]
constexpr double PDR_NONLIN_KD = 0.0009;   // [N m s / rad]

// Sections 5.2.1.1 & 5.2.1.2 (pp. 36, 39): Reaction wheel hardware limits
constexpr double PDR_RW_MAX_TORQUE = 0.1e-3;      // 0.1 mN m   = 1e-4 N m
constexpr double PDR_RW_MAX_MOMENTUM = 3.0e-3;    // 3   mN m s = 3e-3 N m s
constexpr double PDR_RW_LIMIT_FRACTION = 0.95;    // 95% culmination threshold

// =============================================================================
//  1. Magnetometer Low-Pass Filter & B-dot Control Law
//     RECONSTRUCTED FROM PDR EQUATIONS (Sections 5.1.2, 5.1.4, 5.1.5, pp. 31-32)
// =============================================================================

// -----------------------------------------------------------------------------
// magnetometer_lpf_step
//   Reconstructs PDR Section 5.1.4 (p. 32):
//     B_hat_k = a1 * B_hat_{k-1} + a2 * B_k,    a2 = 1 - a1
//   Default a1 = 0.863 (mean of PDR Section 5.1.5 table, p. 32).
//
//   ADCS role: attenuates high-frequency random magnetometer measurement noise
//   before numerical differentiation for B-dot detumbling.
//   Inputs: B_hat_prev (3x1), B_k (3x1) [T or consistent B units], a1 in (0,1).
//   Output: B_hat_k (3x1) in same units as B_k.
// -----------------------------------------------------------------------------
ml::Mat magnetometer_lpf_step(const ml::Mat& B_hat_prev, const ml::Mat& B_k,
                              double a1 = PDR_LPF_A1_MEAN);

// -----------------------------------------------------------------------------
// bdot_finite_diff
//   Reconstructs PDR Section 5.1.4 (p. 32):
//     B_dot_k = (B_hat_k - B_hat_{k-1}) / t_samp
//
//   ADCS role: estimates the body-frame time derivative of the Earth's magnetic
//   field solely from magnetometer readings (gyro-free detumbling).
//   Inputs: B_hat_k (3x1), B_hat_prev (3x1) [T], t_samp [s] (> 0).
//   Output: B_dot_k (3x1) [T/s].
// -----------------------------------------------------------------------------
ml::Mat bdot_finite_diff(const ml::Mat& B_hat_k, const ml::Mat& B_hat_prev, double t_samp);

// -----------------------------------------------------------------------------
// bdot_control_law
//   Reconstructs PDR Section 5.1.2 (p. 31):
//     m = -k * B_dot
//
//   ADCS role: computes the magnetorquer dipole moment m [A m^2] that generates
//   a magnetic torque tau = m x B opposing spacecraft tumbling motion.
//   Inputs: B_dot (3x1) [T/s], k (scalar controller gain).
//   Output: m (3x1) [A m^2].
// -----------------------------------------------------------------------------
ml::Mat bdot_control_law(const ml::Mat& B_dot, double k);

// -----------------------------------------------------------------------------
// MagnetometerLPF
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.1.4, p. 32).
//   Stateful wrapper around magnetometer_lpf_step() and bdot_finite_diff().
//   Holds filter coefficient a1 (default 0.863), a2 = 1 - a1, and the previous
//   filtered magnetic field vector B_hat (default initialized to [0; 0; 0]).
// -----------------------------------------------------------------------------
struct MagnetometerLPF {
    double a1 = PDR_LPF_A1_MEAN;
    double a2 = 1.0 - PDR_LPF_A1_MEAN;
    ml::Mat B_hat = ml::zeros(3, 1);

    explicit MagnetometerLPF(double a1_coeff = PDR_LPF_A1_MEAN,
                             const ml::Mat& B_hat_init = ml::zeros(3, 1));

    // Advances the filter by one measurement B_k and returns B_hat_k.
    ml::Mat update(const ml::Mat& B_k);

    // Advances the filter by B_k and returns {B_hat_k, B_dot_k} using t_samp [s].
    std::pair<ml::Mat, ml::Mat> update_with_bdot(const ml::Mat& B_k, double t_samp);
};

// =============================================================================
//  2. Quaternion Error & Pointing Regulation Controllers
//     RECONSTRUCTED FROM PDR EQUATIONS (Sections 5.2.1.1 & 5.2.1.2, pp. 36-41)
// =============================================================================

// -----------------------------------------------------------------------------
// quat_conjugate
//   Returns q* = [-q1, -q2, -q3, q4]' for a scalar-last quaternion q (4x1).
//   For a unit quaternion, q* == q^{-1}.
// -----------------------------------------------------------------------------
ml::Mat quat_conjugate(const ml::Mat& q);

// -----------------------------------------------------------------------------
// quat_multiply_markley
//   Scalar-last Markley & Crassidis (2014) quaternion product `p (x) q`
//   matching the attitude_matrix() convention in env_dynamics.hpp:
//     A(p (x) q) = A(p) * A(q)
//     (p (x) q)_{1:3} = p4 * q_{1:3} + q4 * p_{1:3} - cross(p_{1:3}, q_{1:3})
//     (p (x) q)_4     = p4 * q4 - dot(p_{1:3}, q_{1:3})
// -----------------------------------------------------------------------------
ml::Mat quat_multiply_markley(const ml::Mat& p, const ml::Mat& q);

// -----------------------------------------------------------------------------
// error_quaternion
//   RECONSTRUCTED FROM PDR EQUATIONS (Sections 5.2.1.1 & 5.2.1.2).
//   Computes the attitude error quaternion in the scalar-last Markley
//   convention:
//     dq = q (x) q_desired^{-1}
//   where q_desired^{-1} = quat_conjugate(q_desired) / ||q_desired||^2.
//   At q == q_desired, dq = [0, 0, 0, 1]' (identity).
//   At q == -q_desired (same physical attitude), dq = [0, 0, 0, -1]'.
//
//   ADCS role: expresses the rotation from the desired attitude frame into the
//   current body frame so proportional feedback drives dq_{1:3} -> 0.
// -----------------------------------------------------------------------------
ml::Mat error_quaternion(const ml::Mat& q, const ml::Mat& q_desired);

// -----------------------------------------------------------------------------
// pointing_error_deg
//   Computes the scalar rotation error angle [deg] from an error quaternion dq:
//     theta_deg = 2 * acosd(min(1.0, |dq4|))
//   Absolute value |dq4| handles the q / -q double cover of SO(3), keeping
//   theta_deg in [0, 180] deg.
// -----------------------------------------------------------------------------
double pointing_error_deg(const ml::Mat& dq);

// -----------------------------------------------------------------------------
// linear_proportional_control
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.2.1.1, p. 36):
//     tau = -kp * sign(dq4) * dq(1:3) - kd * w
//   Default gains: kp = 0.00003 [N m], kd = 0.00076 [N m s / rad].
//   Uses MATLAB sign() semantics: sign(0) == 0.
//
//   ADCS role: computes the desired 3-axis control torque tau [N m] to be
//   exerted on the spacecraft body by the reaction wheels to regulate attitude
//   to q_desired and angular velocity w [rad/s] to zero.  The sign(dq4) factor
//   guarantees the shortest-angle slew across the quaternion double cover.
// -----------------------------------------------------------------------------
ml::Mat linear_proportional_control(const ml::Mat& dq, const ml::Mat& w,
                                    double kp = PDR_LIN_KP, double kd = PDR_LIN_KD);

// -----------------------------------------------------------------------------
// nonlinear_proportional_control
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.2.1.2, p. 39):
//     tau = -kp * sign(dq4) * dq(1:3) - kd * (1 + dq(1:3)' * dq(1:3)) * w
//   Default gains: kp = 0.00004 [N m], kd = 0.0009 [N m s / rad].
//   Uses MATLAB sign() semantics: sign(0) == 0.
//
//   ADCS role: augments rate damping by (1 + ||dq_{1:3}||^2) during large-angle
//   slews, reducing overshoot and improving settling accuracy relative to the
//   linear regulator (PDR reports 0.02 deg vs 0.05 deg after 10 min with
//   worst-case disturbance torque).
// -----------------------------------------------------------------------------
ml::Mat nonlinear_proportional_control(const ml::Mat& dq, const ml::Mat& w,
                                       double kp = PDR_NONLIN_KP, double kd = PDR_NONLIN_KD);

// -----------------------------------------------------------------------------
// clip_rw_torque
//   Clips each component of a 3x1 reaction-wheel torque vector [N m] to
//   [-max_torque, +max_torque] (default 0.1 mN m = 1e-4 N m per wheel).
// -----------------------------------------------------------------------------
ml::Mat clip_rw_torque(const ml::Mat& tau, double max_torque = PDR_RW_MAX_TORQUE);

// =============================================================================
//  3. Reaction Wheel Magnetic Desaturation Controller
//     RECONSTRUCTED FROM PDR EQUATIONS (Section 5.3, pp. 42-43)
// =============================================================================

// -----------------------------------------------------------------------------
// rw_desaturation_moment
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.3, p. 42):
//     b = B / ||B||
//     m = (k / ||B||) * cross(h, b)
//
//   ADCS role: commands magnetorquer dipole moment m [A m^2] to generate an
//   external geomagnetic torque opposing the wheel angular momentum h [N m s],
//   allowing the reaction wheels to spin down before reaching saturation.
//   Returns [0; 0; 0] if ||B|| == 0.
// -----------------------------------------------------------------------------
ml::Mat rw_desaturation_moment(const ml::Mat& h, const ml::Mat& B, double k);

// -----------------------------------------------------------------------------
// rw_desaturation_torque
//   RECONSTRUCTED FROM PDR EQUATIONS (Section 5.3, p. 43):
//     b = B / ||B||
//     L = -k * (I3 - b * b') * h
//   (Algebraically equal to m x B for m from rw_desaturation_moment().)
//
//   ADCS role: gives the magnetic desaturation torque L [N m] produced by the
//   magnetorquers (always perpendicular to B) and used to compute the matching
//   reaction-wheel torque during momentum dumping.
//   Returns [0; 0; 0] if ||B|| == 0.
// -----------------------------------------------------------------------------
ml::Mat rw_desaturation_torque(const ml::Mat& h, const ml::Mat& B, double k);

// -----------------------------------------------------------------------------
// pdr_inertia_J
//   Returns the CubeSat 3x3 inertia tensor J [kg m^2] from Team Anant's
//   detumbling listing (Appendix 8.3):
//     J = [ 2190,  -4.324, -1.884 ;
//           -4.324, 647,    3.476 ;
//           -1.884, 3.476, 2227   ] * 1e-5
// -----------------------------------------------------------------------------
ml::Mat pdr_inertia_J();

}  // namespace adcs
