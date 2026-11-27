// =============================================================================
//  ADCS-1 :: src/env/attitude.cpp
// -----------------------------------------------------------------------------
//  attitude_matrix(q) and Omega(w): the two quaternion "kernels" every other
//  module (QUEST, MEKF, detumbling, workspace generator) builds on.
//
//  Contract: include/adcs/env_dynamics.hpp.  Background: docs/env_dynamics.md.
//
//  Conventions (fixed for the whole project):
//    * q = [q1 q2 q3 q4]', SCALAR LAST (q4 = cos(angle/2)).
//    * A(q) maps INERTIAL -> BODY components:  v_body = A(q) * v_inertial.
//      This is Markley & Crassidis' attitude matrix,
//          A(q) = (q4^2 - |e|^2) I3 - 2 q4 [e x] + 2 e e',   e = q(1:3).
//    * Kinematics q_dot = 0.5 * Omega(w) * q, w = body angular rate [rad/s].
// =============================================================================
#include "adcs/env_dynamics.hpp"

namespace adcs {

// -----------------------------------------------------------------------------
// attitude_matrix
//
// WHAT:  3x3 direction-cosine (attitude) matrix from a scalar-last quaternion.
//
// PORTS: the A(q) expression that appears in the PDR QUEST and MEKF listings,
//        written there as
//          A = [q4^2+q1^2-q2^2-q3^2, 2*(q1*q2-q4*q3), 2*(q4*q2+q1*q3);
//               2*(q4*q3+q1*q2), q4^2-q1^2+q2^2-q3^2, 2*(q2*q3-q4*q1);
//               2*(q1*q3-q4*q2), 2*(q4*q1+q2*q3), q4^2-q1^2-q2^2+q3^2]';
//        The matrix inside the brackets is built element by element in exactly
//        that order and then transposed, like the trailing ' in the original.
//        Nothing is simplified (no pre-normalisation of q, no symmetric
//        rewrite) so round-off is the same as MATLAB evaluating that line.
//
// WHY:   On the satellite, A(q) is how a quaternion estimate is turned into
//        something usable: it predicts what a body-mounted sensor (sun sensor,
//        magnetometer) should read given an inertial reference vector, which is
//        the measurement model of QUEST and of the MEKF update.  In simulation
//        it is also used to synthesise those sensor readings from truth.
//
// UNITS: dimensionless.  For a unit quaternion the result is orthonormal with
//        det = +1.  A non-unit q gives |q|^2 times a rotation (not normalised
//        here, the original did not either).
// -----------------------------------------------------------------------------
ml::Mat attitude_matrix(const ml::Mat& q) {
    const double q1 = q(1), q2 = q(2), q3 = q(3), q4 = q(4);
    ml::Mat A(3, 3, {q4 * q4 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q4 * q3), 2 * (q4 * q2 + q1 * q3),
                     2 * (q4 * q3 + q1 * q2), q4 * q4 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q4 * q1),
                     2 * (q1 * q3 - q4 * q2), 2 * (q4 * q1 + q2 * q3), q4 * q4 - q1 * q1 - q2 * q2 + q3 * q3});
    return ml::t(A);  // the trailing ' of the original listing
}

// -----------------------------------------------------------------------------
// Omega
//
// WHAT:  4x4 kinematic matrix of a 3-vector w,
//            Omega(w) = [ -[w x]   w ;      = [  0   w3  -w2  w1 ;
//                         -w'      0 ]         -w3   0   w1  w2 ;
//                                               w2  -w1   0  w3 ;
//                                              -w1  -w2  -w3  0 ]
//        with [w x] the cross-product matrix [0 -w3 w2; w3 0 -w1; -w2 w1 0].
//
// PORTS: no single MATLAB line (team code lost).  The same 4x4 pattern is in
//        the original in two places, which is how the convention was fixed:
//          - the MEKF listing's THETA matrix is cos(.)I4 + sin(.)/|w| Omega(w),
//          - detumbling_wxB.m line 156 builds exactly Omega(B_eci):
//            B_eci_cross = [ 0, Bq3, -Bq2, Bq1 ; -Bq3, 0, Bq1, Bq2 ;
//                            Bq2, -Bq1, 0, Bq3 ; -Bq1,-Bq2, -Bq3, 0 ] ;
//
// WHY:   q_dot = 0.5*Omega(w)*q is the attitude kinematics of the spacecraft:
//        it is what Quaternion_Dynamics integrates in the detumbling
//        simulation and what the MEKF propagates between sensor updates.
//
// UNITS: same units as w (rad/s for a rate, T for the field use at line 156).
// -----------------------------------------------------------------------------
ml::Mat Omega(const ml::Mat& w) {
    const double w1 = w(1), w2 = w(2), w3 = w(3);
    return ml::Mat(4, 4, {0.0, w3, -w2, w1,
                          -w3, 0.0, w1, w2,
                          w2, -w1, 0.0, w3,
                          -w1, -w2, -w3, 0.0});
}

}  // namespace adcs
