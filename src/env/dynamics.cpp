// =============================================================================
//  ADCS-1 :: src/env/dynamics.cpp
// -----------------------------------------------------------------------------
//  Rigid-body dynamics/kinematics helpers called by detumbling_wxB.m
//  (PDR Appendix 8.3).  All three are team-written functions whose source is
//  not in the library -> RECONSTRUCTED from their call sites:
//      sig                 - sign() alias used in the dipole saturation
//      Satellite_Rotation  - Euler's rotational equation, explicit Euler step
//      Quaternion_Dynamics - quaternion kinematics, 2nd-order Taylor step
//
//  Contract: include/adcs/env_dynamics.hpp.  Rationale: docs/env_dynamics.md.
// =============================================================================
#include "adcs/env_dynamics.hpp"

namespace adcs {

// -----------------------------------------------------------------------------
// sig  (team-written, source lost -> RECONSTRUCTED as MATLAB sign())
//
// WHAT:  -1 for x < 0, 0 for x == 0, +1 for x > 0 (MATLAB sign()).
//
// PORTS: detumbling_wxB.m lines 190, 196, 202
//            m(1,count) = sig(m(1,count))*mr_max ;
//            m(2,count) = sig(m(1,count))*mc_max ;   % (sic: m(1,...))
//            m(3,count) = sig(m(1,count))*mr_max ;   % (sic: m(1,...))
//        There is no MATLAB built-in called sig; the only meaning that makes
//        "saturate the dipole at +/-m_max keeping its sign" work is sign().
//        (Using it on m(1,count) for all three axes is the original's bug,
//        preserved in the app, not here.)
//
// WHY:   Magnetorquer saturation: the commanded dipole cannot exceed what the
//        rod/coil can produce at the maximum current/power.
// -----------------------------------------------------------------------------
double sig(double x) { return ml::sign(x); }

// -----------------------------------------------------------------------------
// Satellite_Rotation  (team-written, source lost -> RECONSTRUCTED)
//
// WHAT:  One explicit-Euler step of Euler's rotational equation for a rigid
//        body with inertia tensor J (body frame) under external torque L:
//            w_dot  = J \ ( L - w x (J*w) )
//            w_next = w + w_dot * dt
//        J \ (.) is MATLAB mldivide (LU with partial pivoting).
//
// PORTS: detumbling_wxB.m lines 222 and 228
//    [ Ang_vel(:,count+1),w_dot(:,count)] = Satellite_Rotation(Ang_vel(:,count),J,L(:,count),T_samp);
//    [Ang_vel(:,count+1),w_dot] = Satellite_Rotation(Ang_vel(:,count),J,[0;0;0],T_samp);
//        Two outputs (next rate and the rate derivative), inputs (w, J, L, dt):
//        the obvious reading is "integrate Euler's equation over one sample".
//        The integrator order is not knowable from the call site; explicit
//        Euler is the simplest choice consistent with returning w_dot of the
//        CURRENT state (which Quaternion_Dynamics then uses).
//
// WHY:   This is the "plant" of the detumbling simulation: it turns the
//        magnetorquer torque L = m x B into the evolution of the body rates
//        that the w x B law is trying to drive to zero.
//
// UNITS: w [rad/s], J [kg m^2], L [N m], dt [s]; returns {w_next [rad/s],
//        w_dot [rad/s^2]}, both 3x1, body frame.
// -----------------------------------------------------------------------------
std::pair<ml::Mat, ml::Mat> Satellite_Rotation(const ml::Mat& w, const ml::Mat& J, const ml::Mat& L, double dt) {
    const ml::Mat w_dot = ml::mldivide(J, L - ml::cross(w, J * w));
    const ml::Mat w_next = w + w_dot * dt;
    return {w_next, w_dot};
}

// -----------------------------------------------------------------------------
// Quaternion_Dynamics  (team-written, source lost -> RECONSTRUCTED)
//
// WHAT:  One step of the attitude kinematics q_dot = 0.5*Omega(w)*q using a
//        second-order Taylor expansion (that is what the extra w_dot input is
//        for), followed by renormalisation:
//            q_dot  = 0.5 * Omega(w) * q
//            q_ddot = 0.5 * ( Omega(w_dot)*q + Omega(w)*q_dot )
//            q_next = q + dt*q_dot + 0.5*dt^2*q_ddot
//            q_next = q_next / norm(q_next)
//
// PORTS: detumbling_wxB.m lines 224 and 230
//    [q( :, count+1)] =Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot(:,count),T_samp) ;
//    [q( :, count+1)] = Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot,T_samp) ;
//        Note that at line 230 the original passes the whole w_dot VARIABLE;
//        in that branch it has just been replaced by a 3x1 vector, so it is
//        a 3x1 here too (the app passes exactly that).
//
// WHY:   Propagates the satellite attitude so the inertial magnetic field can
//        be expressed in the body frame (what the magnetometer would measure
//        and what the magnetorquer torque depends on).
//
// UNITS: q scalar-last unit quaternion (inertial->body), w [rad/s] body,
//        w_dot [rad/s^2], dt [s]; returns 4x1 unit quaternion.
// -----------------------------------------------------------------------------
ml::Mat Quaternion_Dynamics(const ml::Mat& q, const ml::Mat& w, const ml::Mat& w_dot, double dt) {
    const ml::Mat q_dot = 0.5 * (Omega(w) * q);
    const ml::Mat q_ddot = 0.5 * (Omega(w_dot) * q + Omega(w) * q_dot);
    ml::Mat q_next = q + dt * q_dot + (0.5 * dt * dt) * q_ddot;
    q_next = q_next / ml::norm(q_next);
    return q_next;
}

}  // namespace adcs
