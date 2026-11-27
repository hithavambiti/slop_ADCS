// =============================================================================
//  ADCS-1 :: env_dynamics.hpp
// -----------------------------------------------------------------------------
//  Helper functions that the PDR detumbling listing (Appendix 8.3) CALLS but
//  whose MATLAB source is NOT in the library.  They had to be rebuilt so the
//  ported scripts can run.  Each entry below says:
//    - where it is called from in the original MATLAB,
//    - whether it is a MATLAB built-in (Aerospace Toolbox) or a team-written
//      function that was lost,
//    - the exact behaviour implemented here (the contract).
//  Implementations live in src/env/*.cpp.
//
//  CONVENTIONS (shared by every module in ADCS-1 -- do not change)
//  ---------------------------------------------------------------
//  * Quaternions are SCALAR-LAST: q = [q1 q2 q3 q4]', q4 is the scalar part.
//    That is what the PDR listings use (see the attitude matrix A in QUEST/MEKF
//    and q_init = [1/2 1/2 0 1/sqrt(2)]' in the detumbling script).
//  * Attitude matrix (inertial -> body), as written in the PDR listings
//    (note the trailing transpose in the original):
//        A(q) = [q4^2+q1^2-q2^2-q3^2, 2(q1q2-q4q3), 2(q4q2+q1q3);
//                2(q4q3+q1q2), q4^2-q1^2+q2^2-q3^2, 2(q2q3-q4q1);
//                2(q1q3-q4q2), 2(q4q1+q2q3), q4^2-q1^2-q2^2+q3^2]'
//    => attitude_matrix() below.  This is Markley & Crassidis' A(q).
//  * Kinematics:  q_dot = 0.5 * Omega(w) * q,
//        Omega(w) = [ -[w x]   w ;
//                     -w'      0 ]
//    which is exactly the generator of the THETA matrix in the MEKF listing.
//  * SI units unless stated (m, s, rad, kg m^2, N m, A m^2, Tesla).
//    wrldmagm returns nanotesla, like MATLAB's.
//  * Earth rotation rate used by ecef2eci / Lat_Long: 7.2921150e-5 rad/s,
//    Earth-fixed and inertial frames aligned at T = 0 (theta_0 = 0).
// =============================================================================
#pragma once

#include <string>
#include <utility>

#include "adcs/matlab_shim.hpp"

namespace adcs {

constexpr double OMEGA_EARTH = 7.2921150e-5;  // rad/s

// Attitude matrix from a scalar-last quaternion, byte-for-byte the formula in
// the PDR listings (including the final transpose).  Used by QUEST, MEKF,
// the synthetic workspace generator and anything that needs A(q).
ml::Mat attitude_matrix(const ml::Mat& q);

// -----------------------------------------------------------------------------
// decyear  -- MATLAB Aerospace Toolbox built-in.
//   Called: dy = decyear([2019,3,21,3,28,T]);   (T = elapsed seconds, can be
//   >> 60: MATLAB's datenum carries the overflow into min/h/day, so do we.)
//   Returns the decimal year: year + (time since Jan 1 00:00) / (days in year).
// -----------------------------------------------------------------------------
double decyear(double year, double month, double day, double hour, double minute, double second);

// -----------------------------------------------------------------------------
// position_eci  -- team-written, source lost.
//   Called: R_Sat(:,count) = position_eci(a,e,i,w,o,ma);
//   a [m], e [-], i [rad], w = argument of perigee [rad], o = RAAN [rad],
//   ma = mean anomaly [rad].  Solves Kepler's equation (Newton), builds the
//   perifocal position and rotates it to ECI with R3(-o) R1(-i) R3(-w).
//   Returns a 3x1 position in metres.
// -----------------------------------------------------------------------------
ml::Mat position_eci(double a, double e, double i, double w, double o, double ma);

// -----------------------------------------------------------------------------
// Lat_Long  -- team-written, source lost.
//   Called: [lat(count), long(count)] = Lat_Long(R_Sat(:,count),T,0);
//   R = ECI position, T = seconds since sim start, theta0_deg = Greenwich
//   angle at T=0 (the script passes 0).  Rotates R into ECEF by
//   theta = theta0 + OMEGA_EARTH*T and returns GEOCENTRIC latitude and
//   longitude in DEGREES (longitude wrapped to [-180,180]).
// -----------------------------------------------------------------------------
std::pair<double, double> Lat_Long(const ml::Mat& R, double T, double theta0_deg);

// -----------------------------------------------------------------------------
// wrldmagm  -- MATLAB Aerospace Toolbox built-in (World Magnetic Model).
//   Called: B = wrldmagm(Altitude, lat, long, dy, '2015');
//   height [m], geodetic lat/lon [deg], decimal year, model epoch string.
//   Returns the field as a 3x1 vector in nanotesla in the local
//   NORTH-EAST-DOWN frame (exactly what MATLAB returns).
//   Coefficients: official NOAA WMM2015 file data/WMM2015.COF (loaded at run
//   time from $ADCS1_WMM_COF or ADCS1_DATA_DIR); if it cannot be read, an
//   IGRF-12 dipole is used with a one-time stderr warning.  Only "2015".
//   NOTE: the original script then treats this NED vector as if it were ECEF
//   ("%gives the magnetic field vector in ECEF").  That is a bug in the
//   original; it is PRESERVED in the port and documented in docs/.
// -----------------------------------------------------------------------------
ml::Mat wrldmagm(double height_m, double lat_deg, double lon_deg, double dyear, const std::string& model = "2015");

// -----------------------------------------------------------------------------
// ecef2eci  -- team-written, source lost (it is NOT the toolbox function, whose
//   signature is different).
//   Called: A_theta = ecef2eci(T);
//   Returns the 3x3 rotation ECEF -> ECI for an Earth rotated by
//   theta = OMEGA_EARTH*T about z:  [c -s 0; s c 0; 0 0 1].
// -----------------------------------------------------------------------------
ml::Mat ecef2eci(double T);

// -----------------------------------------------------------------------------
// sig  -- team-written (almost certainly a typo/alias of sign()).
//   Called: m(1,count) = sig(m(1,count))*mr_max;
//   Returns -1, 0 or +1 like MATLAB sign().
// -----------------------------------------------------------------------------
double sig(double x);

// -----------------------------------------------------------------------------
// Satellite_Rotation  -- team-written, source lost.
//   Called: [Ang_vel(:,count+1), w_dot(:,count)] =
//               Satellite_Rotation(Ang_vel(:,count), J, L(:,count), T_samp);
//   Rigid-body Euler equation  w_dot = J \ (L - w x (J w)),
//   explicit-Euler step        w_next = w + w_dot * dt.
//   Returns {w_next, w_dot} (both 3x1).
// -----------------------------------------------------------------------------
std::pair<ml::Mat, ml::Mat> Satellite_Rotation(const ml::Mat& w, const ml::Mat& J, const ml::Mat& L, double dt);

// -----------------------------------------------------------------------------
// Quaternion_Dynamics  -- team-written, source lost.
//   Called: q(:,count+1) = Quaternion_Dynamics(q(:,count), Ang_vel(:,count),
//                                              w_dot(:,count), T_samp);
//   The extra w_dot argument is why this is a 2nd-order Taylor step:
//       q_dot  = 0.5*Omega(w)*q
//       q_ddot = 0.5*(Omega(w_dot)*q + Omega(w)*q_dot)
//       q_next = q + dt*q_dot + 0.5*dt^2*q_ddot,   then normalised.
//   Returns q_next (4x1, scalar-last).
// -----------------------------------------------------------------------------
ml::Mat Quaternion_Dynamics(const ml::Mat& q, const ml::Mat& w, const ml::Mat& w_dot, double dt);

// Omega(w) 4x4 matrix used above (exposed so other modules use the same one).
ml::Mat Omega(const ml::Mat& w);

}  // namespace adcs
