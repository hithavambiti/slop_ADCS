// =============================================================================
//  ADCS-1 :: src/env/time_orbit.cpp
// -----------------------------------------------------------------------------
//  Time and orbit helpers called by detumbling_wxB.m (PDR Appendix 8.3):
//      decyear       - MATLAB Aerospace Toolbox built-in (re-implemented)
//      position_eci  - team-written, source lost  -> RECONSTRUCTED
//      Lat_Long      - team-written, source lost  -> RECONSTRUCTED
//      ecef2eci      - team-written, source lost  -> RECONSTRUCTED
//
//  Contract: include/adcs/env_dynamics.hpp.  Full rationale, equations and
//  the list of assumptions: docs/env_dynamics.md.
// =============================================================================
#include <cmath>

#include "adcs/env_dynamics.hpp"

namespace adcs {
namespace {

// MATLAB datenum(y,mo,d,h,mi,s) for scalar arguments, following the algorithm
// of MATLAB's datenummx: month overflow is carried into the year, then
//   365*y + ceil(y/4) - ceil(y/100) + ceil(y/400) + cumdays(mo) + d (+1 if
//   leap and mo>2) + (h*3600 + mi*60 + s)/86400.
// Hours/minutes/seconds are NOT range-checked: an overflow simply adds whole
// days/fractions, which is the "carry" decyear relies on (s = T up to 11600 s).
bool is_leap(double y) {
    return (std::fmod(y, 4.0) == 0.0 && std::fmod(y, 100.0) != 0.0) || std::fmod(y, 400.0) == 0.0;
}

double datenum(double y, double mo, double d, double h, double mi, double s) {
    static const double cumdays[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334};
    // carry months outside 1..12 into the year (MATLAB does the same)
    const double mfix = std::floor((mo - 1.0) / 12.0);
    y += mfix;
    mo -= 12.0 * mfix;
    const int mi0 = static_cast<int>(mo) - 1;  // 0..11
    double dn = 365.0 * y + std::ceil(y / 4.0) - std::ceil(y / 100.0) + std::ceil(y / 400.0) + cumdays[mi0] + d;
    if (mo > 2 && is_leap(y)) dn += 1.0;
    dn += (h * 3600.0 + mi * 60.0 + s) / 86400.0;
    return dn;
}

}  // namespace

// -----------------------------------------------------------------------------
// decyear  (MATLAB Aerospace Toolbox built-in, re-implemented)
//
// WHAT:  Decimal year of a calendar date/time,
//            dy = Y + (datenum(date) - datenum(Y,1,1,0,0,0)) / (365 + leap(Y))
//        where Y is the calendar year of the (carried) date.  This is how
//        MATLAB's decyear is defined: it converts the date vector with datenum
//        (so seconds > 60, minutes > 60, hours > 24 roll over into the next
//        minute/hour/day/year) and divides the elapsed time in the year by the
//        number of days in that year (Gregorian leap-year rule).
//
// PORTS: detumbling_wxB.m line 124
//            dy = decyear( [ 2019 , 3 , 21 , 3 , 28, T] ) ;  % Time when Simulation Starts
//        i.e. the sim starts on 2019-03-21 03:28:00 and the elapsed sim time T
//        (seconds, up to 11600) is fed in the SECONDS slot and carried.
//
// WHY:   The World Magnetic Model is a time-dependent field model (secular
//        variation, nT/yr); wrldmagm needs the epoch as a decimal year.  For
//        the ADCS this decides how strong/where the geomagnetic field is, i.e.
//        how much control torque the magnetorquers can produce.
//
// UNITS: inputs in calendar units (seconds may be any real value), output in
//        years (e.g. 2019.2164...).
// -----------------------------------------------------------------------------
double decyear(double year, double month, double day, double hour, double minute, double second) {
    const double dn = datenum(year, month, day, hour, minute, second);
    // calendar year Y of the carried date (what MATLAB's datevec would give)
    double Y = year + std::floor((month - 1.0) / 12.0);
    while (dn >= datenum(Y + 1.0, 1, 1, 0, 0, 0)) Y += 1.0;
    while (dn < datenum(Y, 1, 1, 0, 0, 0)) Y -= 1.0;
    const double days_in_year = is_leap(Y) ? 366.0 : 365.0;
    return Y + (dn - datenum(Y, 1, 1, 0, 0, 0)) / days_in_year;
}

// -----------------------------------------------------------------------------
// position_eci  (team-written, source lost -> RECONSTRUCTED)
//
// WHAT:  ECI position of the satellite from classical orbital elements.
//          1. Kepler's equation  E - e*sin(E) = ma  solved by Newton-Raphson,
//             E_0 = ma,  E_{k+1} = E_k - (E_k - e sinE_k - ma)/(1 - e cosE_k),
//             stop when |dE| < 1e-12 rad (or 100 iterations).
//          2. Perifocal position  r_pf = [a(cosE - e); a sqrt(1-e^2) sinE; 0].
//          3. r_eci = R3(-o) * R1(-i) * R3(-w) * r_pf
//             with the passive (frame) rotations
//               R1(x) = [1 0 0; 0 cos x sin x; 0 -sin x cos x]
//               R3(x) = [cos x sin x 0; -sin x cos x 0; 0 0 1].
//
// PORTS: detumbling_wxB.m line 130
//            R_Sat(:,count)= position_eci(a,e,i,w,o,ma ) ;   %position vector of satellite
//        with a = 6978000 m, e = 0.0000715, i = 97.8 deg, w = pi, o = 337.5 deg
//        and ma = n*T (line 128).  The argument order (a,e,i,w,o,ma) and the
//        fact that the 6th argument is the MEAN anomaly fix the interface;
//        the textbook Kepler/perifocal method above is the reconstruction
//        (any correct implementation gives the same vector to round-off).
//
// WHY:   The orbit position is needed to know where the satellite is over the
//        Earth (Lat_Long) and therefore which geomagnetic field the
//        magnetorquers work against.
//
// UNITS: a [m], angles [rad]; returns 3x1 [m] in ECI.
// -----------------------------------------------------------------------------
ml::Mat position_eci(double a, double e, double i, double w, double o, double ma) {
    // 1. Kepler's equation, Newton iteration
    double E = ma;
    for (int it = 0; it < 100; ++it) {
        const double dE = (E - e * std::sin(E) - ma) / (1.0 - e * std::cos(E));
        E -= dE;
        if (std::fabs(dE) < 1e-12) break;
    }
    // 2. perifocal position
    ml::Mat r_pf = ml::Mat::col({a * (std::cos(E) - e), a * std::sqrt(1.0 - e * e) * std::sin(E), 0.0});
    // 3. perifocal -> ECI
    auto R1 = [](double x) { return ml::Mat(3, 3, {1, 0, 0, 0, std::cos(x), std::sin(x), 0, -std::sin(x), std::cos(x)}); };
    auto R3 = [](double x) { return ml::Mat(3, 3, {std::cos(x), std::sin(x), 0, -std::sin(x), std::cos(x), 0, 0, 0, 1}); };
    return R3(-o) * R1(-i) * R3(-w) * r_pf;
}

// -----------------------------------------------------------------------------
// Lat_Long  (team-written, source lost -> RECONSTRUCTED)
//
// WHAT:  Sub-satellite GEOCENTRIC latitude and longitude.
//            theta = theta0_deg*pi/180 + OMEGA_EARTH*T
//            r_ecef = R3(theta) * R = [c s 0; -s c 0; 0 0 1] * R
//            lat  = atan2d(z, sqrt(x^2+y^2))         in [-90, 90]
//            long = atan2d(y, x)                     in [-180, 180]
//        R3(theta) is the inverse of ecef2eci(T) (same Earth model).
//
// PORTS: detumbling_wxB.m line 132
//            [lat(count), long(count)] = Lat_Long(R_Sat(:,count),T,0);
//        The third argument is taken to be the Greenwich angle at T = 0 in
//        degrees (the script passes 0, so ECI and ECEF coincide at start).
//
// WHY:   wrldmagm needs latitude/longitude to evaluate the geomagnetic field
//        under the satellite.  NOTE: the original passes this geocentric
//        latitude to wrldmagm, which expects GEODETIC latitude (difference up
//        to ~0.19 deg) - preserved, see docs/detumbling_wxB.md.
//
// UNITS: R [m] (any length unit works), T [s]; returns degrees.
// -----------------------------------------------------------------------------
std::pair<double, double> Lat_Long(const ml::Mat& R, double T, double theta0_deg) {
    const double theta = theta0_deg * ml::pi / 180.0 + OMEGA_EARTH * T;
    const double c = std::cos(theta), s = std::sin(theta);
    const double x = c * R(1) + s * R(2);
    const double y = -s * R(1) + c * R(2);
    const double z = R(3);
    const double lat = ml::atan2d(z, std::sqrt(x * x + y * y));
    const double lon = ml::atan2d(y, x);
    return {lat, lon};
}

// -----------------------------------------------------------------------------
// ecef2eci  (team-written, source lost -> RECONSTRUCTED; NOT the toolbox
//            ecef2eci, whose signature is (utc, r_ecef, ...))
//
// WHAT:  Rotation matrix ECEF -> ECI for a uniformly rotating Earth,
//            theta = OMEGA_EARTH * T,
//            A_theta = [cos(theta) -sin(theta) 0; sin(theta) cos(theta) 0; 0 0 1]
//        (Greenwich angle 0 at T = 0, no precession/nutation/polar motion).
//
// PORTS: detumbling_wxB.m lines 136-138
//            A_theta= ecef2eci(T) ;
//            B_eci(:,count)= A_theta*B*10^-9 ;   % Converts magnetic field from ECEF to ECI
//
// WHY:   The attitude dynamics are written in the inertial frame, so the field
//        from the Earth-fixed model must be rotated into ECI before being
//        rotated into the body frame with the attitude quaternion.
//
// UNITS: T [s]; dimensionless orthonormal 3x3, det = +1.
// -----------------------------------------------------------------------------
ml::Mat ecef2eci(double T) {
    const double theta = OMEGA_EARTH * T;
    const double c = std::cos(theta), s = std::sin(theta);
    return ml::Mat(3, 3, {c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0});
}

}  // namespace adcs
