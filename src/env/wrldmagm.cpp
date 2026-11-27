// =============================================================================
//  ADCS-1 :: src/env/wrldmagm.cpp
// -----------------------------------------------------------------------------
//  wrldmagm : re-implementation of the MATLAB Aerospace Toolbox built-in
//  World Magnetic Model function, for the WMM2015 epoch.
//
//  Coefficients: the OFFICIAL NOAA/NGDC file WMM.COF from
//      https://www.ngdc.noaa.gov/geomag/WMM/data/WMM2015/WMM2015COF.zip
//  (header line "2015.0  WMM-2015  12/15/2014" -- the original WMM2015 release,
//  which is what MATLAB R2015b-R2019 ship as '2015', not the 2019 WMM2015v2),
//  stored unmodified as data/WMM2015.COF.  It is read at run time from
//      $ADCS1_WMM_COF                     (if the env var is set), else
//      ADCS1_DATA_DIR "/WMM2015.COF"      (macro defined by CMake; if the
//                                          macro is missing, "data" relative
//                                          to the working directory).
//  If the file cannot be read, a degree-1 (dipole) model built from the
//  IGRF-12 epoch-2015 terms
//      g10 = -29442.0, g11 = -1501.0, h11 = 4797.1 nT,
//      SV  =   10.3,      18.1,         -26.6 nT/yr
//  is used instead and a one-time warning is printed on stderr.
//
//  Algorithm: NOAA Technical Report "The US/UK World Magnetic Model for
//  2015-2020", section 1.2 (eqs. 7-17): see wrldmagm() below.
// =============================================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>

#include "adcs/env_dynamics.hpp"

#ifndef ADCS1_DATA_DIR
#define ADCS1_DATA_DIR "data"
#endif

namespace adcs {
namespace {

constexpr int NMAX = 12;  // WMM degree/order

struct WmmCoeffs {
    double epoch = 2015.0;
    std::string name;
    std::string source;  // path, or "dipole fallback"
    bool official = false;
    int nmax = 0;
    // [n][m], Schmidt semi-normalised Gauss coefficients and secular variation
    double g[NMAX + 1][NMAX + 1] = {};
    double h[NMAX + 1][NMAX + 1] = {};
    double gd[NMAX + 1][NMAX + 1] = {};
    double hd[NMAX + 1][NMAX + 1] = {};
};

// Parse a NOAA .COF file.  Format:
//     <epoch> <model name> <release date>
//     n m g h gdot hdot          (one line per (n,m), n = 1..12)
//     9999...                    (terminator)
bool load_cof(const std::string& path, WmmCoeffs& c, std::string& why) {
    std::ifstream f(path);
    if (!f) { why = "cannot open " + path; return false; }
    std::string line;
    if (!std::getline(f, line)) { why = "empty file " + path; return false; }
    {
        std::istringstream hs(line);
        if (!(hs >> c.epoch >> c.name)) { why = "bad header in " + path; return false; }
    }
    int count = 0;
    while (std::getline(f, line)) {
        if (line.find("9999") == 0) break;
        std::istringstream ls(line);
        int n, m;
        double g, h, gd, hd;
        if (!(ls >> n >> m >> g >> h >> gd >> hd)) continue;  // blank line
        if (n < 1 || n > NMAX || m < 0 || m > n) { why = "bad (n,m) in " + path; return false; }
        c.g[n][m] = g; c.h[n][m] = h; c.gd[n][m] = gd; c.hd[n][m] = hd;
        if (n > c.nmax) c.nmax = n;
        ++count;
    }
    if (count != (NMAX + 1) * (NMAX + 2) / 2 - 1 || c.nmax != NMAX) {
        why = "expected 90 coefficient lines (n<=12) in " + path;
        return false;
    }
    if (c.epoch != 2015.0) { why = "epoch is not 2015.0 in " + path; return false; }
    c.source = path;
    c.official = true;
    return true;
}

const WmmCoeffs& coeffs() {
    static const WmmCoeffs C = [] {
        WmmCoeffs c;
        std::string path;
        const char* env = std::getenv("ADCS1_WMM_COF");
        if (env && *env) path = env;
        else path = std::string(ADCS1_DATA_DIR) + "/WMM2015.COF";
        std::string why;
        if (load_cof(path, c, why)) return c;
        // ---- fallback: IGRF-12 epoch-2015 dipole --------------------------
        WmmCoeffs d;
        d.epoch = 2015.0;
        d.name = "IGRF-12 dipole (fallback)";
        d.source = "dipole fallback";
        d.official = false;
        d.nmax = 1;
        d.g[1][0] = -29442.0; d.gd[1][0] = 10.3;
        d.g[1][1] = -1501.0;  d.gd[1][1] = 18.1;
        d.h[1][1] = 4797.1;   d.hd[1][1] = -26.6;
        std::cerr << "WARNING (adcs::wrldmagm): could not load WMM2015 coefficients (" << why
                  << "); using an IGRF-12 epoch-2015 DIPOLE field instead. "
                     "Set ADCS1_WMM_COF to the WMM2015.COF path to fix this.\n";
        return d;
    }();
    return C;
}

}  // namespace

// -----------------------------------------------------------------------------
// wrldmagm  (MATLAB Aerospace Toolbox built-in, re-implemented)
//
// WHAT:  Geomagnetic field vector of the World Magnetic Model (WMM2015) in the
//        local NORTH-EAST-DOWN frame, like the first output (XYZ) of MATLAB's
//            [XYZ, H, DEC, DIP, F] = wrldmagm(height, lat, lon, dyear, '2015')
//        Steps (WMM2015 technical report, eqs. 7-17):
//         1. Geodetic (WGS-84: A = 6378.137 km, 1/f = 298.257223563) -> geocentric
//              Rc = A / sqrt(1 - e2 sin^2(lat)),  e2 = f(2-f)
//              p  = (Rc + h) cos(lat),   z = (Rc(1-e2) + h) sin(lat)
//              r  = sqrt(p^2 + z^2),     lat' = asin(z / r)
//         2. Time-adjusted coefficients (secular variation from epoch 2015.0)
//              g(t) = g + (t - 2015.0) gdot,   h(t) = h + (t - 2015.0) hdot
//         3. Spherical-harmonic synthesis to degree/order 12 with Schmidt
//            semi-normalised associated Legendre functions P_n^m(sin lat'),
//            reference radius a = 6371.2 km:
//              X' = -sum_n (a/r)^(n+2) sum_m (g cos(m lon) + h sin(m lon)) dP_n^m/dlat'
//              Y' = 1/cos(lat') sum_n (a/r)^(n+2) sum_m m (g sin(m lon) - h cos(m lon)) P_n^m
//              Z' = -sum_n (n+1) (a/r)^(n+2) sum_m (g cos(m lon) + h sin(m lon)) P_n^m
//            (Legendre functions by the standard Schmidt recursions in
//             colatitude; at the geographic pole the 1/cos(lat') limit is
//             taken analytically with P_n^1/sin(colat).)
//         4. Rotate from geocentric back to geodetic NED:
//              X = X' cos(lat'-lat) - Z' sin(lat'-lat)
//              Y = Y'
//              Z = X' sin(lat'-lat) + Z' cos(lat'-lat)
//
// PORTS: detumbling_wxB.m line 134
//            B = wrldmagm(Altitude, lat(count), long(count), dy, '2015') ;  %gives the magnetic field vector in ECEF
//        The comment is wrong: MATLAB returns NED, not ECEF.  This function
//        returns NED (correct MATLAB behaviour); the app keeps the original's
//        misuse of it as ECEF (ORIGINAL QUIRK, see docs/detumbling_wxB.md).
//
// WHY:   Magnetorquers can only produce torque m x B, so the geomagnetic field
//        along the orbit is THE environment model for magnetic detumbling: it
//        sets the available torque and is what the magnetometer measures.
//
// UNITS: height_m [m above the WGS-84 ellipsoid], lat_deg/lon_deg [deg,
//        geodetic], dyear [decimal year]; returns 3x1 [nT] NED.
//        Only model "2015" is available (others throw std::invalid_argument).
//        Like MATLAB, a dyear outside [2015, 2020] or a height outside
//        [-1 km, 850 km] still computes but warns (once per process here).
// -----------------------------------------------------------------------------
ml::Mat wrldmagm(double height_m, double lat_deg, double lon_deg, double dyear, const std::string& model) {
    if (model != "2015")
        throw std::invalid_argument("wrldmagm: only the '2015' epoch (WMM2015) is available in ADCS-1, got '" + model + "'");
    const WmmCoeffs& C = coeffs();

    static std::once_flag warn_t, warn_h;
    if (dyear < C.epoch || dyear > C.epoch + 5.0)
        std::call_once(warn_t, [&] { std::cerr << "WARNING (adcs::wrldmagm): decimal year " << dyear << " outside the WMM2015 validity range [2015, 2020]\n"; });
    if (height_m < -1000.0 || height_m > 850000.0)
        std::call_once(warn_h, [&] { std::cerr << "WARNING (adcs::wrldmagm): height " << height_m << " m outside the WMM range [-1000, 850000] m\n"; });

    // ---- 1. geodetic -> geocentric (WGS-84) ---------------------------------
    const double A = 6378.137;               // km, WGS-84 semi-major axis
    const double F = 1.0 / 298.257223563;    // WGS-84 flattening
    const double E2 = F * (2.0 - F);         // first eccentricity squared
    const double RE = 6371.2;                // km, geomagnetic reference radius
    const double hkm = height_m / 1000.0;
    const double lat = lat_deg * ml::pi / 180.0;
    const double lon = lon_deg * ml::pi / 180.0;
    const double slat = std::sin(lat), clat = std::cos(lat);
    const double Rc = A / std::sqrt(1.0 - E2 * slat * slat);
    const double p = (Rc + hkm) * clat;
    const double z = (Rc * (1.0 - E2) + hkm) * slat;
    const double r = std::sqrt(p * p + z * z);
    const double latc = std::asin(z / r);  // geocentric latitude

    // ---- 2. time adjustment --------------------------------------------------
    const double dt = dyear - C.epoch;

    // ---- 3. Legendre functions in colatitude theta = pi/2 - latc -------------
    //  ct = cos(theta) = sin(latc), st = sin(theta) = cos(latc)
    const double ct = std::sin(latc), st = std::cos(latc);
    double P[NMAX + 1][NMAX + 1] = {}, dP[NMAX + 1][NMAX + 1] = {};  // dP = dP/dtheta
    double S[NMAX + 1] = {};  // S[n] = P[n][1]/sin(theta), regular at the pole
    P[0][0] = 1.0;
    dP[0][0] = 0.0;
    S[1] = 1.0;
    for (int n = 1; n <= C.nmax; ++n) {
        for (int m = 0; m <= n; ++m) {
            if (m == n) {
                if (n == 1) {
                    P[1][1] = st;
                    dP[1][1] = ct;
                } else {
                    const double k = std::sqrt((2.0 * n - 1.0) / (2.0 * n));
                    P[n][n] = k * st * P[n - 1][n - 1];
                    dP[n][n] = k * (ct * P[n - 1][n - 1] + st * dP[n - 1][n - 1]);
                }
            } else {
                const double k1 = 2.0 * n - 1.0;
                const double k2 = std::sqrt(double((n - 1) * (n - 1) - m * m));  // 0 when m == n-1
                const double k3 = std::sqrt(double(n * n - m * m));
                const double Pnm2 = (n >= 2) ? P[n - 2][m] : 0.0;
                const double dPnm2 = (n >= 2) ? dP[n - 2][m] : 0.0;
                P[n][m] = (k1 * ct * P[n - 1][m] - k2 * Pnm2) / k3;
                dP[n][m] = (k1 * (ct * dP[n - 1][m] - st * P[n - 1][m]) - k2 * dPnm2) / k3;
            }
        }
        if (n >= 2) {
            const double k1 = 2.0 * n - 1.0;
            const double k2 = std::sqrt(double((n - 1) * (n - 1) - 1));
            const double k3 = std::sqrt(double(n * n - 1));
            S[n] = (k1 * ct * S[n - 1] - k2 * S[n - 2]) / k3;
        }
    }

    // ---- synthesis -----------------------------------------------------------
    double Xp = 0.0, Yp = 0.0, Zp = 0.0, Ypole = 0.0;
    const double ratio = RE / r;
    double ar = ratio * ratio;  // (a/r)^(n+2) built up below, starts at (a/r)^2
    for (int n = 1; n <= C.nmax; ++n) {
        ar *= ratio;  // (a/r)^(n+2)
        for (int m = 0; m <= n; ++m) {
            const double gnm = C.g[n][m] + dt * C.gd[n][m];
            const double hnm = C.h[n][m] + dt * C.hd[n][m];
            const double cm = std::cos(m * lon), sm = std::sin(m * lon);
            const double t = gnm * cm + hnm * sm;
            Xp += ar * t * dP[n][m];  // -dP/dlat' == +dP/dtheta
            Yp += ar * m * (gnm * sm - hnm * cm) * P[n][m];
            Zp -= (n + 1.0) * ar * t * P[n][m];
            if (m == 1) Ypole += ar * (gnm * sm - hnm * cm) * S[n];
        }
    }
    if (st > 1e-10) Yp /= st;
    else Yp = Ypole;  // geographic pole: only m = 1 terms survive the 1/sin limit

    // ---- 4. geocentric -> geodetic NED ---------------------------------------
    const double psi = latc - lat;
    const double X = Xp * std::cos(psi) - Zp * std::sin(psi);
    const double Y = Yp;
    const double Z = Xp * std::sin(psi) + Zp * std::cos(psi);
    return ml::Mat::col({X, Y, Z});
}

}  // namespace adcs
