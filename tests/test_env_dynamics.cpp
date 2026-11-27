// =============================================================================
//  ADCS-1 :: tests/test_env_dynamics.cpp
// -----------------------------------------------------------------------------
//  Self-checking test of the env_dynamics helpers (include/adcs/env_dynamics.hpp,
//  src/env/*.cpp).  No framework: prints PASS/FAIL per check and returns a
//  nonzero exit code if anything fails (CTest picks that up).
//
//  WMM reference values: the official NOAA "WMM2015 Test Values" table
//  (https://www.ngdc.noaa.gov/geomag/WMM/data/WMM2015/WMM2015testvalues.pdf,
//  copy in data/WMM2015testvalues.pdf / .txt), given to 0.1 nT.
// =============================================================================
#include <cmath>
#include <cstdio>
#include <string>

#include "adcs/env_dynamics.hpp"

using namespace adcs;
using ml::Mat;

static int g_fail = 0, g_pass = 0;

static void check(bool ok, const std::string& what, double got = NAN, double want = NAN) {
    if (ok) {
        ++g_pass;
        std::printf("PASS  %s\n", what.c_str());
    } else {
        ++g_fail;
        std::printf("FAIL  %s   (got %.17g, want %.17g)\n", what.c_str(), got, want);
    }
}
static void near(double got, double want, double tol, const std::string& what) {
    check(std::fabs(got - want) <= tol, what, got, want);
}

static double max_abs(const Mat& A) {
    double m = 0;
    for (double x : A.raw()) m = std::max(m, std::fabs(x));
    return m;
}

// Hamilton quaternion product for scalar-last 4-vectors (independent of the
// library) used to cross-check attitude_matrix.
static Mat qmul_hamilton(const Mat& p, const Mat& q) {
    const double pw = p(4), qw = q(4);
    Mat pv = Mat::col({p(1), p(2), p(3)}), qv = Mat::col({q(1), q(2), q(3)});
    Mat v = pw * qv + qw * pv + ml::cross(pv, qv);
    return Mat::col({v(1), v(2), v(3), pw * qw - ml::dot(pv, qv)});
}

int main() {
    // ---------------------------------------------------------------- decyear
    // 2019-03-21 00:00:00: 31+28+20 = 79 full days elapsed, 2019 not leap.
    near(decyear(2019, 3, 21, 0, 0, 0), 2019.0 + 79.0 / 365.0, 1e-12, "decyear 2019-03-21 00:00");
    // Script start 2019-03-21 03:28:00
    near(decyear(2019, 3, 21, 3, 28, 0), 2019.0 + (79.0 + (3 * 3600.0 + 28 * 60.0) / 86400.0) / 365.0, 1e-12,
         "decyear 2019-03-21 03:28 (sim start)");
    // seconds carry: 3:28:3600 == 4:28:00 ; 3:28:11600 == 6:41:20
    near(decyear(2019, 3, 21, 3, 28, 3600), decyear(2019, 3, 21, 4, 28, 0), 1e-12, "decyear seconds carry 3600 s");
    near(decyear(2019, 3, 21, 3, 28, 11600), decyear(2019, 3, 21, 6, 41, 20), 1e-12, "decyear seconds carry 11600 s");
    // carry across a year end: 2019-12-31 23:59:90 == 2020-01-01 00:00:30, 2020 leap
    near(decyear(2019, 12, 31, 23, 59, 90), 2020.0 + 30.0 / 86400.0 / 366.0, 1e-12, "decyear carry into next (leap) year");
    // leap year: 2020-03-01 is day 31+29 = 60 elapsed of 366
    near(decyear(2020, 3, 1, 0, 0, 0), 2020.0 + 60.0 / 366.0, 1e-12, "decyear leap year 2020-03-01");
    near(decyear(2000, 3, 1, 0, 0, 0), 2000.0 + 60.0 / 366.0, 1e-12, "decyear leap year 2000 (div by 400)");
    near(decyear(2100, 3, 1, 0, 0, 0), 2100.0 + 59.0 / 365.0, 1e-12, "decyear non-leap 2100 (div by 100)");
    near(decyear(2015, 1, 1, 0, 0, 0), 2015.0, 0.0, "decyear 2015-01-01 == 2015.0 exactly");

    // ----------------------------------------------------------- position_eci
    {
        const double a = 6978000;
        double worst = 0;
        for (int k = 0; k < 360; k += 7) {
            Mat r = position_eci(a, 0.0, 97.8 * ml::pi / 180, ml::pi, 337.5 * ml::pi / 180, k * ml::pi / 180);
            worst = std::max(worst, std::fabs(ml::norm(r) - a));
        }
        near(worst, 0.0, 1e-6, "position_eci circular orbit |r| == a (max error, m)");

        // e = 0.3: |r| = a(1 - e cos E) with E solving Kepler; check against
        // an independent bisection solve and that r lies in the orbit plane.
        const double e = 0.3, i = 0.6, w = 1.1, o = 2.3;
        const Mat hhat = Mat::col({std::sin(o) * std::sin(i), -std::cos(o) * std::sin(i), std::cos(i)});
        double worst_r = 0, worst_plane = 0;
        for (int k = -20; k <= 40; ++k) {
            const double M = 0.37 * k;
            double lo = M - 1.0, hi = M + 1.0;  // E - e sinE - M is monotone
            for (int it = 0; it < 200; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (mid - e * std::sin(mid) - M > 0) hi = mid; else lo = mid;
            }
            const double E = 0.5 * (lo + hi);
            Mat r = position_eci(a, e, i, w, o, M);
            worst_r = std::max(worst_r, std::fabs(ml::norm(r) - a * (1 - e * std::cos(E))));
            worst_plane = std::max(worst_plane, std::fabs(ml::dot(r, hhat)));
        }
        near(worst_r, 0.0, 1e-6, "position_eci e=0.3 |r| == a(1-e cosE) (Kepler consistency, m)");
        near(worst_plane, 0.0, 1e-6, "position_eci e=0.3 r in orbit plane (r . h_hat, m)");
        // perigee direction at M=0: unit vector of R3(-o)R1(-i)R3(-w) x_hat
        Mat rp = position_eci(a, e, i, w, o, 0.0);
        const Mat P = Mat::col({std::cos(o) * std::cos(w) - std::sin(o) * std::sin(w) * std::cos(i),
                                std::sin(o) * std::cos(w) + std::cos(o) * std::sin(w) * std::cos(i),
                                std::sin(w) * std::sin(i)});
        near(max_abs(rp - a * (1 - e) * P), 0.0, 1e-6, "position_eci perigee at M=0 along P-vector");
    }

    // --------------------------------------------------------------- ecef2eci
    for (double T : {0.0, 1234.5, 11600.0, 86164.0}) {
        Mat A = ecef2eci(T);
        near(max_abs(ml::t(A) * A - ml::eye(3)), 0.0, 1e-15, "ecef2eci orthonormal T=" + std::to_string(T));
        near(ml::det(A), 1.0, 1e-15, "ecef2eci det == 1 T=" + std::to_string(T));
    }
    {
        // a quarter Earth rotation maps ECEF x to ECI y
        const double Tq = (ml::pi / 2) / OMEGA_EARTH;
        Mat v = ecef2eci(Tq) * Mat::col({1, 0, 0});
        near(max_abs(v - Mat::col({0, 1, 0})), 0.0, 1e-12, "ecef2eci quarter turn: x_ecef -> y_eci");
    }

    // --------------------------------------------------------------- Lat_Long
    {
        const double s = 1.0 / std::sqrt(2.0);
        auto ll = Lat_Long(Mat::col({7000e3 * 0.5, 7000e3 * 0.5, 7000e3 * s}), 0.0, 0.0);
        near(ll.first, 45.0, 1e-12, "Lat_Long lat of (1/2,1/2,1/sqrt2) at T=0");
        near(ll.second, 45.0, 1e-12, "Lat_Long long of (1/2,1/2,1/sqrt2) at T=0");
        ll = Lat_Long(Mat::col({-1, 0, 0}), 0.0, 0.0);
        near(std::fabs(ll.second), 180.0, 1e-12, "Lat_Long long of -x is +/-180");
        // after the Earth turned 90 deg, the ECI +y direction is over long 0
        ll = Lat_Long(Mat::col({0, 6978e3, 0}), (ml::pi / 2) / OMEGA_EARTH, 0.0);
        near(ll.first, 0.0, 1e-12, "Lat_Long lat after quarter turn");
        near(ll.second, 0.0, 1e-9, "Lat_Long long after quarter turn");
        // theta0 offset of 30 deg shifts longitude by -30
        ll = Lat_Long(Mat::col({1, 0, 0}), 0.0, 30.0);
        near(ll.second, -30.0, 1e-12, "Lat_Long theta0 = 30 deg");
        // inverse consistency with ecef2eci
        Mat r_ecef = Mat::col({cos(0.3) * cos(-2.0), cos(0.3) * sin(-2.0), sin(0.3)});
        ll = Lat_Long(ecef2eci(5000.0) * r_ecef, 5000.0, 0.0);
        near(ll.first, 0.3 * 180 / ml::pi, 1e-10, "Lat_Long o ecef2eci lat round trip");
        near(ll.second, -2.0 * 180 / ml::pi, 1e-10, "Lat_Long o ecef2eci long round trip");
    }

    // -------------------------------------------------------- attitude_matrix
    {
        Mat q = Mat::col({0.3, -0.2, 0.5, 0});
        q(4) = std::sqrt(1 - 0.09 - 0.04 - 0.25);
        Mat A = attitude_matrix(q);
        near(max_abs(ml::t(A) * A - ml::eye(3)), 0.0, 1e-15, "attitude_matrix orthonormal");
        near(ml::det(A), 1.0, 1e-15, "attitude_matrix det == 1");
        // A(q) v == vector part of q^-1 (x) [v;0] (x) q  (Hamilton product),
        // i.e. A(q) is the transpose of the active rotation R(q) v = q v q*.
        Mat v = Mat::col({1.0, -2.0, 0.7});
        Mat qc = Mat::col({-q(1), -q(2), -q(3), q(4)});
        Mat r = qmul_hamilton(qmul_hamilton(qc, Mat::col({v(1), v(2), v(3), 0})), q);
        near(max_abs(A * v - Mat::col({r(1), r(2), r(3)})), 0.0, 1e-14, "attitude_matrix A(q)v == q* v q (frame rotation)");
        // 90 deg about z (q = [0 0 sin45 cos45]): inertial x reads as body -y
        Mat qz = Mat::col({0, 0, std::sin(ml::pi / 4), std::cos(ml::pi / 4)});
        near(max_abs(attitude_matrix(qz) * Mat::col({1, 0, 0}) - Mat::col({0, -1, 0})), 0.0, 1e-15,
             "attitude_matrix 90 deg about z: x_I -> -y_B");
        near(max_abs(attitude_matrix(Mat::col({0, 0, 0, 1})) - ml::eye(3)), 0.0, 0.0, "attitude_matrix identity q");
    }

    // ------------------------------------------------------------------ Omega
    {
        Mat w = Mat::col({0.1, -0.2, 0.3});
        Mat Om = Omega(w);
        near(max_abs(Om + ml::t(Om)), 0.0, 0.0, "Omega skew-symmetric");
        near(max_abs(Om * Om + ml::dot(w, w) * ml::eye(4)), 0.0, 1e-16, "Omega^2 == -|w|^2 I4");
    }

    // --------------------------------------------------------------------- sig
    check(sig(-3.2) == -1 && sig(0.0) == 0 && sig(1e-300) == 1, "sig == MATLAB sign");

    // ----------------------------------------------------- Satellite_Rotation
    {
        const Mat J = Mat(3, 3, {2190, -4.324, -1.884, -4.324, 647, 3.476, -1.884, 3.476, 2227}) * 1e-5;
        const Mat w0 = Mat::col({-0.2, 0.25, 0.2});
        auto drift = [&](double dt, double Tend) {
            Mat w = w0;
            const double E0 = 0.5 * ml::dot(w, J * w), H0 = ml::norm(J * w);
            const int N = int(std::lround(Tend / dt));
            for (int k = 0; k < N; ++k) w = Satellite_Rotation(w, J, Mat::col({0, 0, 0}), dt).first;
            return std::make_pair(std::fabs(0.5 * ml::dot(w, J * w) - E0) / E0, std::fabs(ml::norm(J * w) - H0) / H0);
        };
        auto d1 = drift(1e-3, 10.0), d2 = drift(5e-4, 10.0);
        std::printf("      torque-free 10 s: dt=1e-3 dE/E=%.3e dH/H=%.3e ; dt=5e-4 dE/E=%.3e dH/H=%.3e\n", d1.first,
                    d1.second, d2.first, d2.second);
        check(d1.first < 1e-3 && d1.second < 1e-3, "Satellite_Rotation torque-free energy/momentum drift < 1e-3 (dt=1e-3, 10 s)");
        check(d2.first < 0.6 * d1.first && d2.second < 0.6 * d1.second, "Satellite_Rotation drift ~ O(dt) (halves with dt)");
        // w_dot matches Euler's equation with torque
        Mat L = Mat::col({1e-6, -2e-6, 3e-6});
        auto sr = Satellite_Rotation(w0, J, L, 0.014);
        near(max_abs(J * sr.second + ml::cross(w0, J * w0) - L), 0.0, 1e-18, "Satellite_Rotation J w_dot + w x Jw == L");
        near(max_abs(sr.first - (w0 + 0.014 * sr.second)), 0.0, 1e-17, "Satellite_Rotation explicit Euler step");
    }

    // ---------------------------------------------------- Quaternion_Dynamics
    {
        const Mat w = Mat::col({-0.2, 0.25, 0.2});
        const Mat q0 = Mat::col({0.5, 0.5, 0, 1 / std::sqrt(2.0)});
        const double dt = 0.014, Tend = 100.0;
        const int N = int(std::lround(Tend / dt));
        Mat q = q0;
        double worst_norm = 0;
        for (int k = 0; k < N; ++k) {
            q = Quaternion_Dynamics(q, w, Mat::col({0, 0, 0}), dt);
            worst_norm = std::max(worst_norm, std::fabs(ml::norm(q) - 1));
        }
        near(worst_norm, 0.0, 1e-15, "Quaternion_Dynamics keeps |q| == 1");
        const double wn = ml::norm(w), ang = 0.5 * wn * N * dt;
        Mat q_exact = (std::cos(ang) * ml::eye(4) + (std::sin(ang) / wn) * Omega(w)) * q0;
        const double err = max_abs(q - q_exact);
        std::printf("      constant-w closed form after %g s: max |q - q_exact| = %.3e\n", Tend, err);
        near(err, 0.0, 1e-4, "Quaternion_Dynamics matches closed form exp(0.5 Omega t) q0");
        // and the propagated attitude follows dA/dt = -[w x] A
        Mat q1 = Quaternion_Dynamics(q0, w, Mat::col({0, 0, 0}), 1e-6);
        Mat dA = (attitude_matrix(q1) - attitude_matrix(q0)) / 1e-6;
        Mat wx(3, 3, {0, -w(3), w(2), w(3), 0, -w(1), -w(2), w(1), 0});
        near(max_abs(dA + wx * attitude_matrix(q0)), 0.0, 1e-5, "Quaternion_Dynamics consistent with dA/dt = -[w x]A");
    }

    // --------------------------------------------------------------- wrldmagm
    {
        // NOAA WMM2015 test values: {dyear, alt km, lat, lon, X, Y, Z} [nT]
        const double tv[12][7] = {
            {2015.0, 0, 80, 0, 6627.1, -445.9, 54432.3},       {2015.0, 0, 0, 120, 39518.2, 392.9, -11252.4},
            {2015.0, 0, -80, 240, 5797.3, 15761.1, -52919.1},  {2015.0, 100, 80, 0, 6314.3, -471.6, 52269.8},
            {2015.0, 100, 0, 120, 37535.6, 364.4, -10773.4},   {2015.0, 100, -80, 240, 5613.1, 14791.5, -50378.6},
            {2017.5, 0, 80, 0, 6599.4, -317.1, 54459.2},       {2017.5, 0, 0, 120, 39571.4, 222.5, -11030.1},
            {2017.5, 0, -80, 240, 5873.8, 15781.4, -52687.9},  {2017.5, 100, 80, 0, 6290.5, -348.5, 52292.7},
            {2017.5, 100, 0, 120, 37585.5, 209.5, -10564.2},   {2017.5, 100, -80, 240, 5683.5, 14808.8, -50163.0}};
        for (const auto& t : tv) {
            Mat B = wrldmagm(t[1] * 1000.0, t[2], t[3], t[0], "2015");
            char lbl[128];
            std::snprintf(lbl, sizeof lbl, "wrldmagm NOAA test value %.1f h=%gkm lat=%g lon=%g", t[0], t[1], t[2], t[3]);
            const double err = std::max({std::fabs(B(1) - t[4]), std::fabs(B(2) - t[5]), std::fabs(B(3) - t[6])});
            near(err, 0.0, 0.051, std::string(lbl) + " (max |dXYZ| nT, table rounded to 0.1)");
        }
        // magnitude plausibility at 600 km along the detumbling orbit's latitudes
        double Fmin = 1e9, Fmax = 0;
        for (double lat = -89; lat <= 89; lat += 4)
            for (double lon = -180; lon < 180; lon += 10) {
                const double F = ml::norm(wrldmagm(600000, lat, lon, 2019.2169, "2015"));
                Fmin = std::min(Fmin, F);
                Fmax = std::max(Fmax, F);
            }
        std::printf("      |B| at 600 km, 2019.22: min %.1f nT, max %.1f nT\n", Fmin, Fmax);
        check(Fmin > 15000 && Fmax < 65000 && Fmax > 40000, "wrldmagm |B| at 600 km plausible (15000..65000 nT, max > 40000)");
        // pole is finite and equals the limit
        Mat Bp = wrldmagm(0, 90, 0, 2015.0, "2015"), Bn = wrldmagm(0, 90 - 1e-7, 0, 2015.0, "2015");
        near(max_abs(Bp - Bn), 0.0, 0.05, "wrldmagm finite and continuous at the geographic pole");
        bool threw = false;
        try { wrldmagm(0, 0, 0, 2015.0, "2010"); } catch (const std::invalid_argument&) { threw = true; }
        check(threw, "wrldmagm rejects unsupported model epochs");
    }

    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
