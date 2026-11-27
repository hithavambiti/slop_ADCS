// =============================================================================
//  ADCS-1 :: tests/test_determination.cpp
// -----------------------------------------------------------------------------
//  No framework: prints PASS/FAIL per check, exits nonzero on any failure.
//
//  1. Quat_QUEST recovers a known attitude EXACTLY from noiseless vectors
//     (compared as attitude matrices, so q and -q are both accepted), for a
//     set of attitudes and vector pairs.
//  2. Quat_QUEST is the same computation as the inline QUEST of quest_main.m
//     (checked indirectly: with noiseless data it returns the truth, and
//     weights 0.5/0.5 make lambda_max = 1 -> rho = 1 + tr(B)).
//  3. Substitute workspace generator consistency:
//       |Magnetic_Field_Body| == |Magnetic_Field_ECI|
//       |Sun_Intensity_*| == 1
//       theta == 0 (to rounding) with the TRUE attitude, for faces 1, 6, 2,
//         using exactly the scripts' formula acosd(dot(A*Area(:,f,T),
//         Area_Body(:,f))/(norm*norm)),
//       Magnetic_Field_Body == A_true * Magnetic_Field_ECI,
//       orbit radius ~ a, field magnitude plausible for 600 km LEO.
//  4. CSV round trip of the workspace (save -> load gives the same numbers).
// =============================================================================
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>

#include "adcs/determination.hpp"
#include "adcs/env_dynamics.hpp"
#include "adcs/workspace.hpp"

using namespace adcs;
using ml::Mat;

static int g_fail = 0;
static void check(bool ok, const std::string& what, double val = NAN) {
    std::printf("%s  %s", ok ? "PASS" : "FAIL", what.c_str());
    if (!std::isnan(val)) std::printf("   (%.3e)", val);
    std::printf("\n");
    if (!ok) ++g_fail;
}
static double maxabs(const Mat& M) {
    double m = 0;
    for (double v : M.raw()) m = std::max(m, std::fabs(v));
    return m;
}
static Mat unit(const Mat& v) { return v / ml::norm(v); }

int main() {
    // ---------------------------------------------------------------- 1 ----
    {
        const Mat qs[] = {
            Mat::col({0.5, 0.5, 0.0, 0.70710678118654752}),
            Mat::col({0.0, 0.0, 0.0, 1.0}),
            Mat::col({0.1, -0.7, 0.3, 0.2}),
            Mat::col({-0.9, 0.1, 0.2, -0.05}),  // small scalar part
            Mat::col({0.3, 0.3, -0.3, 0.85}),
        };
        const Mat r1s[] = {Mat::col({1, 0, 0}), Mat::col({0.3, -0.5, 0.8}), Mat::col({-0.2, 0.9, 0.1})};
        const Mat r2s[] = {Mat::col({0, 1, 0}), Mat::col({0.6, 0.6, -0.2}), Mat::col({0.7, 0.1, 0.7})};
        double worst = 0;
        for (const Mat& q0 : qs) {
            const Mat qt = unit(q0);
            const Mat At = attitude_matrix(qt);
            for (int k = 0; k < 3; ++k) {
                const Mat r1 = unit(r1s[k]), r2 = unit(r2s[k]);
                const Mat b1 = At * r1, b2 = At * r2;
                const Mat q = Quat_QUEST(b1, b2, r1, r2);
                worst = std::max(worst, maxabs(attitude_matrix(q) - At));
                worst = std::max(worst, std::fabs(ml::norm(q) - 1.0));
            }
        }
        check(worst < 1e-9, "Quat_QUEST recovers known attitude from noiseless vectors (max |A_est-A_true|)", worst);

        // Noisy-but-small check: estimate within ~0.1 deg for 0.1 % noise.
        const Mat qt = unit(qs[2]);
        const Mat At = attitude_matrix(qt);
        const Mat r1 = unit(r1s[1]), r2 = unit(r2s[1]);
        const Mat b1 = unit(At * r1 + Mat::col({0.0007, -0.0004, 0.0009}));
        const Mat b2 = unit(At * r2 + Mat::col({-0.0008, 0.0002, 0.0005}));
        const Mat Ae = attitude_matrix(Quat_QUEST(b1, b2, r1, r2));
        const double ang = ml::acosd(std::min(1.0, (ml::trace(Ae * ml::t(At)) - 1) / 2));
        check(ang < 0.2, "Quat_QUEST with 1e-3 perturbations is within 0.2 deg (deg)", ang);
    }

    // ---------------------------------------------------------------- 2 ----
    {
        // attitude_matrix is the listing's formula (spot check one element of
        // each transposed position) and orthonormal.
        const Mat q = unit(Mat::col({0.1, -0.7, 0.3, 0.2}));
        const Mat A = attitude_matrix(q);
        const double a12 = 2 * (q(4) * q(3) + q(1) * q(2));  // row 2 col 1 before the '
        const double a31 = 2 * (q(4) * q(2) + q(1) * q(3));  // row 1 col 3 before the '
        check(std::fabs(A(1, 2) - a12) < 1e-15 && std::fabs(A(3, 1) - a31) < 1e-15,
              "attitude_matrix == listing formula incl. trailing transpose");
        check(maxabs(A * ml::t(A) - ml::eye(3)) < 1e-14, "attitude_matrix orthonormal");
    }

    // ---------------------------------------------------------------- 3 ----
    WorkspaceConfig cfg;
    cfg.N = 5600;
    const Workspace ws = generate_workspace(cfg);
    {
        bool shape_ok = true;
        try { ws.require(5400, "test"); } catch (const std::exception& e) { shape_ok = false; std::printf("%s\n", e.what()); }
        check(shape_ok && ws.N == 5600, "generated workspace shapes (3xN, 3x6xN, 3x6), N=5600");

        double dB = 0, dS1 = 0, dS2 = 0, dth = 0, dBA = 0, Rerr = 0, Bmin = 1e300, Bmax = 0, dArea = 0;
        const std::size_t faces[] = {1, 6, 2};
        for (std::size_t T = 1; T <= ws.N; ++T) {
            const Mat Beci = ws.Magnetic_Field_ECI.colv(T), Bb = ws.Magnetic_Field_Body.colv(T);
            dB = std::max(dB, std::fabs(ml::norm(Bb) - ml::norm(Beci)) / ml::norm(Beci));
            dS1 = std::max(dS1, std::fabs(ml::norm(ws.Sun_Intensity_Satellite.colv(T)) - 1));
            dS2 = std::max(dS2, std::fabs(ml::norm(ws.Sun_Intensity_Body.colv(T)) - 1));
            const Mat A = attitude_matrix(ws.Quaternion_True.colv(T));
            dBA = std::max(dBA, maxabs(A * Beci - Bb) / ml::norm(Beci));
            for (std::size_t f : faces) {
                const Mat est = A * ws.Area.col(f, T);
                const Mat ab = ws.Area_Body.colv(f);
                // theta = acosd(dot(est,ab)/(norm(est)*norm(ab))): acos near 1
                // amplifies rounding (1-1e-16 -> 8e-7 deg), so allow 1e-5 deg.
                const double c = ml::dot(est, ab) / (ml::norm(est) * ml::norm(ab));
                const double th = ml::acosd(std::min(1.0, c));
                dth = std::max(dth, th);
                dArea = std::max(dArea, maxabs(est - ab));
            }
            Rerr = std::max(Rerr, std::fabs(ml::norm(ws.Position_ECI.colv(T)) - cfg.a));
            Bmin = std::min(Bmin, ml::norm(Beci));
            Bmax = std::max(Bmax, ml::norm(Beci));
        }
        check(dB < 1e-12, "|Magnetic_Field_Body| == |Magnetic_Field_ECI| (max rel diff)", dB);
        check(dS1 < 1e-12, "|Sun_Intensity_Satellite| == 1", dS1);
        check(dS2 < 1e-12, "|Sun_Intensity_Body| == 1", dS2);
        check(dBA < 1e-12, "Magnetic_Field_Body == A(q_true)*Magnetic_Field_ECI (max rel diff)", dBA);
        check(dArea < 1e-14, "A(q_true)*Area(:,f,T) == Area_Body(:,f) for f=1,6,2 (m^2)", dArea);
        check(dth < 1e-5, "theta == 0 with the true attitude, faces 1/6/2 (deg)", dth);
        check(Rerr < 1000.0, "orbit radius within 1 km of a=6978 km (e=7.15e-5 -> ae=499 m) (m)", Rerr);
        std::printf("      |B| range over the orbit: %.0f .. %.0f nT\n", Bmin, Bmax);
        check(Bmin > 15000 && Bmax < 60000, "|B| in a plausible 600 km LEO range (15000..60000 nT)");
        // Sun at vernal equinox: declination ~ 0
        const Mat s1 = ws.Sun_Intensity_Satellite.colv(1);
        const double dec = ml::asind(s1(3));
        check(std::fabs(dec) < 0.5, "sun declination ~0 at 2019-03-21 epoch (deg)", dec);
        // Area_Body geometry
        const Mat AB = ws.Area_Body;
        check(std::fabs(AB(1, 1) - 0.03) < 1e-15 && std::fabs(AB(2, 2) - 0.01) < 1e-15 &&
                  std::fabs(AB(3, 6) + 0.03) < 1e-15,
              "Area_Body column order 1:+x(0.03) 2:+y(0.01) ... 6:-z(-0.03)");
        // Torque-free truth: |H| = |J w| is an invariant (|w| itself is not).
        // Explicit-Euler Satellite_Rotation drifts slightly; require < 0.1 %.
        const double H1 = ml::norm(cfg.J * ws.Ang_Vel_Satellite.colv(1));
        const double HN = ml::norm(cfg.J * ws.Ang_Vel_Satellite.colv(ws.N));
        check(std::fabs(HN - H1) / H1 < 1e-3, "torque-free truth: |J w| conserved to 0.1 % over N steps",
              std::fabs(HN - H1) / H1);
        // Truth quaternions stay unit (Quaternion_Dynamics normalises)
        double qn = 0;
        for (std::size_t T = 1; T <= ws.N; ++T) qn = std::max(qn, std::fabs(ml::norm(ws.Quaternion_True.colv(T)) - 1));
        check(qn < 1e-12, "truth quaternions unit norm", qn);
    }

    // ---------------------------------------------------------------- 4 ----
    {
        WorkspaceConfig c2;
        c2.N = 50;
        const Workspace small = generate_workspace(c2);
        const std::string dir =
            (std::filesystem::temp_directory_path() / ("adcs1_test_ws_" + std::to_string(::getpid()))).string();
        save_workspace_csv(small, dir);
        const Workspace back = load_workspace_csv(dir);
        double d = 0;
        d = std::max(d, maxabs(back.Magnetic_Field_ECI - small.Magnetic_Field_ECI));
        d = std::max(d, maxabs(back.Sun_Intensity_Body - small.Sun_Intensity_Body));
        d = std::max(d, maxabs(back.Area_Body - small.Area_Body));
        d = std::max(d, maxabs(back.Ang_Vel_Satellite - small.Ang_Vel_Satellite));
        for (std::size_t T = 1; T <= 50; ++T)
            for (std::size_t f = 1; f <= 6; ++f) d = std::max(d, maxabs(back.Area.col(f, T) - small.Area.col(f, T)));
        check(back.N == 50 && d == 0.0, "workspace CSV round trip is exact (17 digits)", d);
        std::filesystem::remove_all(dir);
    }

    std::printf("%s: %d failure(s)\n", g_fail ? "FAILED" : "ALL PASSED", g_fail);
    return g_fail ? 1 : 0;
}
