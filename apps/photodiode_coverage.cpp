// =============================================================================
//  ADCS-1 :: apps/photodiode_coverage.cpp
// -----------------------------------------------------------------------------
//  Ports: matlab_original/photodiode_coverage_main.m
//         (PDR_Second_Draft_ADCS.pdf, Appendix 8.4.1, pp. 61-62)
//
//  ROLE IN THE ADCS
//  ----------------
//  Evaluates full-sky coarse sun-sensor coverage for Team Anant's 14-photodiode
//  arrangement (FOV h = 140 deg).  Outputs the four MATLAB plot series
//  (To1..To4: directions seen by 1, 2, 3, and >=4 photodiodes in azimuth and
//  elevation degrees) as CSV files, plus a summary CSV of direction counts.
//
//  USAGE
//  -----
//    photodiode_coverage [out_dir] [M_csv_path]
//      out_dir    : directory for output CSVs (default: ./out_photodiode_coverage)
//      M_csv_path : optional N x 3 CSV of celestial-sphere directions M;
//                   if omitted, uses geodesic icosahedron subdivision
//                   celestial_sphere_directions(20) (4002 directions).
// =============================================================================
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "adcs/matlab_shim.hpp"
#include "adcs/photodiode.hpp"

int main(int argc, char** argv) {
    using namespace adcs;
    namespace fs = std::filesystem;

    const std::string out_dir = (argc >= 2) ? argv[1] : "./out_photodiode_coverage";
    fs::create_directories(out_dir);

    // Matrix M (N x 3) of celestial-sphere directions is not defined in the
    // original MATLAB listing (PDR Ref. [2] cites Tegmark's icosahedron
    // pixelisation).  Allow loading a custom CSV via argv[2], or fall back to
    // the geodesic icosahedron substitute (resolution 20 -> 4002 directions).
    ml::Mat M;
    std::string m_source;
    if (argc >= 3) {
        M = load_directions_csv(argv[2]);
        m_source = argv[2];
    } else {
        M = celestial_sphere_directions(20);
        m_source = "geodesic_icosahedron(res=20)";
    }

    // --- Verbatim port of matlab_original/photodiode_coverage_main.m ---------
    // Lines 7-8:
    //   iter = size(M) ;
    //   iter = iter(1) ;
    const std::size_t iter = M.rows();

    // Lines 10-25: 14 x 2 [azimuth_deg, elevation_deg] photodiode orientations
    const ml::Mat Po = default_photodiode_angles_Po();

    // Lines 27-29:
    //   P = AEtoXYZ(Po) ;
    //   h = 140 ;
    //   T = SS_fov(M,P,h) ;
    const ml::Mat P = AEtoXYZ(Po);
    const double h = 140.0;
    const ml::Mat T = SS_fov(M, P, h);

    // Lines 31-34:
    //   T1 = zeros(iter,3) ; T2 = zeros(iter,3) ;
    //   T3 = zeros(iter,3) ; T4 = zeros(iter,3) ;
    ml::Mat T1 = ml::zeros(iter, 3);
    ml::Mat T2 = ml::zeros(iter, 3);
    ml::Mat T3 = ml::zeros(iter, 3);
    ml::Mat T4 = ml::zeros(iter, 3);

    // Count directions in each visibility class (including 0, which the
    // original script never stores in T1..T4).
    std::size_t c0 = 0, c1 = 0, c2 = 0, c3 = 0, c4 = 0;

    // Lines 36-49:
    //   for i = 1:iter
    //       if T(i,4) == 1, T1(i,:) = T(i,1:3) ; end
    //       if T(i,4) == 2, T2(i,:) = T(i,1:3) ; end
    //       if T(i,4) == 3, T3(i,:) = T(i,1:3) ; end
    //       if T(i,4) >= 4, T4(i,:) = T(i,1:3) ; end
    //   end
    // ORIGINAL QUIRK: rows of T1..T4 that do not belong to that class stay
    // [0, 0, 0], and XYZtoAE maps them to (0, 0) deg, creating a spurious
    // cluster of points at (0, 0) in every plotted series.  Preserved.
    for (std::size_t i = 1; i <= iter; ++i) {
        const double cnt = T(i, 4);
        if (cnt == 0.0) {
            ++c0;
        }
        if (cnt == 1.0) {
            ++c1;
            T1(i, 1) = T(i, 1);
            T1(i, 2) = T(i, 2);
            T1(i, 3) = T(i, 3);
        }
        if (cnt == 2.0) {
            ++c2;
            T2(i, 1) = T(i, 1);
            T2(i, 2) = T(i, 2);
            T2(i, 3) = T(i, 3);
        }
        if (cnt == 3.0) {
            ++c3;
            T3(i, 1) = T(i, 1);
            T3(i, 2) = T(i, 2);
            T3(i, 3) = T(i, 3);
        }
        if (cnt >= 4.0) {
            ++c4;
            T4(i, 1) = T(i, 1);
            T4(i, 2) = T(i, 2);
            T4(i, 3) = T(i, 3);
        }
    }

    // Lines 51-54:
    //   [To1x,To1y] = XYZtoAE(T1,iter) ;
    //   [To2x,To2y] = XYZtoAE(T2,iter) ;
    //   [To3x,To3y] = XYZtoAE(T3,iter) ;
    //   [To4x,To4y] = XYZtoAE(T4,iter) ;
    // ORIGINAL QUIRK: XYZtoAE.m defines only ONE output `X2 = [x2, y2]`, so the
    // two-output call in photodiode_coverage_main.m would error in MATLAB
    // ("Too many output arguments").  We unpack column 1 as To*x and column 2
    // as To*y.
    const ml::Mat To1 = XYZtoAE(T1, iter);
    const ml::Mat To2 = XYZtoAE(T2, iter);
    const ml::Mat To3 = XYZtoAE(T3, iter);
    const ml::Mat To4 = XYZtoAE(T4, iter);

    auto col_to_vec = [](const ml::Mat& m, std::size_t col) {
        std::vector<double> v(m.rows());
        for (std::size_t i = 1; i <= m.rows(); ++i) v[i - 1] = m(i, col);
        return v;
    };

    const std::vector<double> To1x = col_to_vec(To1, 1), To1y = col_to_vec(To1, 2);
    const std::vector<double> To2x = col_to_vec(To2, 1), To2y = col_to_vec(To2, 2);
    const std::vector<double> To3x = col_to_vec(To3, 1), To3y = col_to_vec(To3, 2);
    const std::vector<double> To4x = col_to_vec(To4, 1), To4y = col_to_vec(To4, 2);

    // Lines 56-65 (MATLAB `plot(To1x,To1y,'o')`, etc.) -> CSV outputs
    ml::write_csv(out_dir + "/To1_seen_by_1.csv", {"az_deg", "el_deg"}, {&To1x, &To1y});
    ml::write_csv(out_dir + "/To2_seen_by_2.csv", {"az_deg", "el_deg"}, {&To2x, &To2y});
    ml::write_csv(out_dir + "/To3_seen_by_3.csv", {"az_deg", "el_deg"}, {&To3x, &To3y});
    ml::write_csv(out_dir + "/To4_seen_by_4plus.csv", {"az_deg", "el_deg"}, {&To4x, &To4y});

    // Coverage summary CSV
    const double inv_n = (iter > 0) ? (100.0 / static_cast<double>(iter)) : 0.0;
    const std::vector<double> classes = {0.0, 1.0, 2.0, 3.0, 4.0};
    const std::vector<double> counts = {
        static_cast<double>(c0), static_cast<double>(c1),
        static_cast<double>(c2), static_cast<double>(c3), static_cast<double>(c4)
    };
    const std::vector<double> pcts = {
        c0 * inv_n, c1 * inv_n, c2 * inv_n, c3 * inv_n, c4 * inv_n
    };
    ml::write_csv(out_dir + "/coverage_summary.csv",
                  {"min_diodes_class_4_means_4plus", "direction_count", "percent"},
                  {&classes, &counts, &pcts});

    std::cout << std::fixed << std::setprecision(2)
              << "photodiode_coverage [" << m_source << ", N=" << iter << ", h=" << h << " deg]: "
              << "0-diodes=" << c0 << " (" << c0 * inv_n << "%), "
              << "1-diode=" << c1 << " (" << c1 * inv_n << "%), "
              << "2-diodes=" << c2 << " (" << c2 * inv_n << "%), "
              << "3-diodes=" << c3 << " (" << c3 * inv_n << "%), "
              << ">=4-diodes=" << c4 << " (" << c4 * inv_n << "%) -> " << out_dir << "\n";
    return 0;
}
