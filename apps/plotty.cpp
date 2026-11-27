// =============================================================================
//  ADCS-1 :: apps/plotty.cpp
// -----------------------------------------------------------------------------
//  Faithful C++17 port of matlab_original/plotty.m
//  ("Just some plotting to show the apparently poopy doo-doo quality of orbit
//   propagator")
//
//  ROLE IN THE ADCS
//  ----------------
//  Compares two reference orbit-propagation reports for the "Orbit 2- 2bd"
//  two-body verification case (GMAT RK4 with dt = 1 s vs. STK, over 86400 s =
//  1 day) by computing axis-wise position differences `err_x/y/z = p3 - p2`
//  in kilometres after converting STK millimetres to kilometres (`p3 / 1e6`).
//  The team wrote this script during Orbit Propagator (OP) verification so
//  they could inspect baseline discrepancies between reference propagators
//  (and, in the commented-out blocks, compare against their own RK4 propagator
//  `p1` and an analytic circular orbit).
//
//  USAGE
//  -----
//    plotty [out_dir] [data_dir]
//      out_dir  : directory for output CSV (default: ./out_plotty)
//      data_dir : directory containing report_OP_RK4.csv,
//                 report_GMAT_RK4_dt1e0.csv, report_STK.csv
//                 (default: <ADCS1_LIBRARY_ROOT>/Orbit Propagator/Orbit Propagation Verification/Orbit 2- 2bd/)
//
//  ORIGINAL QUIRKS PRESERVED
//  -------------------------
//  1. `clear clc` in plotty.m line 3 clears a variable named `clc` in MATLAB
//     rather than clearing workspace and command window (no-op in C++).
//  2. `p1 = csvread('report_OP_RK4.csv',1,0)` is loaded and never used in any
//     active statement; the active plot compares STK (`p3`) minus GMAT (`p2`),
//     NOT the team's own OP (`p1`).
//  3. The CSV files contain 86,401 data rows (t = 0..86400 s), but the loop
//     runs `for i = 1 : 86400`, omitting the final row (t = 86400 s).
//  4. `w_rad = 0.001078007612467` and `phi = 0` are defined after the plot
//     and never referenced because lines 50-82 are commented out.
// =============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "adcs/matlab_shim.hpp"

#ifndef ADCS1_LIBRARY_ROOT
#define ADCS1_LIBRARY_ROOT ".."
#endif

namespace {

// -----------------------------------------------------------------------------
// csvread
//   Implements MATLAB's `csvread(filename, R, C)` semantics:
//     - R : 0-based row offset (skips the first R lines of the file)
//     - C : 0-based column offset (skips the first C comma-separated fields
//           on each subsequent row, e.g. a timestamp string column)
//     - Parses all remaining fields on each non-empty row as doubles and
//       returns them in an nrows x ncols adcs::ml::Mat (1-based indexing).
//
//   ADCS role: reads the GMAT, STK, and custom Orbit Propagator verification
//   CSV tables identically to MATLAB's csvread calls on plotty.m lines 5-7.
// -----------------------------------------------------------------------------
adcs::ml::Mat csvread(const std::string& path, std::size_t R, std::size_t C) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("csvread: cannot open " + path);
    }

    std::string line;
    // Skip R header/leading rows (0-based offset)
    for (std::size_t r = 0; r < R; ++r) {
        if (!std::getline(in, line)) {
            return adcs::ml::Mat();
        }
    }

    std::vector<std::vector<double>> rows;
    rows.reserve(86405);
    std::size_t ncols = 0;

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        // Ignore empty / whitespace-only lines (e.g., trailing newline in report_STK.csv)
        if (line.find_first_not_of(" \t") == std::string::npos) {
            continue;
        }

        const char* p = line.c_str();
        // Skip first C comma-separated columns (0-based offset)
        std::size_t skipped = 0;
        while (skipped < C && *p != '\0') {
            if (*p == ',') {
                ++skipped;
            }
            ++p;
        }
        if (skipped < C) {
            continue;
        }

        std::vector<double> row;
        if (ncols > 0) row.reserve(ncols);
        while (*p != '\0') {
            char* endp = nullptr;
            const double val = std::strtod(p, &endp);
            if (endp == p) {
                throw std::runtime_error("csvread: non-numeric field in " + path + " at row " +
                                         std::to_string(rows.size() + R + 1));
            }
            row.push_back(val);
            p = endp;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p == ',') {
                ++p;
            } else if (*p != '\0') {
                throw std::runtime_error("csvread: unexpected character in " + path + " at row " +
                                         std::to_string(rows.size() + R + 1));
            }
        }
        if (row.size() > ncols) ncols = row.size();
        rows.push_back(std::move(row));
    }

    adcs::ml::Mat out(rows.size(), ncols, 0.0);
    for (std::size_t r = 0; r < rows.size(); ++r) {
        for (std::size_t c = 0; c < rows[r].size(); ++c) {
            out.at0(r, c) = rows[r][c];
        }
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    using namespace adcs;
    namespace fs = std::filesystem;

    const std::string out_dir = (argc >= 2) ? argv[1] : "./out_plotty";
    std::string data_dir =
        (argc >= 3)
            ? std::string(argv[2])
            : (std::string(ADCS1_LIBRARY_ROOT) +
               "/Orbit Propagator/Orbit Propagation Verification/Orbit 2- 2bd/");
    if (!data_dir.empty() && data_dir.back() != '/') {
        data_dir.push_back('/');
    }

    fs::create_directories(out_dir);

    // --- Verbatim port of matlab_original/plotty.m ---------------------------
    // Line 1: % Just some plotting to show the apparently poopy doo-doo quality of orbit propagator
    // Line 3: clear clc  (ORIGINAL QUIRK: clears variable `clc` in MATLAB; no-op here)

    // Lines 5-8:
    //   p1 = csvread('report_OP_RK4.csv',1,0);
    //   p2 = csvread('report_GMAT_RK4_dt1e0.csv',1,1);
    //   p3 = csvread('report_STK.csv',1,1);
    //   p3 = p3/1e6;
    // ORIGINAL QUIRK: p1 is read from disk but never used anywhere in the
    // active script (the active loop compares p3 - p2, i.e. STK minus GMAT).
    const ml::Mat p1 = csvread(data_dir + "report_OP_RK4.csv", 1, 0);
    const ml::Mat p2 = csvread(data_dir + "report_GMAT_RK4_dt1e0.csv", 1, 1);
    ml::Mat p3 = csvread(data_dir + "report_STK.csv", 1, 1);
    p3 = p3 / 1e6;  // STK reports mm (and mm/s); convert to km (and km/s) to match GMAT

    // Lines 10-24 (commented out in original):
    //   % for i = 100:86400
    //   %     mag1(i) = norm(p3(i,1:3));
    //   %     mag2(i) = 7000;
    //   % %
    //   % %     mag11(i) = norm(p3(i,1:3));
    //   % %     mag23(i) = norm(p2(i,1:3));
    //   % %     w_gmat(i,:) = p3(i,4:6)./norm(p3(i,1:3));
    //   % %     w_norm(i) = norm(w_gmat(i,:));
    //   % end
    //   % plot(w_norm)
    //   % plot(mag1 - mag2)
    //   % figure
    //   % plot(mag11 - mag23)

    // Lines 26-30:
    //   for i = 1 : 86400
    //       err_x(i) = p3(i,1) - p2(i,1);
    //       err_y(i) = p3(i,2) - p2(i,2);
    //       err_z(i) = p3(i,3) - p2(i,3);
    //   end
    // ORIGINAL QUIRK: loop ends at 86400 even though p2 and p3 contain 86401
    // rows (t = 0..86400 s inclusive).  Preserved verbatim.
    constexpr std::size_t N_LOOP = 86400;
    if (p2.rows() < N_LOOP || p3.rows() < N_LOOP) {
        throw std::runtime_error("plotty: CSV files have fewer than 86400 data rows");
    }

    ml::Grow err_x;
    ml::Grow err_y;
    ml::Grow err_z;
    std::vector<double> idx(N_LOOP);

    double max_abs_x = 0.0;
    double max_abs_y = 0.0;
    double max_abs_z = 0.0;

    for (std::size_t i = 1; i <= N_LOOP; ++i) {
        err_x(i) = p3(i, 1) - p2(i, 1);
        err_y(i) = p3(i, 2) - p2(i, 2);
        err_z(i) = p3(i, 3) - p2(i, 3);
        idx[i - 1] = static_cast<double>(i);

        max_abs_x = std::max(max_abs_x, std::fabs(err_x(i)));
        max_abs_y = std::max(max_abs_y, std::fabs(err_y(i)));
        max_abs_z = std::max(max_abs_z, std::fabs(err_z(i)));
    }

    // Lines 32-37 (MATLAB plot(err_x), plot(err_y), plot(err_z)) -> CSV output
    ml::write_csv(out_dir + "/plotty_errors.csv",
                  {"index", "err_x_km", "err_y_km", "err_z_km"},
                  {&idx, &err_x.vec(), &err_y.vec(), &err_z.vec()});

    // Lines 39-46 (commented out in original):
    //   % count = 0;
    //   % sum = 0;
    //   % for i = 10:200
    //   %     count = count + 1;
    //   %     sum = sum + p4(i,6) - p4(i+1,6);
    //   % end
    //   % sum/count

    // Lines 48, 52 (dead variables in original; kept verbatim):
    // ORIGINAL QUIRK: w_rad and phi are assigned but never used because the
    // circular-orbit comparison loop below them is commented out.
    const double w_rad = 0.001078007612467;  // [rad/s] mean motion for r = 7000 km circular orbit
    const double phi = 0.0;                  // [rad] phase offset
    (void)p1;
    (void)w_rad;
    (void)phi;

    // Lines 50-82 (commented out in original):
    //   % for j = 1:100
    //   % phi = 0.02*j*pi;
    //   % for i = 0:86400
    //   %     pos(i + 1,1:3) = [cos((w_rad*i) + phi),  sin((w_rad*i) + phi), 0];
    //   % end
    //   % pos = 7000*pos;
    //   % for i = 100 : 86400
    //   %     err_x(i) = p6(i,1) - pos(i,1);
    //   %     err_y(i) = p6(i,2) - pos(i,2);
    //   %     err_z(i) = p6(i,3) - pos(i,3);
    //   % end
    //   % plot(err_x(:)); hold on; plot(err_y(:)); hold on; plot(err_z(:))
    //   % plot(pos(:,1),pos(:,2)); hold on; plot(p6(:,1),p6(:,2)); hold on; plot(p5(:,1),p5(:,2))
    //   % maxerr_x(j) = max(err_x);
    //   % end
    //   % plot(maxerr_x)
    //   % % plot(pos(:,1),pos(:,2))
    //   % hold off

    std::cout << std::scientific << std::setprecision(6)
              << "plotty (STK - GMAT, N=" << N_LOOP << ", p1 rows=" << p1.rows() << "): "
              << "max|err_x|=" << max_abs_x << " km, "
              << "max|err_y|=" << max_abs_y << " km, "
              << "max|err_z|=" << max_abs_z << " km -> "
              << out_dir << "/plotty_errors.csv\n";
    return 0;
}
