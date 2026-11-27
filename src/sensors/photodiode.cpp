// =============================================================================
//  ADCS-1 :: photodiode.cpp
// -----------------------------------------------------------------------------
//  Faithful C++17 port of Team Anant's PDR Appendix 8.4 photodiode coverage
//  supporting functions (AEtoXYZ.m, XYZtoAE.m, SS_fov.m) plus the geodesic
//  icosahedron celestial-sphere generator and CSV loader for matrix M.
// =============================================================================
#include "adcs/photodiode.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace adcs {

// -----------------------------------------------------------------------------
// AEtoXYZ
//   Verbatim port of matlab_original/AEtoXYZ.m (lines 7-26):
//     num = size(P) ;
//     num = num(1) ;        % Calculates number of photodiodes
//     Pho = zeros(num,3) ;
//     for i = 1 : 1 : num
//         A = P(i,1) ;      % Azimuth Angle
//         E = P(i,2) ;      % Elevation Angle
//         Pho(i,1) = cosd(E)*cosd(A) ;
//         Pho(i,2) = cosd(E)*sind(A) ;
//         Pho(i,3) = sind(E) ;
//     end
//     Photo = Pho ;
// -----------------------------------------------------------------------------
ml::Mat AEtoXYZ(const ml::Mat& P) {
    // P   - Photodiode directions expressed in azimuth and elevation angles [deg]
    // Pho - Photodiode directions expressed in cartesian coordinates
    const std::size_t num = P.rows();  // Calculates number of photodiodes

    ml::Mat Pho = ml::zeros(num, 3);

    for (std::size_t i = 1; i <= num; ++i) {
        const double A = P(i, 1);  // Azimuth Angle [deg]
        const double E = P(i, 2);  // Elevation Angle [deg]
        Pho(i, 1) = ml::cosd(E) * ml::cosd(A);
        Pho(i, 2) = ml::cosd(E) * ml::sind(A);
        Pho(i, 3) = ml::sind(E);
    }

    ml::Mat Photo = Pho;
    return Photo;
}

// -----------------------------------------------------------------------------
// XYZtoAE
//   Verbatim port of matlab_original/XYZtoAE.m (lines 7-47):
//     function [X2] = XYZtoAE(M,v)
//     x= zeros(v,1); x1= zeros(v,1); y= zeros(v,1);
//     for i= 1:v
//         if M(i,1)== 0
//             if M(i,2) < 0
//                 x(i)= -90;
//             else
//                 x(i)= 90;
//             end
//         else
//             x(i)= atand( M(i,2)/ M(i,1));[1]
//         end
//         x1(i)= x(i);
//         if M(i,1)<0
//             if x1(i)<0
//                 x1(i)= 180 + x1(i);
//             else
//                 x1(i)= -180 + x1(i);
//             end
//         end
//         x1(i)= x1(i) ;
//         y(i)= atand( M(i,3)/ ( M(i,1)^2 + M(i,2)^2)^0.5);
//         if ((M(i,1) == 0) && (M(i,2) == 0) && (M(i,3) == 0))
//             x1(i)= 0;
//             y(i)=0;
//         end
//     end
//     x2 = x1 ; y2 = y ; X2 = [ x2 , y2 ] ;
// -----------------------------------------------------------------------------
ml::Mat XYZtoAE(const ml::Mat& M, std::size_t v) {
    ml::Mat x = ml::zeros(v, 1);
    ml::Mat x1 = ml::zeros(v, 1);
    ml::Mat y = ml::zeros(v, 1);

    for (std::size_t i = 1; i <= v; ++i) {
        if (M(i, 1) == 0.0) {
            if (M(i, 2) < 0.0) {
                x(i) = -90.0;
            } else {
                // ORIGINAL QUIRK: when M(i,1)==0 and M(i,2)==0 (e.g. poles
                // (0,0,+/-1)), this else branch assigns azimuth +90 deg.
                x(i) = 90.0;
            }
        } else {
            // ORIGINAL QUIRK: matlab_original/XYZtoAE.m line 21 has a stray
            // `[1]` token after the semicolon (likely a PDF footnote marker).
            x(i) = ml::atand(M(i, 2) / M(i, 1));
        }
        x1(i) = x(i);

        if (M(i, 1) < 0.0) {
            if (x1(i) < 0.0) {
                x1(i) = 180.0 + x1(i);
            } else {
                // ORIGINAL QUIRK: for M(i,1) < 0 and M(i,2) == 0, x1(i) is
                // +/-0.0 (not < 0), so azimuth becomes -180 deg.
                x1(i) = -180.0 + x1(i);
            }
        }
        x1(i) = x1(i);  // redundant self-assignment preserved from original

        // Note: when M(i,1)==0 && M(i,2)==0 && M(i,3)!=0, IEEE-754 division
        // by 0.0 gives +/-Inf, and atand(+/-Inf) == +/-90 deg, matching MATLAB.
        // When all three are 0, 0.0/0.0 produces NaN which is overwritten below.
        const double r_xy = std::pow(M(i, 1) * M(i, 1) + M(i, 2) * M(i, 2), 0.5);
        y(i) = ml::atand(M(i, 3) / r_xy);

        if ((M(i, 1) == 0.0) && (M(i, 2) == 0.0) && (M(i, 3) == 0.0)) {
            // ORIGINAL QUIRK: maps unused zero rows in T1..T4 to (0, 0) deg.
            x1(i) = 0.0;
            y(i) = 0.0;
        }
    }

    ml::Mat x2 = x1;
    ml::Mat y2 = y;

    // ORIGINAL QUIRK: returns a single v x 2 matrix X2 = [x2, y2], even though
    // photodiode_coverage_main.m invokes `[To1x, To1y] = XYZtoAE(T1, iter)`.
    ml::Mat X2 = ml::hcat(x2, y2);
    return X2;
}

// -----------------------------------------------------------------------------
// SS_fov
//   Verbatim port of matlab_original/SS_fov.m (lines 7-38):
//     bound = cosd(h/2) ;
//     dim = size(A) ; dim = dim(1) ;
//     num = size(B) ; num = num(1) ;
//     Tly = zeros(dim,4) ;
//     for i = 1 : 1 : dim
//         count = 0 ;
//         for j = 1 : 1 : num
//             val = dot(A(i,:),B(j,:)) ;
//             mag = norm(A(i,:))*norm(B(j,:)) ;
//             cos = val/mag ;
//             if (cos >= bound) && (cos <= 1)
//                 count = count + 1 ;
//                 Tly(i,4) = count ;
//             end
//         end
//         Tly(i,1:3) = A(i,:) ;
//     end
//     Tally = Tly ;
// -----------------------------------------------------------------------------
ml::Mat SS_fov(const ml::Mat& A, const ml::Mat& B, double h) {
    // Tally - Tallies the number of photodiodes looking at each direction
    // A     - Matrix containing all the directions of the celestial sphere
    // B     - Matrix containing the directions of each photodiode
    // h     - Field of View of Photodiode [deg]

    const double bound = ml::cosd(h / 2.0);  // Puts a constraint on photodiode FOV

    const std::size_t dim = A.rows();  // Calculates number of directions
    const std::size_t num = B.rows();  // Calculates number of photodiodes

    ml::Mat Tly = ml::zeros(dim, 4);

    for (std::size_t i = 1; i <= dim; ++i) {
        double count = 0.0;
        const ml::Mat Ai = A.rowv(i);
        const double norm_Ai = ml::norm(Ai);
        for (std::size_t j = 1; j <= num; ++j) {
            const ml::Mat Bj = B.rowv(j);
            const double val = ml::dot(Ai, Bj);
            const double mag = norm_Ai * ml::norm(Bj);
            // Renamed from MATLAB's local variable `cos` to `cos_` to avoid
            // shadowing C/C++ math library `cos`.
            const double cos_ = val / mag;
            // ORIGINAL QUIRK: strict upper bound `cos_ <= 1.0` matches MATLAB
            // `(cos >= bound) && (cos <= 1)`.  If floating-point rounding makes
            // `val / mag == 1.0 + eps` for collinear vectors, that diode would
            // not be counted.
            if ((cos_ >= bound) && (cos_ <= 1.0)) {
                count = count + 1.0;
                Tly(i, 4) = count;
            }
        }
        Tly(i, 1) = A(i, 1);
        Tly(i, 2) = A(i, 2);
        Tly(i, 3) = A(i, 3);
    }

    ml::Mat Tally = Tly;
    return Tally;
}

// -----------------------------------------------------------------------------
// default_photodiode_angles_Po
//   Verbatim Po matrix from matlab_original/photodiode_coverage_main.m
//   (lines 10-25).
// -----------------------------------------------------------------------------
ml::Mat default_photodiode_angles_Po() {
    // ORIGINAL QUIRK: Compare with PDR Section 3.1.1 table (p. 7):
    //   - All non-polar elevations have inverted sign (-15/+30 here vs +15/-30
    //     in the PDR text table).
    //   - Rows 8 and 10 have azimuth 126 and -126 deg here vs 116 and -116 deg
    //     (90+26, -(90+26)) in the PDR text table.
    // Preserved verbatim per Ground Rule 1.
    return ml::Mat(14, 2, {
          26.0, -15.0,
           0.0,  30.0,
         -26.0, -15.0,
        -154.0, -15.0,
         180.0,  30.0,
         154.0, -15.0,
          64.0, -15.0,
         126.0, -15.0,
          90.0,  30.0,
        -126.0, -15.0,
         -64.0, -15.0,
         -90.0,  30.0,
           0.0,  90.0,
           0.0, -90.0
    });
}

// -----------------------------------------------------------------------------
// celestial_sphere_directions
//   Geodesic icosahedron subdivision (substitute for Tegmark 1996 equal-area
//   icosahedron pixelisation, PDR Reference [2], since matrix M is absent from
//   the library).
//
//   Subdividing each edge of a regular icosahedron into `resolution` segments
//   (n >= 1) and normalizing all grid points onto the unit sphere produces:
//     - 12 original icosahedron vertices
//     - 30 * (n - 1) interior edge points
//     - 20 * (n - 1) * (n - 2) / 2 interior face points
//   Total = 10 * n^2 + 2 unique unit vectors.
// -----------------------------------------------------------------------------
ml::Mat celestial_sphere_directions(int resolution) {
    if (resolution < 1) {
        throw std::invalid_argument("celestial_sphere_directions: resolution must be >= 1");
    }

    const double phi = (1.0 + std::sqrt(5.0)) * 0.5;
    auto normalize3 = [](std::array<double, 3> v) -> std::array<double, 3> {
        const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        return {v[0] / n, v[1] / n, v[2] / n};
    };

    const std::array<std::array<double, 3>, 12> verts = {{
        normalize3({-1.0,  phi,  0.0}),
        normalize3({ 1.0,  phi,  0.0}),
        normalize3({-1.0, -phi,  0.0}),
        normalize3({ 1.0, -phi,  0.0}),
        normalize3({ 0.0, -1.0,  phi}),
        normalize3({ 0.0,  1.0,  phi}),
        normalize3({ 0.0, -1.0, -phi}),
        normalize3({ 0.0,  1.0, -phi}),
        normalize3({ phi,  0.0, -1.0}),
        normalize3({ phi,  0.0,  1.0}),
        normalize3({-phi,  0.0, -1.0}),
        normalize3({-phi,  0.0,  1.0})
    }};

    const std::array<std::array<int, 3>, 20> faces = {{
        {0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11},
        {1, 5, 9}, {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
        {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9},
        {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}
    }};

    const int n = resolution;
    const std::size_t total = static_cast<std::size_t>(10 * n * n + 2);
    std::vector<std::array<double, 3>> pts;
    pts.reserve(total);

    // 1. 12 original vertices
    for (const auto& v : verts) {
        pts.push_back(v);
    }

    // 2. 30 unique edges, each with (n - 1) interior points
    std::set<std::pair<int, int>> edges;
    for (const auto& f : faces) {
        const int idx[3] = {f[0], f[1], f[2]};
        for (int e = 0; e < 3; ++e) {
            int a = idx[e];
            int b = idx[(e + 1) % 3];
            if (a > b) std::swap(a, b);
            edges.insert({a, b});
        }
    }
    for (const auto& edge : edges) {
        const auto& va = verts[static_cast<std::size_t>(edge.first)];
        const auto& vb = verts[static_cast<std::size_t>(edge.second)];
        for (int s = 1; s < n; ++s) {
            const double wa = static_cast<double>(n - s) / static_cast<double>(n);
            const double wb = static_cast<double>(s) / static_cast<double>(n);
            pts.push_back(normalize3({
                wa * va[0] + wb * vb[0],
                wa * va[1] + wb * vb[1],
                wa * va[2] + wb * vb[2]
            }));
        }
    }

    // 3. 20 faces, each with (n - 1)*(n - 2)/2 interior points
    for (const auto& f : faces) {
        const auto& v0 = verts[static_cast<std::size_t>(f[0])];
        const auto& v1 = verts[static_cast<std::size_t>(f[1])];
        const auto& v2 = verts[static_cast<std::size_t>(f[2])];
        for (int i = 1; i <= n - 2; ++i) {
            for (int j = 1; j <= n - 1 - i; ++j) {
                const int k = n - i - j;
                const double wi = static_cast<double>(i) / static_cast<double>(n);
                const double wj = static_cast<double>(j) / static_cast<double>(n);
                const double wk = static_cast<double>(k) / static_cast<double>(n);
                pts.push_back(normalize3({
                    wi * v0[0] + wj * v1[0] + wk * v2[0],
                    wi * v0[1] + wj * v1[1] + wk * v2[1],
                    wi * v0[2] + wj * v1[2] + wk * v2[2]
                }));
            }
        }
    }

    ml::Mat M(pts.size(), 3);
    for (std::size_t r = 0; r < pts.size(); ++r) {
        M(r + 1, 1) = pts[r][0];
        M(r + 1, 2) = pts[r][1];
        M(r + 1, 3) = pts[r][2];
    }
    return M;
}

// -----------------------------------------------------------------------------
// load_directions_csv
//   Loads an N x 3 Cartesian direction matrix M from CSV (skips an optional
//   non-numeric header row and blank lines).
// -----------------------------------------------------------------------------
ml::Mat load_directions_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("load_directions_csv: cannot open " + path);
    }

    std::vector<std::array<double, 3>> rows;
    std::string line;
    bool first_nonempty = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::size_t first = line.find_first_not_of(" \t");
        if (first == std::string::npos) continue;

        std::stringstream ss(line);
        std::string tok;
        std::array<double, 3> vals{};
        int col = 0;
        bool parse_ok = true;
        while (col < 3 && std::getline(ss, tok, ',')) {
            char* endp = nullptr;
            const double v = std::strtod(tok.c_str(), &endp);
            if (endp == tok.c_str()) {
                parse_ok = false;
                break;
            }
            vals[static_cast<std::size_t>(col)] = v;
            ++col;
        }
        if (!parse_ok || col < 3) {
            if (first_nonempty) {
                // Skip header row
                first_nonempty = false;
                continue;
            }
            throw std::runtime_error("load_directions_csv: malformed row in " + path);
        }
        first_nonempty = false;
        rows.push_back(vals);
    }

    ml::Mat M(rows.size(), 3);
    for (std::size_t r = 0; r < rows.size(); ++r) {
        M(r + 1, 1) = rows[r][0];
        M(r + 1, 2) = rows[r][1];
        M(r + 1, 3) = rows[r][2];
    }
    return M;
}

}  // namespace adcs
