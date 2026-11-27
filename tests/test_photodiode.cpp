// =============================================================================
//  ADCS-1 :: tests/test_photodiode.cpp
// -----------------------------------------------------------------------------
//  Unit tests for photodiode coverage functions (AEtoXYZ, XYZtoAE, SS_fov,
//  celestial_sphere_directions).
//  Returns 0 on pass, nonzero on failure.
// =============================================================================
#include <cmath>
#include <iostream>
#include <string>

#include "adcs/matlab_shim.hpp"
#include "adcs/photodiode.hpp"

namespace {

bool approx(double a, double b, double tol = 1e-12) {
    return std::fabs(a - b) <= tol;
}

int fail(const std::string& msg) {
    std::cerr << "FAIL: " << msg << "\n";
    return 1;
}

}  // namespace

int main() {
    using namespace adcs;

    // 1. AEtoXYZ produces unit-length vectors for all 14 photodiodes in Po
    {
        const ml::Mat Po = default_photodiode_angles_Po();
        const ml::Mat P = AEtoXYZ(Po);
        if (P.rows() != 14 || P.cols() != 3) {
            return fail("AEtoXYZ output shape mismatch");
        }
        for (std::size_t i = 1; i <= P.rows(); ++i) {
            const double n = ml::norm(P.rowv(i));
            if (!approx(n, 1.0, 1e-12)) {
                return fail("AEtoXYZ row " + std::to_string(i) + " not unit length: " + std::to_string(n));
            }
        }
    }

    // 2. AEtoXYZ maps (0, 90) -> (0, 0, 1) and (0, -90) -> (0, 0, -1)
    {
        const ml::Mat poles(2, 2, {
            0.0,  90.0,
            0.0, -90.0
        });
        const ml::Mat xyz = AEtoXYZ(poles);
        if (!approx(xyz(1, 1), 0.0) || !approx(xyz(1, 2), 0.0) || !approx(xyz(1, 3), 1.0)) {
            return fail("AEtoXYZ(0, 90) != (0, 0, 1)");
        }
        if (!approx(xyz(2, 1), 0.0) || !approx(xyz(2, 2), 0.0) || !approx(xyz(2, 3), -1.0)) {
            return fail("AEtoXYZ(0, -90) != (0, 0, -1)");
        }
    }

    // 3. XYZtoAE round-trip on directions across all 4 azimuth quadrants
    //    (plus zero vector quirk)
    {
        const ml::Mat ae_in(6, 2, {
              26.0, -15.0,   // Q1
             -26.0,  30.0,   // Q4
             154.0, -15.0,   // Q2
            -154.0,  20.0,   // Q3
              90.0,  45.0,   // M(i,1)==0, M(i,2)>0
             -90.0, -45.0    // M(i,1)==0, M(i,2)<0
        });
        const ml::Mat xyz = AEtoXYZ(ae_in);
        const ml::Mat ae_out = XYZtoAE(xyz, ae_in.rows());
        if (ae_out.rows() != ae_in.rows() || ae_out.cols() != 2) {
            return fail("XYZtoAE output shape mismatch");
        }
        for (std::size_t i = 1; i <= ae_in.rows(); ++i) {
            if (!approx(ae_out(i, 1), ae_in(i, 1), 1e-10) ||
                !approx(ae_out(i, 2), ae_in(i, 2), 1e-10)) {
                return fail("XYZtoAE round-trip mismatch at row " + std::to_string(i));
            }
        }

        // Zero vector quirk: [0,0,0] -> (0,0)
        const ml::Mat z = ml::zeros(1, 3);
        const ml::Mat z_ae = XYZtoAE(z, 1);
        if (!approx(z_ae(1, 1), 0.0) || !approx(z_ae(1, 2), 0.0)) {
            return fail("XYZtoAE([0,0,0]) != (0,0)");
        }
    }

    // 4. SS_fov count on a direction pointing exactly at one diode
    //    Test with a single diode at (0, 90) -> (0, 0, 1) and FOV h = 140 deg,
    //    and also with the full 14-diode array Po pointing at (0, 0, 1):
    //    For (0, 0, 1), dot with diode at elevation E is sind(E).
    //    bound = cosd(70) = sind(20) ~= 0.34202.
    //    In Po: four diodes have E = 30 deg (sind(30)=0.5 >= 0.34202) plus the
    //    +Z diode at E = 90 deg (sind(90)=1.0) => exactly 5 diodes see (0, 0, 1).
    {
        const ml::Mat dir_z(1, 3, {0.0, 0.0, 1.0});
        const ml::Mat single_diode(1, 3, {0.0, 0.0, 1.0});
        const ml::Mat T_single = SS_fov(dir_z, single_diode, 140.0);
        if (!approx(T_single(1, 4), 1.0)) {
            return fail("SS_fov single exact-match diode count != 1: got " + std::to_string(T_single(1, 4)));
        }

        const ml::Mat P = AEtoXYZ(default_photodiode_angles_Po());
        const ml::Mat T_all = SS_fov(dir_z, P, 140.0);
        if (!approx(T_all(1, 4), 5.0)) {
            return fail("SS_fov +Z direction count != 5: got " + std::to_string(T_all(1, 4)));
        }
    }

    // 5. Geodesic icosahedron generator count & unit norm check
    {
        const ml::Mat M = celestial_sphere_directions(4);
        if (M.rows() != 10 * 4 * 4 + 2 || M.cols() != 3) {
            return fail("celestial_sphere_directions(4) wrong dimensions");
        }
        for (std::size_t i = 1; i <= M.rows(); ++i) {
            if (!approx(ml::norm(M.rowv(i)), 1.0, 1e-12)) {
                return fail("celestial_sphere_directions vector not unit length");
            }
        }
    }

    std::cout << "test_photodiode: ALL PASSED\n";
    return 0;
}
