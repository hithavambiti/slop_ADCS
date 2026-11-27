// =============================================================================
//  ADCS-1 :: workspace.hpp
// -----------------------------------------------------------------------------
//  The MATLAB WORKSPACE that quest_main.m and murrell_mekf.m read from.
//
//  Both PDR scripts (Appendix 8.1 / 8.2) are not self-contained: they start
//  reading variables that were left in the MATLAB workspace by the team's
//  orbit/attitude simulator ("The reference and inertial vectors were
//  obtained from the orbit propagator", PDR section 4.1).  That simulator is
//  NOT in the library.  This header provides
//
//    1. `Workspace`           -- a struct holding exactly those variables,
//                                with the MATLAB names and shapes;
//    2. `generate_workspace`  -- a SUBSTITUTE generator (new code, not a port)
//                                that produces physically sensible data;
//    3. `load_workspace_csv` / `save_workspace_csv` -- so the team's REAL
//                                workspace can be exported from MATLAB and
//                                dropped in (one CSV per variable).
//
//  Variables (MATLAB name : shape : meaning), column k <-> time t = (k-1)*dt:
//    Magnetic_Field_ECI      : 3xN   : geomagnetic field at the satellite, ECI [nT]
//    Sun_Intensity_Satellite : 3xN   : satellite->Sun unit vector, ECI   [-]
//    Magnetic_Field_Body     : 3xN   : same field, body frame             [nT]
//    Sun_Intensity_Body      : 3xN   : same Sun vector, body frame        [-]
//    Area                    : 3x6xN : face area vectors (normal*area), ECI [m^2]
//    Area_Body               : 3x6   : face area vectors, body frame      [m^2]
//    Ang_Vel_Satellite       : 3xN   : TRUE body angular rate (body axes) [rad/s]
//  Extras (not used by the scripts, written/read if present):
//    Quaternion_True         : 4xN   : true attitude, scalar-last, ECI->body
//    Position_ECI            : 3xN   : satellite position, ECI            [m]
//
//  Frame relations that the scripts rely on (and that the generator obeys):
//    X_Body(:,k)   = attitude_matrix(Quaternion_True(:,k)) * X_ECI(:,k)
//    Area(:,f,k)   = attitude_matrix(Quaternion_True(:,k))' * Area_Body(:,f)
//  so  acosd(dot(A_est*Area(:,1,T),Area_Body(:,1))/...)  is 0 for a perfect
//  estimate A_est -- which is how both scripts measure the pointing error.
//
//  Everything about the substitute data (orbit, epoch, models, attitude, face
//  order, CSV format) is documented in docs/workspace.md.
// =============================================================================
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "adcs/matlab_shim.hpp"

namespace adcs {

// -----------------------------------------------------------------------------
//  Array3 : the one 3-D MATLAB array in the workspace (Area, 3 x 6 x N).
//  1-based, column-major like MATLAB, so element (i,f,k) sits at linear index
//  i + 3*(f-1) + 18*(k-1) -- which is also exactly the row order of
//  reshape(Area,18,[]) used by the CSV format.
// -----------------------------------------------------------------------------
class Array3 {
public:
    Array3() = default;
    Array3(std::size_t d1, std::size_t d2, std::size_t d3) : d1_(d1), d2_(d2), d3_(d3), v_(d1 * d2 * d3, 0.0) {}
    double& operator()(std::size_t i, std::size_t j, std::size_t k) { return v_[idx(i, j, k)]; }
    double operator()(std::size_t i, std::size_t j, std::size_t k) const { return v_[idx(i, j, k)]; }
    // MATLAB  X(:,j,k)  -> d1 x 1 column (bounds-checked: MATLAB would error).
    ml::Mat col(std::size_t j, std::size_t k) const;
    void setCol(std::size_t j, std::size_t k, const ml::Mat& v);
    std::size_t dim1() const { return d1_; }
    std::size_t dim2() const { return d2_; }
    std::size_t dim3() const { return d3_; }

private:
    std::size_t idx(std::size_t i, std::size_t j, std::size_t k) const {
        return (i - 1) + d1_ * ((j - 1) + d2_ * (k - 1));
    }
    std::size_t d1_ = 0, d2_ = 0, d3_ = 0;
    std::vector<double> v_;
};

// -----------------------------------------------------------------------------
//  Workspace : the variables the two PDR scripts read, MATLAB names kept.
// -----------------------------------------------------------------------------
struct Workspace {
    std::size_t N = 0;   // number of time samples (columns)
    double dt = 1.0;     // sample spacing [s] (informational; scripts assume 1 s)

    ml::Mat Magnetic_Field_ECI;       // 3xN  [nT]
    ml::Mat Sun_Intensity_Satellite;  // 3xN  unit
    ml::Mat Magnetic_Field_Body;      // 3xN  [nT]
    ml::Mat Sun_Intensity_Body;       // 3xN  unit
    Array3 Area;                      // 3x6xN [m^2]
    ml::Mat Area_Body;                // 3x6  [m^2]
    ml::Mat Ang_Vel_Satellite;        // 3xN  [rad/s]

    // extras (empty if not available, e.g. a team CSV set without them)
    ml::Mat Quaternion_True;  // 4xN
    ml::Mat Position_ECI;     // 3xN  [m]

    std::string source;  // human-readable provenance ("generated ..." / "csv:<dir>")

    // Throws std::runtime_error unless every per-sample variable has at least
    // `columns_needed` columns.  MATLAB would stop with "Index exceeds matrix
    // dimensions"; the C++ Mat accessors are unchecked, so the apps call this
    // once up front instead.
    void require(std::size_t columns_needed, const std::string& who) const;
};

// -----------------------------------------------------------------------------
//  WorkspaceConfig : every knob of the substitute generator.  Defaults are the
//  documented choices (docs/workspace.md); change them only deliberately.
// -----------------------------------------------------------------------------
struct WorkspaceConfig {
    std::size_t N = 5600;  // samples; MEKF reads t = 1..5400 -> 200 s margin
    double dt = 1.0;       // [s]  both scripts use del_t = 1 and index by t

    // Orbit: PDR / detumbling_wxB.m lines 37-46
    double a = 6978000;             // semi-major axis [m]
    double e = 0.0000715;           // eccentricity
    double i_deg = 97.8;            // inclination [deg]
    double w = ml::pi;              // argument of perigee [rad]  (w=pi)
    double o_deg = 337.5;           // RAAN [deg]
    double G = 6.67428e-11;         // detumbling_wxB.m line 33
    double Mass_Earth = 5.972e24;   // detumbling_wxB.m line 35

    // Epoch (UTC): 21 March 2019 03:28:00 -- the decyear() epoch of the
    // detumbling listing (vernal-equinox launch assumed in the PDR).
    int year = 2019, month = 3, day = 21, hour = 3, minute = 28;
    double second = 0;

    // Rigid body: J from detumbling_wxB.m line 7 [kg m^2]
    ml::Mat J = ml::Mat(3, 3, {2190, -4.324, -1.884,
                               -4.324, 647, 3.476,
                               -1.884, 3.476, 2227}) * 1e-5;
    // Initial true body rate [rad/s]: small, fine-pointing-like
    ml::Mat w0 = ml::Mat::col({0.001, -0.0005, 0.0008});
    // Initial true attitude: detumbling q_init = [1/2 1/2 0 1/sqrt(2)]', normalised
    ml::Mat q0 = ml::Mat::col({0.5, 0.5, 0.0, 0.70710678118654752440});

    // 3U CubeSat face geometry [m]: long axis along body +y (J_yy is the
    // smallest inertia in J, so +y is the 30 cm axis).
    double side = 0.1, length = 0.3;
};

// Generate the substitute workspace (see docs/workspace.md for every choice).
Workspace generate_workspace(const WorkspaceConfig& cfg = WorkspaceConfig());

// Area_Body for a 3U CubeSat: outward unit normal * face area, columns
//   1:+x  2:+y  3:+z  4:-x  5:-y  6:-z     (y = long axis)
// -> faces used by the scripts: 1 = +x (long face), 6 = -z (long face),
//    2 = +y (end face): three mutually orthogonal normals.
ml::Mat cubesat_area_body(double side, double length);

// --- CSV drop-in -------------------------------------------------------------
// Directory with one file per variable, named <MATLAB name>.csv, plain
// comma-separated numbers, no header, rows/cols EXACTLY as in MATLAB
// (writematrix(X,'X.csv')).  Area is stored as reshape(Area,18,[]) (18 x N).
// Required: Magnetic_Field_ECI, Sun_Intensity_Satellite, Magnetic_Field_Body,
//           Sun_Intensity_Body, Area, Area_Body, Ang_Vel_Satellite.
// Optional: Quaternion_True (4xN), Position_ECI (3xN).
Workspace load_workspace_csv(const std::string& dir);
void save_workspace_csv(const Workspace& ws, const std::string& dir);

// Apps: if `csv_dir` is non-empty load from it, otherwise generate the
// substitute with default config.
Workspace load_or_generate_workspace(const std::string& csv_dir);

// Plain matrix CSV helpers (MATLAB writematrix/readmatrix layout).
void write_matrix_csv(const std::string& path, const ml::Mat& M);
ml::Mat read_matrix_csv(const std::string& path);

// --- small astro helpers used by the generator (exposed for tests/docs) -----
// Julian date (UTC treated as UT1/TT, < 70 s error -- irrelevant here).
double julian_date(int year, int month, int day, int hour, int minute, double second);
// Greenwich mean sidereal angle [rad] (Meeus eq. 12.4, IAU 1982).
double gmst_rad(double jd);
// Sun position, geocentric ECI (mean equator/equinox of date) [m]:
// Astronomical Almanac low-precision formulae (~0.01 deg, 1950-2050).
ml::Mat sun_position_eci(double jd);
// WGS-84 ECEF [m] -> geodetic {lat [deg], lon [deg], height [m]}.
void ecef_to_geodetic(const ml::Mat& r_ecef, double& lat_deg, double& lon_deg, double& h_m);
// Rotation whose columns are the local North, East, Down unit vectors in ECEF
// (x_ecef = R * x_ned) at geodetic lat/lon.
ml::Mat ned_to_ecef(double lat_deg, double lon_deg);
// ECEF -> ECI rotation for Greenwich angle theta [rad]: [c -s 0; s c 0; 0 0 1].
ml::Mat ecef_to_eci_gmst(double theta);

}  // namespace adcs
