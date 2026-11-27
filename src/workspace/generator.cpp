// =============================================================================
//  ADCS-1 :: src/workspace/generator.cpp
// -----------------------------------------------------------------------------
//  SUBSTITUTE for the team's orbit/attitude simulator (not in the library).
//  This is NEW code, not a port: where the ported detumbling script keeps its
//  quirks (e.g. using the NED field from wrldmagm as if it were ECEF, and
//  geocentric latitude fed to a geodetic model), this generator does the
//  physically correct thing.  Every modelling choice: docs/workspace.md.
// =============================================================================
#include <cmath>
#include <stdexcept>

#include "adcs/env_dynamics.hpp"
#include "adcs/workspace.hpp"

namespace adcs {

using ml::Mat;

namespace {
constexpr double DEG = ml::pi / 180.0;
constexpr double AU_M = 149597870700.0;  // IAU 2012 astronomical unit [m]
}  // namespace

// -----------------------------------------------------------------------------
// Array3 helpers
// -----------------------------------------------------------------------------
Mat Array3::col(std::size_t j, std::size_t k) const {
    if (j == 0 || j > d2_ || k == 0 || k > d3_) throw std::out_of_range("Array3: index exceeds array dimensions");
    Mat c(d1_, 1);
    for (std::size_t i = 1; i <= d1_; ++i) c(i) = (*this)(i, j, k);
    return c;
}
void Array3::setCol(std::size_t j, std::size_t k, const Mat& v) {
    if (j == 0 || j > d2_ || k == 0 || k > d3_ || v.numel() != d1_)
        throw std::out_of_range("Array3::setCol: bad index/size");
    for (std::size_t i = 1; i <= d1_; ++i) (*this)(i, j, k) = v(i);
}

void Workspace::require(std::size_t columns_needed, const std::string& who) const {
    auto chk = [&](const char* name, std::size_t rows, std::size_t cols, std::size_t want_rows) {
        if (rows != want_rows || cols < columns_needed)
            throw std::runtime_error(who + ": workspace variable " + name + " is " + std::to_string(rows) + "x" +
                                     std::to_string(cols) + ", need " + std::to_string(want_rows) + "x>=" +
                                     std::to_string(columns_needed) + " (MATLAB: Index exceeds matrix dimensions)");
    };
    chk("Magnetic_Field_ECI", Magnetic_Field_ECI.rows(), Magnetic_Field_ECI.cols(), 3);
    chk("Sun_Intensity_Satellite", Sun_Intensity_Satellite.rows(), Sun_Intensity_Satellite.cols(), 3);
    chk("Magnetic_Field_Body", Magnetic_Field_Body.rows(), Magnetic_Field_Body.cols(), 3);
    chk("Sun_Intensity_Body", Sun_Intensity_Body.rows(), Sun_Intensity_Body.cols(), 3);
    chk("Ang_Vel_Satellite", Ang_Vel_Satellite.rows(), Ang_Vel_Satellite.cols(), 3);
    if (Area.dim1() != 3 || Area.dim2() != 6 || Area.dim3() < columns_needed)
        throw std::runtime_error(who + ": workspace variable Area must be 3x6xN with N>=" +
                                 std::to_string(columns_needed));
    if (Area_Body.rows() != 3 || Area_Body.cols() != 6)
        throw std::runtime_error(who + ": workspace variable Area_Body must be 3x6");
}

// -----------------------------------------------------------------------------
// Astro helpers
// -----------------------------------------------------------------------------
// Fliegel/Meeus Julian date for a Gregorian calendar date.
double julian_date(int year, int month, int day, int hour, int minute, double second) {
    int Y = year, Mo = month;
    if (Mo <= 2) { Y -= 1; Mo += 12; }
    const int A = Y / 100;
    const int B = 2 - A + A / 4;
    const double dayfrac = (hour + (minute + second / 60.0) / 60.0) / 24.0;
    return std::floor(365.25 * (Y + 4716)) + std::floor(30.6001 * (Mo + 1)) + day + dayfrac + B - 1524.5;
}

// GMST (Meeus, Astronomical Algorithms, eq. 12.4).
double gmst_rad(double jd) {
    const double d = jd - 2451545.0;
    const double Tc = d / 36525.0;
    double deg = 280.46061837 + 360.98564736629 * d + 0.000387933 * Tc * Tc - Tc * Tc * Tc / 38710000.0;
    deg = ml::mod(deg, 360.0);
    return deg * DEG;
}

// Astronomical Almanac (section C, "low precision formulas for the Sun").
Mat sun_position_eci(double jd) {
    const double n = jd - 2451545.0;
    const double L = ml::mod(280.460 + 0.9856474 * n, 360.0);           // mean longitude [deg]
    const double g = ml::mod(357.528 + 0.9856003 * n, 360.0) * DEG;     // mean anomaly [rad]
    const double lam = (L + 1.915 * std::sin(g) + 0.020 * std::sin(2 * g)) * DEG;  // ecliptic longitude
    const double eps = (23.439 - 0.0000004 * n) * DEG;                    // obliquity
    const double R = 1.00014 - 0.01671 * std::cos(g) - 0.00014 * std::cos(2 * g);  // distance [AU]
    return Mat::col({R * AU_M * std::cos(lam), R * AU_M * std::cos(eps) * std::sin(lam),
                     R * AU_M * std::sin(eps) * std::sin(lam)});
}

// WGS-84 ECEF -> geodetic, Bowring-style fixed-point iteration (converges to
// < 1e-12 rad in a handful of iterations at LEO altitudes).
void ecef_to_geodetic(const Mat& r, double& lat_deg, double& lon_deg, double& h_m) {
    const double a = 6378137.0, f = 1.0 / 298.257223563, e2 = f * (2 - f);
    const double x = r(1), y = r(2), z = r(3);
    const double p = std::sqrt(x * x + y * y);
    double lat = std::atan2(z, p * (1 - e2));
    double h = 0;
    for (int it = 0; it < 10; ++it) {
        const double s = std::sin(lat);
        const double Nr = a / std::sqrt(1 - e2 * s * s);
        h = p / std::cos(lat) - Nr;
        lat = std::atan2(z, p * (1 - e2 * Nr / (Nr + h)));
    }
    lat_deg = lat / DEG;
    lon_deg = std::atan2(y, x) / DEG;
    h_m = h;
}

Mat ned_to_ecef(double lat_deg, double lon_deg) {
    const double sp = std::sin(lat_deg * DEG), cp = std::cos(lat_deg * DEG);
    const double sl = std::sin(lon_deg * DEG), cl = std::cos(lon_deg * DEG);
    //        North        East   Down
    return Mat(3, 3, {-sp * cl, -sl, -cp * cl,
                      -sp * sl,  cl, -cp * sl,
                       cp,      0.0, -sp});
}

Mat ecef_to_eci_gmst(double theta) {
    const double c = std::cos(theta), s = std::sin(theta);
    return Mat(3, 3, {c, -s, 0,
                      s,  c, 0,
                      0,  0, 1});
}

Mat cubesat_area_body(double side, double length) {
    const double A_end = side * side;     // 0.1 x 0.1 = 0.01 m^2 (normal +-y)
    const double A_long = side * length;  // 0.1 x 0.3 = 0.03 m^2 (normals +-x, +-z)
    //            1:+x     2:+y    3:+z    4:-x     5:-y    6:-z
    return Mat(3, 6, {A_long, 0,     0,      -A_long, 0,      0,
                      0,      A_end, 0,      0,       -A_end, 0,
                      0,      0,     A_long, 0,       0,      -A_long});
}

// -----------------------------------------------------------------------------
// generate_workspace
// -----------------------------------------------------------------------------
Workspace generate_workspace(const WorkspaceConfig& cfg) {
    const std::size_t N = cfg.N;
    Workspace ws;
    ws.N = N;
    ws.dt = cfg.dt;
    ws.Magnetic_Field_ECI = Mat(3, N);
    ws.Sun_Intensity_Satellite = Mat(3, N);
    ws.Magnetic_Field_Body = Mat(3, N);
    ws.Sun_Intensity_Body = Mat(3, N);
    ws.Area = Array3(3, 6, N);
    ws.Area_Body = cubesat_area_body(cfg.side, cfg.length);
    ws.Ang_Vel_Satellite = Mat(3, N);
    ws.Quaternion_True = Mat(4, N);
    ws.Position_ECI = Mat(3, N);

    // Orbit constants exactly as detumbling_wxB.m computes them:
    //   mu=sqrt(a^3/(G*Mass_Earth)); Torb=2*pi*mu; n=2*pi/Torb; ma=n*T;
    const double inc = cfg.i_deg * DEG;
    const double raan = cfg.o_deg * DEG;
    const double mu = std::sqrt(std::pow(cfg.a, 3) / (cfg.G * cfg.Mass_Earth));
    const double Torb = 2 * ml::pi * mu;
    const double n = 2 * ml::pi / Torb;

    const double jd0 = julian_date(cfg.year, cfg.month, cfg.day, cfg.hour, cfg.minute, cfg.second);

    // Truth attitude / rate (column 1 = t = 0)
    Mat q = cfg.q0 / ml::norm(cfg.q0);
    Mat w = cfg.w0;
    const Mat L_zero = ml::zeros(3, 1);  // torque-free: no disturbance model

    for (std::size_t k = 1; k <= N; ++k) {
        const double t = double(k - 1) * cfg.dt;
        const double jd = jd0 + t / 86400.0;

        // --- orbit --------------------------------------------------------
        const double ma = n * t;  // mean anomaly, M0 = 0 at epoch
        Mat R = position_eci(cfg.a, cfg.e, inc, cfg.w, raan, ma);

        // --- geomagnetic field, PROPERLY: ECI -> ECEF -> geodetic, WMM in
        //     NED, NED -> ECEF -> ECI.  (The detumbling PORT keeps its
        //     NED-as-ECEF quirk; this substitute generator does not.)
        const double theta_g = gmst_rad(jd);
        const Mat C_ecef2eci = ecef_to_eci_gmst(theta_g);
        const Mat R_ecef = ml::t(C_ecef2eci) * R;
        double lat = 0, lon = 0, h = 0;
        ecef_to_geodetic(R_ecef, lat, lon, h);
        const double dy = decyear(cfg.year, cfg.month, cfg.day, cfg.hour, cfg.minute, cfg.second + t);
        const Mat B_ned = wrldmagm(h, lat, lon, dy, "2015");          // [nT]
        const Mat B_ecef = ned_to_ecef(lat, lon) * B_ned;
        const Mat B_eci = C_ecef2eci * B_ecef;                         // [nT]

        // --- Sun: satellite -> Sun unit vector (parallax-corrected), no eclipse
        Mat s = sun_position_eci(jd) - R;
        s = s / ml::norm(s);

        // --- body-frame quantities from the TRUE attitude -----------------
        const Mat A = attitude_matrix(q);  // inertial -> body
        const Mat B_body = A * B_eci;
        const Mat s_body = A * s;

        ws.Position_ECI.setCol(k, R);
        ws.Magnetic_Field_ECI.setCol(k, B_eci);
        ws.Sun_Intensity_Satellite.setCol(k, s);
        ws.Magnetic_Field_Body.setCol(k, B_body);
        ws.Sun_Intensity_Body.setCol(k, s_body);
        ws.Ang_Vel_Satellite.setCol(k, w);
        ws.Quaternion_True.setCol(k, q);
        for (std::size_t f = 1; f <= 6; ++f) ws.Area.setCol(f, k, ml::t(A) * ws.Area_Body.colv(f));

        // --- propagate truth to the next sample (same helpers / call
        //     pattern as detumbling_wxB.m's torque-free branch):
        //   [Ang_vel(:,count+1),w_dot] = Satellite_Rotation(Ang_vel(:,count),J,[0;0;0],T_samp);
        //   q(:,count+1) = Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot,T_samp);
        auto rot = Satellite_Rotation(w, cfg.J, L_zero, cfg.dt);
        Mat q_next = Quaternion_Dynamics(q, w, rot.second, cfg.dt);
        w = rot.first;
        q = q_next;
    }

    ws.source = "generated substitute (PDR orbit a=6978 km i=97.8 deg RAAN=337.5 deg, WMM2015, AA Sun, epoch "
                "2019-03-21 03:28 UTC, torque-free truth, N=" + std::to_string(N) + ")";
    return ws;
}

}  // namespace adcs
