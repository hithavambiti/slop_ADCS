// =============================================================================
//  ADCS-1 :: apps/detumbling_wxB.cpp
// -----------------------------------------------------------------------------
//  Line-for-line C++17 port of matlab_original/detumbling_wxB.m
//  (PDR_Second_Draft_ADCS.pdf, Appendix 8.3 "Detumbling (w x B) code").
//
//  WHAT IT SIMULATES
//    The 3U CubeSat right after deployment, tumbling at
//    w0 = (-0.2, 0.25, 0.2) rad/s, in a 600 km sun-synchronous-like orbit
//    (a = 6978 km, i = 97.8 deg).  Three magnetorquers (two torque ROD axes,
//    x and z, and one air COIL axis, y) are driven by the "w x B" law
//    (Avanzini & Giulietti, "Magnetic detumbling of a rigid spacecraft",
//    JGCD 2012):
//          m = k/|B| * ( w x B/|B| ),   k = 4*pi*Jmin*(1+sin(xi))/Torb,
//    with xi = i - 11.5 deg (inclination w.r.t. the geomagnetic equator),
//    saturated at the rod/coil maximum dipole.  The field is sampled every
//    T_mag(1) = 7 control steps (magnetometer sampling counter count_mag) and
//    held in between.  The simulation stops once all three body rates have
//    stayed below 0.01 rad/s for T_stop(2) = 714 consecutive samples
//    (714 * 0.014 s ~= 10 s), or at T = 11600 s (~2 orbits).
//
//  FAITHFULNESS
//    Same constants, statement order, indexing and variable names as the
//    MATLAB.  Each block quotes the MATLAB line(s) it ports.  Every bug or
//    oddity of the original is kept and marked "ORIGINAL QUIRK:"; the full
//    list with consequences is in docs/detumbling_wxB.md.
//    MATLAB arrays that grow by assignment past their end (Ang_vel(:,count+1),
//    B_eci(:,count), lat(count), ...) are ml::GrowCols / ml::Grow, which
//    reproduce MATLAB's zero-filled auto-growth; reads use .get()/const access,
//    which throw (like MATLAB's "index exceeds") instead of growing silently.
//
//  OUTPUT (instead of MATLAB figures; the original listing has no plot
//  commands at all, the CSVs are what one would plot from the workspace)
//    <outdir>/time.csv      count, T                      (count rows)
//    <outdir>/Ang_vel.csv   t, wx, wy, wz  [s, rad/s]     (count+1 rows)
//    <outdir>/q.csv         t, q1..q4 (scalar last)       (count+1 rows)
//    <outdir>/m.csv         t, mx, my, mz  [A m^2]        (count rows)
//    <outdir>/I.csv         t, Ix, Iy, Iz  [A]            (count rows)
//    <outdir>/power.csv     t, Px, Py, Pz  [mW]           (count rows)
//    <outdir>/L.csv         t, Lx, Ly, Lz  [N m]          (count rows)
//    <outdir>/B_body.csv    t, Bx, By, Bz  [T]            (count rows)
//    <outdir>/lat_long.csv  t, lat, long   [deg]          (count rows)
//    Column j of a MATLAB array is sample time t = (j-1)*T_samp.
//
//  USAGE
//    detumbling_wxB [outdir] [stride]
//      outdir  default ./out_detumbling_wxB
//      stride  write every stride-th column only (default 1 = everything)
// =============================================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <iostream>
#include <string>
#include <vector>

#include "adcs/env_dynamics.hpp"
#include "adcs/matlab_shim.hpp"

using namespace adcs;
using ml::Mat;

namespace {

// Write a GrowCols array as CSV with a leading time column t = (j-1)*T_samp.
// Columns that MATLAB would have but that were never grown that far (e.g. m
// before the controller switches on) are written as zeros, which is what
// MATLAB holds there too (the shim zero-fills on growth).
void write_cols(const std::string& path, const std::vector<std::string>& header, const ml::GrowCols& A,
                std::size_t ncols, double T_samp, std::size_t stride) {
    std::vector<std::vector<double>> cols(A.rows() + 1);
    for (std::size_t j = 1; j <= ncols; j += stride) {
        cols[0].push_back(double(j - 1) * T_samp);
        for (std::size_t i = 1; i <= A.rows(); ++i) cols[i].push_back(j <= A.cols() ? A(i, j) : 0.0);
    }
    std::vector<const std::vector<double>*> p;
    for (auto& c : cols) p.push_back(&c);
    ml::write_csv(path, header, p);
}

}  // namespace

int main(int argc, char** argv) {
    const std::string outdir = (argc > 1) ? argv[1] : "./out_detumbling_wxB";
    std::size_t stride = 1;
    if (argc > 2) {
        const long s = std::atol(argv[2]);
        if (s < 1) { std::cerr << "stride must be >= 1\n"; return 2; }
        stride = std::size_t(s);
    }

    // J=[2190,-4.324,-1.884;-4.324,647,3.476;-1.884,3.476,2227]*10^-5 ;
    const Mat J = Mat(3, 3, {2190, -4.324, -1.884, -4.324, 647, 3.476, -1.884, 3.476, 2227}) * std::pow(10.0, -5);

    // Jmin=647*(10^-5) ;
    const double Jmin = 647 * std::pow(10.0, -5);

    // Ang_vel(:,1)=[-0.2 0.25 0.2]' ;                    %initial angular velocity
    ml::GrowCols Ang_vel(3);
    Ang_vel.set(1, Mat::col({-0.2, 0.25, 0.2}));

    // q_init= [(1/2) (1/2) 0 (1/sqrt(2))]' ;             %initial quaternion
    Mat q_init = Mat::col({(1.0 / 2), (1.0 / 2), 0, (1 / std::sqrt(2.0))});

    // q_init = q_init/norm(q_init);
    q_init = q_init / ml::norm(q_init);

    // q(:,1) = q_init ;
    ml::GrowCols q(4);
    q.set(1, q_init);

    // R_Earth=6378000 ;
    const double R_Earth = 6378000;
    (void)R_Earth;  // ORIGINAL QUIRK: defined but never used

    // Altitude=600000 ;
    const double Altitude = 600000;

    // mc_max = 0.3240680923 ;
    const double mc_max = 0.3240680923;

    // mr_max = 0.3317726767 ;
    const double mr_max = 0.3317726767;

    // m_Max    = [ mr_max ; mc_max ; mr_max ];
    const Mat m_Max = Mat::col({mr_max, mc_max, mr_max});
    (void)m_Max;  // only used by the commented-out line 186 "m = min(m,m_Max)"

    // power_Max= [72.5 ; 481 ; 72.5]*10^-3 ;
    const Mat power_Max = Mat::col({72.5, 481, 72.5}) * std::pow(10.0, -3);

    // I_Max       = power_Max/5 ;
    const Mat I_Max = power_Max / 5;
    (void)I_Max;  // ORIGINAL QUIRK: defined but never used

    // G = 6.67428 * ( 10 ^ ( -11 ) ) ;
    const double G = 6.67428 * (std::pow(10.0, (-11)));

    // Mass_Earth = 5.972 * ( 10 ^ ( 24 ) ) ;
    const double Mass_Earth = 5.972 * (std::pow(10.0, (24)));

    // a=6978000 ;                     %semi major axis
    const double a = 6978000;

    // i=97.8*pi/180 ;                 %inclination in radian
    const double i = 97.8 * ml::pi / 180;

    // e=0.0000715 ;                   %eccentricity
    const double e = 0.0000715;

    // v=0 ;                           %true anomaly=0 at the instant of deployment
    const double v = 0;
    (void)v;  // ORIGINAL QUIRK: true anomaly never used (position_eci takes the MEAN anomaly ma)

    // w=pi ;                          %argument of perigee
    const double w = ml::pi;
    // o=337.5*pi/180 ;               %RAAN angle in radian
    const double o = 337.5 * ml::pi / 180;

    // mu=sqrt(a^3/(G*Mass_Earth)) ;
    // ORIGINAL QUIRK: "mu" is not the gravitational parameter but 1/n
    // (seconds per radian of mean motion); Torb = 2*pi*mu is the period.
    const double mu = std::sqrt(std::pow(a, 3) / (G * Mass_Earth));

    // Torb= 2*pi*mu ;
    const double Torb = 2 * ml::pi * mu;

    // I=zeros(3,1) ;                                % Parameters for Magnetorquers
    // ORIGINAL QUIRK: I is initialised as a 3x1 zero vector and then reused
    // (grown) as the magnetorquer CURRENT history I(:,count).
    ml::GrowCols I(3);
    I.set(1, ml::zeros(3, 1));

    // N_Coil = 500 ;
    const double N_Coil = 500;

    // N_Rod = 8700 ;
    const double N_Rod = 8700;

    // Area_Coil = 0.007396 ;
    const double Area_Coil = 0.007396;

    // Demag_Factor = 0.0056 ;
    const double Demag_Factor = 0.0056;

    // Relative_Permeability = 75000 ;
    const double Relative_Permeability = 75000;

    // Core_Radius = 0.002 ;
    const double Core_Radius = 0.002;

    // C = ( Relative_Permeability - 1 ) / ( 1 + ( Demag_Factor * ( Relative_Permeability - 1 ) ) ) ;
    double C = (Relative_Permeability - 1) / (1 + (Demag_Factor * (Relative_Permeability - 1)));

    // C = C + 1 ;
    C = C + 1;

    // KC = N_Coil * Area_Coil ;                 dipole per amp of the air coil [A m^2 / A]
    const double KC = N_Coil * Area_Coil;

    // KR = pi * ( Core_Radius ^ 2 ) * ( N_Rod ) * C ;   dipole per amp of the rod [A m^2 / A]
    const double KR = ml::pi * (std::pow(Core_Radius, 2)) * (N_Rod)*C;

    // k = (4*pi*Jmin*(1+sin(i-(11.5*pi/180))))/Torb ;
    const double k = (4 * ml::pi * Jmin * (1 + std::sin(i - (11.5 * ml::pi / 180)))) / Torb;

    // B =zeros(3:1) ;
    // ORIGINAL QUIRK: 3:1 is the EMPTY range, so zeros(3:1) is a 0x0 [] -- a
    // no-op "preallocation".  B is overwritten by wrldmagm before any use.
    Mat B;  // 0x0

    // T = 0;
    double T = 0;

    // % T_samp= 0.05 ;

    // T_samp = .014;
    const double T_samp = .014;

    // R_Sat=zeros(3:1) ;        ORIGINAL QUIRK: 0x0 [] again (no-op), then grown column-wise
    ml::GrowCols R_Sat(3);

    // M=zeros(3:1) ;            ORIGINAL QUIRK: 0x0 [], never used
    // M=zeros(3:1) ;            ORIGINAL QUIRK: duplicated line, still 0x0 [], never used
    Mat M;
    M = Mat();
    (void)M;

    // count= 0;
    std::size_t count = 0;

    // count_mag=0;
    std::size_t count_mag = 0;

    // T_fin = 0 ;
    double T_fin = 0;

    // % T_mag = [ 2 ; 20 ] ;

    // T_mag = [ 7 ; 72 ] ;
    const Mat T_mag = Mat::col({7, 72});

    // T_stop = [200,714] ;
    const Mat T_stop(1, 2, {200, 714});

    // Arrays that MATLAB creates/grows on first assignment inside the loop.
    ml::Grow lat, long_;  // "long" is a C++ keyword -> long_
    ml::GrowCols B_eci(3), q_compl(4), B_body_q(4), B_body(3), B_body_m(3), Ang_vel_m(3), b(3), b_dot(3), m(3),
        power(3), L(3), w_dot(3);
    double dy = 0, n = 0, ma = 0;
    Mat A_theta;

    //------------------------%Simulation Starts%----------------------------%

    // for T= 0 : T_samp : 11600
    // MATLAB's colon builds the vector up front: N = floor((11600-0)/T_samp)
    // (+ a few-ulp tolerance) elements beyond the first, element kk being
    // computed from the start (0 + kk*T_samp), not by accumulating T += T_samp.
    const std::size_t N_colon =
        std::size_t(std::floor((11600.0 - 0.0) / T_samp + 3.0 * std::numeric_limits<double>::epsilon() * (11600.0 / T_samp)));
    for (std::size_t kk = 0; kk <= N_colon; ++kk) {
        T = 0 + double(kk) * T_samp;

        // if ((abs(Ang_vel(1,count+1)) <= .01) && (abs(Ang_vel(2,count+1)) <= .01) && (abs(Ang_vel(3,count+1)) <= .01))
        //      T_fin = T_fin + 1 ;
        // else
        //      T_fin = 0 ;
        // end
        // (reads the LATEST rate column, count+1, BEFORE count is incremented)
        const ml::GrowCols& Ang_vel_c = Ang_vel;
        if ((std::fabs(Ang_vel_c(1, count + 1)) <= .01) && (std::fabs(Ang_vel_c(2, count + 1)) <= .01) &&
            (std::fabs(Ang_vel_c(3, count + 1)) <= .01)) {
            T_fin = T_fin + 1;
        } else {
            T_fin = 0;
        }

        // if T_fin >= T_stop(2)
        //      break ;
        // else
        if (T_fin >= T_stop(2)) {
            break;
        } else {
            // count = count + 1 ;
            count = count + 1;

            // dy = decyear( [ 2019 , 3 , 21 , 3 , 28, T] ) ;       % Time when Simulation Starts
            dy = decyear(2019, 3, 21, 3, 28, T);

            // n= 2*pi/Torb ;
            n = 2 * ml::pi / Torb;

            // ma= n*T ;                                            %mean anomaly
            ma = n * T;

            // R_Sat(:,count)= position_eci(a,e,i,w,o,ma ) ;                 %position vector of satellite
            R_Sat.set(count, position_eci(a, e, i, w, o, ma));

            // [lat(count), long(count)] = Lat_Long(R_Sat(:,count),T,0);
            {
                const auto ll = Lat_Long(R_Sat.get(count), T, 0);
                lat(count) = ll.first;
                long_(count) = ll.second;
            }

            // B = wrldmagm(Altitude, lat(count), long(count), dy, '2015') ;       %gives the magnetic field vector in ECEF
            // ORIGINAL QUIRK: wrldmagm returns North-East-DOWN components, not
            // ECEF; the NED vector is used as if it were ECEF below.  Also the
            // latitude passed is GEOCENTRIC (from Lat_Long) where wrldmagm
            // expects GEODETIC.  Both preserved.
            B = wrldmagm(Altitude, lat(count), long_(count), dy, "2015");

            // A_theta= ecef2eci(T) ;
            A_theta = ecef2eci(T);

            // B_eci(:,count)= A_theta*B*10^-9 ;                                   % Converts magnetic field from ECEF to ECI
            B_eci.set(count, A_theta * B * std::pow(10.0, -9));

            // Bq1 = B_eci(1,count) ;
            const double Bq1 = static_cast<const ml::GrowCols&>(B_eci)(1, count);
            // Bq2 = B_eci(2,count) ;
            const double Bq2 = static_cast<const ml::GrowCols&>(B_eci)(2, count);
            // Bq3 = B_eci(3,count) ;
            const double Bq3 = static_cast<const ml::GrowCols&>(B_eci)(3, count);

            // q_compl(:,count)        = [ -1; -1; -1; 1 ] .* q(:,count);
            q_compl.set(count, ml::times(Mat::col({-1, -1, -1, 1}), q.get(count)));

            // q0 = q_compl(1,count) ;  q1 = q_compl(2,count) ;
            // q2 = q_compl(3,count) ;  q3 = q_compl(4,count) ;
            // (names shifted by one w.r.t. the vector index: q3 is the scalar part)
            const double q0 = static_cast<const ml::GrowCols&>(q_compl)(1, count);
            const double q1 = static_cast<const ml::GrowCols&>(q_compl)(2, count);
            const double q2 = static_cast<const ml::GrowCols&>(q_compl)(3, count);
            const double q3 = static_cast<const ml::GrowCols&>(q_compl)(4, count);

            // B_eci_cross = [ 0, Bq3, -Bq2, Bq1 ; -Bq3, 0, Bq1, Bq2 ; Bq2, -Bq1, 0, Bq3 ; -Bq1,-Bq2, -Bq3, 0 ] ;
            const Mat B_eci_cross(4, 4, {0, Bq3, -Bq2, Bq1, -Bq3, 0, Bq1, Bq2, Bq2, -Bq1, 0, Bq3, -Bq1, -Bq2, -Bq3, 0});

            // qc_cross         = [ q3, q2, -q1, q0 ; -q2, q3, q0, q1 ; q1, -q0, q3, q2 ; -q0, -q1, -q2, q3 ] ;
            const Mat qc_cross(4, 4, {q3, q2, -q1, q0, -q2, q3, q0, q1, q1, -q0, q3, q2, -q0, -q1, -q2, q3});

            // B_body_q(:,count)      = qc_cross*B_eci_cross*q(:,count) ;
            // (quaternion sandwich; with the project's A(q) convention this
            //  evaluates to [A(q)'*B_eci ; 0] -- see docs/detumbling_wxB.md)
            B_body_q.set(count, qc_cross * B_eci_cross * q.get(count));

            // B_body(:,count)        = [ B_body_q(1,count) ; B_body_q(2,count) ; B_body_q(3,count) ] ;
            {
                const ml::GrowCols& Bq = B_body_q;
                B_body.set(count, Mat::col({Bq(1, count), Bq(2, count), Bq(3, count)}));
            }

            // if mod(count-1,T_mag(1,1))==0
            if (ml::mod(double(count) - 1, T_mag(1, 1)) == 0) {
                // count_mag=count_mag+1;
                count_mag = count_mag + 1;

                // B_body_m(:,count_mag)= B_body(:,count);
                B_body_m.set(count_mag, B_body.get(count));

                // Ang_vel_m(:,count_mag) = Ang_vel(:,count) ;
                Ang_vel_m.set(count_mag, Ang_vel.get(count));

                // b(:,count_mag)=(B_body(:,count_mag))/norm(B_body(:,count_mag)) ;
                // ORIGINAL QUIRK: indexes B_body with count_mag (an OLD sample),
                // and writes into b at index count_mag although b is otherwise
                // indexed by count (two index spaces in one array).
                b.set(count_mag, (B_body.get(count_mag)) / ml::norm(B_body.get(count_mag)));
            }

            // if count_mag>1
            // count_mag becomes 2 at count = 8 (mod(7,7)==0) and never decreases,
            // so the controller branch runs for every count >= 8; counts 1..7
            // (the first T_mag(1) samples, 7*0.014 = 0.098 s) are torque-free.
            if (count_mag > 1) {
                // b(:,count) = (B_body(:,count)/norm(B_body(:,count))) ;
                b.set(count, (B_body.get(count) / ml::norm(B_body.get(count))));

                // b_dot(:,count) = (b(:,count) - b(:,count-1))/T_samp ;
                // ORIGINAL QUIRK: b_dot is computed but never used (the B-dot
                // law at line 184 is commented out).  b(:,count-1) may be a
                // zero column or a count_mag-indexed column (see above).
                b_dot.set(count, (b.get(count) - b.get(count - 1)) / T_samp);

                // m(:,count) = (k/norm(B_body_m(:,count_mag))) * cross(Ang_vel_m(:,count_mag),(B_body_m(:,count_mag)/norm(B_body_m(:,count_mag))));
                m.set(count, (k / ml::norm(B_body_m.get(count_mag))) *
                                 ml::cross(Ang_vel_m.get(count_mag), (B_body_m.get(count_mag) / ml::norm(B_body_m.get(count_mag)))));

                // %      m(:,count)    = (k/norm(B_body(:,count)))*b_dot(:,count) ;
                // %      m = min(m,m_Max) ;

                // if abs(m(1,count)) > mr_max
                //       m(1,count) = sig(m(1,count))*mr_max ;
                // end
                if (std::fabs(m(1, count)) > mr_max) {
                    m(1, count) = sig(m(1, count)) * mr_max;
                }

                // if abs(m(2,count)) > mc_max
                //       m(2,count) = sig(m(1,count))*mc_max ;
                // end
                // ORIGINAL QUIRK: uses the sign of m(1,count), not m(2,count).
                if (std::fabs(m(2, count)) > mc_max) {
                    m(2, count) = sig(m(1, count)) * mc_max;
                }

                // if abs(m(3,count)) > mr_max
                //       m(3,count) = sig(m(1,count))*mr_max ;
                // end
                // ORIGINAL QUIRK: uses the sign of m(1,count), not m(3,count).
                if (std::fabs(m(3, count)) > mr_max) {
                    m(3, count) = sig(m(1, count)) * mr_max;
                }

                // if mod(count-1,T_mag(1)) == 0
                //       m(:,count_mag) = zeros(3,1) ;
                // end
                // ORIGINAL QUIRK: meant to switch the torquers off while the
                // magnetometer samples, but zeroes column count_mag, NOT count.
                // The applied dipole m(:,count) is untouched; instead an old
                // entry of the stored history (column count_mag) is wiped.
                if (ml::mod(double(count) - 1, T_mag(1)) == 0) {
                    m.set(count_mag, ml::zeros(3, 1));
                }

                // I(:,count) = [ m(1,count)/KR ; m(2,count)/KC ; m(3,count)/KR ] ;
                I.set(count, Mat::col({m(1, count) / KR, m(2, count) / KC, m(3, count) / KR}));

                // power(1,count)= abs(I(1,count))*5000 ;        % power supplied by the torquer along the three axes in mW
                power(1, count) = std::fabs(I(1, count)) * 5000;

                //   power(2,count)=    abs(I(2,count))*5000 ;
                power(2, count) = std::fabs(I(2, count)) * 5000;

                //   power(3,count)=    abs(I(3,count))*5000 ;
                power(3, count) = std::fabs(I(3, count)) * 5000;

                //   L(:,count)    = cross(m(:,count),B_body(:,count)) ;
                L.set(count, ml::cross(m.get(count), B_body.get(count)));

                // [ Ang_vel(:,count+1),w_dot(:,count)] = Satellite_Rotation(Ang_vel(:,count),J,L(:,count),T_samp);
                {
                    const auto sr = Satellite_Rotation(Ang_vel.get(count), J, L.get(count), T_samp);
                    Ang_vel.set(count + 1, sr.first);
                    w_dot.set(count, sr.second);
                }

                // [q( :, count+1)] =Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot(:,count),T_samp) ;      %finding the quaternion at next instant
                q.set(count + 1, Quaternion_Dynamics(q.get(count), Ang_vel.get(count), w_dot.get(count), T_samp));

            } else {
                // [Ang_vel(:,count+1),w_dot] = Satellite_Rotation(Ang_vel(:,count),J,[0;0;0],T_samp);
                // ORIGINAL QUIRK: assigns the WHOLE variable w_dot (not a
                // column), so w_dot becomes a plain 3x1 vector and any history
                // is wiped.  At count = 8 the controller branch then writes
                // w_dot(:,8), growing it to 3x8 with column 1 = the count-7
                // value and columns 2..7 zero.  Modelled by replacing w_dot.
                {
                    const auto sr = Satellite_Rotation(Ang_vel.get(count), J, Mat::col({0, 0, 0}), T_samp);
                    Ang_vel.set(count + 1, sr.first);
                    w_dot = ml::GrowCols(3);
                    w_dot.set(1, sr.second);
                }

                // [q( :, count+1)] = Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot,T_samp) ;
                // %finding the quaternion at next instant
                // (w_dot is the 3x1 variable just assigned)
                q.set(count + 1, Quaternion_Dynamics(q.get(count), Ang_vel.get(count), w_dot.get(1), T_samp));
            }
        }
    }

    // ------------------------------------------------------------------------
    //  Outputs (no plotting in the original listing; dump the workspace)
    // ------------------------------------------------------------------------
    std::error_code ec;
    std::filesystem::create_directories(outdir, ec);
    if (ec) { std::cerr << "cannot create output dir " << outdir << ": " << ec.message() << "\n"; return 1; }

    {
        std::vector<double> c, t;
        for (std::size_t j = 1; j <= count; j += stride) { c.push_back(double(j)); t.push_back(double(j - 1) * T_samp); }
        ml::write_csv(outdir + "/time.csv", {"count", "T"}, {&c, &t});
    }
    write_cols(outdir + "/Ang_vel.csv", {"t", "wx", "wy", "wz"}, Ang_vel, Ang_vel.cols(), T_samp, stride);
    write_cols(outdir + "/q.csv", {"t", "q1", "q2", "q3", "q4"}, q, q.cols(), T_samp, stride);
    write_cols(outdir + "/m.csv", {"t", "mx", "my", "mz"}, m, count, T_samp, stride);
    write_cols(outdir + "/I.csv", {"t", "Ix", "Iy", "Iz"}, I, count, T_samp, stride);
    write_cols(outdir + "/power.csv", {"t", "Px_mW", "Py_mW", "Pz_mW"}, power, count, T_samp, stride);
    write_cols(outdir + "/L.csv", {"t", "Lx", "Ly", "Lz"}, L, count, T_samp, stride);
    write_cols(outdir + "/B_body.csv", {"t", "Bx", "By", "Bz"}, B_body, count, T_samp, stride);
    {
        std::vector<double> t, la, lo;
        for (std::size_t j = 1; j <= count; j += stride) {
            t.push_back(double(j - 1) * T_samp);
            la.push_back(lat(j));
            lo.push_back(long_(j));
        }
        ml::write_csv(outdir + "/lat_long.csv", {"t", "lat", "long"}, {&t, &la, &lo});
    }

    // ------------------------------------------------------------------------
    //  Summary
    // ------------------------------------------------------------------------
    const Mat wf = Ang_vel.get(count + 1);
    double pmax[3] = {0, 0, 0};
    for (std::size_t j = 1; j <= power.cols(); ++j)
        for (std::size_t r = 1; r <= 3; ++r) pmax[r - 1] = std::max(pmax[r - 1], static_cast<const ml::GrowCols&>(power)(r, j));

    std::printf("detumbling_wxB (port of PDR Appendix 8.3)\n");
    std::printf("  gain k                      = %.10g kg m^2/s   (Torb = %.6f s)\n", k, Torb);
    std::printf("  KR, KC                      = %.10g, %.10g A m^2/A\n", KR, KC);
    std::printf("  iterations (count)          = %zu\n", count);
    std::printf("  count_mag                   = %zu\n", count_mag);
    std::printf("  loop variable T at exit     = %.6f s\n", T);
    std::printf("  time of final state         = %.6f s  (count*T_samp)\n", double(count) * T_samp);
    std::printf("  T_fin at exit               = %g  (break needs >= %g)\n", T_fin, T_stop(2));
    std::printf("  final Ang_vel(:,count+1)    = (%.10f, %.10f, %.10f) rad/s\n", wf(1), wf(2), wf(3));
    std::printf("  PDR reported w_final        = (-0.0019976663, -0.0000204341, 0.0003577060) rad/s\n");
    std::printf("  max power per axis          = (%.6f, %.6f, %.6f) mW   (power_Max = %.1f, %.1f, %.1f mW)\n", pmax[0],
                pmax[1], pmax[2], power_Max(1) * 1e3, power_Max(2) * 1e3, power_Max(3) * 1e3);
    // Post-processing only (not in the original): when did the rates first get
    // below 0.01 rad/s on all axes, and from which column on did they stay there?
    auto below = [&](std::size_t j) {
        const Mat wj = Ang_vel.get(j);
        return std::fabs(wj(1)) <= .01 && std::fabs(wj(2)) <= .01 && std::fabs(wj(3)) <= .01;
    };
    std::size_t first_below = 0, stay_below = 0;
    for (std::size_t j = 1; j <= Ang_vel.cols(); ++j)
        if (below(j)) { first_below = j; break; }
    for (std::size_t j = Ang_vel.cols(); j >= 1 && below(j); --j) stay_below = j;
    if (first_below)
        std::printf("  first state column with all |w|<=0.01 = %zu  (t = %.3f s, after %zu iterations)\n", first_below,
                    double(first_below - 1) * T_samp, first_below - 1);
    if (stay_below)
        std::printf("  all |w|<=0.01 continuously from column %zu  (t = %.3f s, after %zu iterations)\n", stay_below,
                    double(stay_below - 1) * T_samp, stay_below - 1);
    std::printf("  CSV output                  = %s (stride %zu)\n", outdir.c_str(), stride);
    return 0;
}
