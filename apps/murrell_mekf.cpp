// =============================================================================
//  ADCS-1 :: apps/murrell_mekf.cpp
// -----------------------------------------------------------------------------
//  Line-for-line port of murrell_mekf.m  (PDR_Second_Draft_ADCS.pdf, Appendix
//  8.2 "Murrell's Version MEKF code", pages 54-57; verbatim copy in
//  matlab_original/).
//
//  WHAT THE SCRIPT DOES
//    Multiplicative Extended Kalman Filter (gyro + 3-axis magnetometer (TAM)
//    + sun sensor) in Murrell's sequential form, run for 5400 s (~one orbit)
//    at 1 Hz.  State error vector  del_x = [del_theta (3, small-angle attitude
//    error, rad); del_b (3, gyro bias error, rad/s)].  The attitude itself is
//    carried as a unit quaternion q (scalar-last) outside the filter state.
//    Each step:  covariance propagation (phi = I + F*dt) -> two sequential
//    3-vector measurement updates (TAM then sun sensor) -> multiplicative
//    reset  q <- normalise(q + 0.5*Xi(q)*del_theta),  b <- b + del_b ->
//    quaternion propagation with the discrete Omega matrix THETA(w - b).
//    Initial q from QUEST (Quat_QUEST) at the first step.
//    WHY an MEKF / WHY Murrell's version: docs/murrell_mekf.md.
//
//  USAGE:  murrell_mekf [out_dir=./out_murrell_mekf] [workspace_csv_dir]
//
//  OUTPUT (instead of figure(1..6)):
//    fig1_dtheta_roll.csv   time, Dtheta_roll,  sigma_3_dtheta_r, sigma_3_minus_dtheta_r   [s, rad]
//    fig2_dtheta_pitch.csv  time, Dtheta_pitch, sigma_3_dtheta_p, sigma_3_minus_dtheta_p   [s, rad]
//    fig3_dtheta_yaw.csv    time, Dtheta_yaw,   sigma_3_dtheta_y, sigma_3_minus_dtheta_y   [s, rad]
//    fig4_bias_err1.csv     time, B1_err1, sigma_3_B1, sigma_3_minus_B1                    [s, deg/s]
//    fig5_bias_err2.csv     time, B1_err2, sigma_3_B2, sigma_3_minus_B2                    [s, deg/s]
//    fig6_bias_err3.csv     time, B1_err3, sigma_3_B3, sigma_3_minus_B3                    [s, deg/s]
//    theta.csv              t, theta1, theta2, theta3 (face 1 / 6 / 2 pointing error)      [s, deg]
//    estimate.csv           time, QUATER(1..4), Delta_BIAS(1..3)                           (extra, not plotted in MATLAB)
//
//  ORIGINAL QUIRKS PRESERVED (marked "ORIGINAL QUIRK" below; docs/murrell_mekf.md):
//    K1  Rk is 6x6 although only the top 3 rows of H/y/h are non-zero.
//    K2  Rk0 = (0.057/3)^2 = 0.019^2: 0.019 is the DEGREE figure quoted in the
//        PDR, used as if it were a dimensionless unit-vector noise std.
//    K3  Two-measurement sequential update del_x = del_x + K*(y-h-H*del_x),
//        with P updated in between and A NOT re-linearised between them.
//    K4  quat_in(:,T)=q is written inside the measurement loop (twice/step).
//    K5  Delta_BIAS indexed by t (not T) -- equal here.
//    K6  b_act random walk b_act + b_act*0.0001*(2*rand-1): ONE scalar rand
//        for all three axes, multiplicative.  b starts equal to b_act.
//    K7  Gyro "measurement" w = Ang_Vel_Satellite + b_act has NO white noise;
//        sig_v/sig_u only enter the filter's Q.
//    K8  Q is used as the discrete process noise without a del_t factor
//        (P=phi*P*phi'+G*Q*G'), phi = eye(6)+F*del_t (1st order).
//    K9  P is propagated at the START of each step (also at T==1, before the
//        first update); q is propagated at the END of the step.
//    K10 THETA built with z = w - b AFTER the bias update; division by
//        norm(z) -> NaN if z == 0 (kept).
//    K11 sigma_3_B2 and sigma_3_B3 use std(B1_err1) (copy-paste bug); their
//        minus counterparts correctly use B1_err2 / B1_err3.
//    K12 std() recomputed over the whole growing history every step (O(N^2)),
//        and it is the std of the ESTIMATION CORRECTIONS del_x, not a 3-sigma
//        from P.
//    K13 RMS_err = sqrt(RMS_theta/5000) while RMS_theta sums only T>1000
//        (4400 samples).
//    K14 "for M=1:1:1" plus a separate alpha counter (RMS_err(alpha)).
//    K15 B1_err* is del_b in deg/s, i.e. the per-step CORRECTION, not b-b_act
//        (the b_act-b expression survives only as a comment).
//    K16 Unused bookkeeping kept: time, quat_in, quat, QUATER, ASD, DB,
//        Area_ESTIMATED, r_i/b_i_meas, Rk0.
//    K17 Pointing error = angle of single face normals (faces 1, 6, 2),
//        evaluated with the UPDATED (not yet propagated) A against Area(:,f,T).
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <string>

#include "adcs/determination.hpp"
#include "adcs/env_dynamics.hpp"
#include "adcs/workspace.hpp"

using namespace adcs;
using ml::Mat;

namespace {
// MATLAB std() of a whole growing row vector (Grow).
double stdv(const ml::Grow& g) { return ml::matlab_std(g.vec()); }
// [A,B;C,D] for 3x3 blocks
Mat blk(const Mat& A, const Mat& B, const Mat& C, const Mat& D) { return ml::vcat(ml::hcat(A, B), ml::hcat(C, D)); }
}  // namespace

int main(int argc, char** argv) {
    const std::string out_dir = argc > 1 ? argv[1] : "./out_murrell_mekf";
    const std::string ws_dir = argc > 2 ? argv[2] : "";
    std::filesystem::create_directories(out_dir);

    // ---- MATLAB workspace (left behind by the team's simulator) -------------
    const Workspace ws = load_or_generate_workspace(ws_dir);
    ws.require(5400, "murrell_mekf");  // reads columns t = 1..5400
    const Mat& Magnetic_Field_ECI = ws.Magnetic_Field_ECI;
    const Mat& Sun_Intensity_Satellite = ws.Sun_Intensity_Satellite;
    const Mat& Magnetic_Field_Body = ws.Magnetic_Field_Body;
    const Mat& Sun_Intensity_Body = ws.Sun_Intensity_Body;
    const Array3& Area = ws.Area;
    const Mat& Area_Body = ws.Area_Body;
    const Mat& Ang_Vel_Satellite = ws.Ang_Vel_Satellite;
    std::cout << "murrell_mekf: workspace = " << ws.source << "\n";
    const auto wall0 = std::chrono::steady_clock::now();

    // clc;
    // %EXTENDED KALMAN FILTER (GYRO + TAM + Sun Sensor)
    // Rk0=((0.057/3)^(2))*eye(6);      %Measurement Noise Matrix
    //   ORIGINAL QUIRK (K1, K2): 6x6, and 0.019 is a degree figure.
    Mat Rk0 = (std::pow(0.057 / 3, 2)) * ml::eye(6);
    // Rk=Rk0;
    Mat Rk = Rk0;
    // pq=(3.0462*10^(-6))*eye(3);     %Error Covariance Matrix of error quaternion
    //   3.0462e-6 rad^2 = (0.1 deg)^2
    Mat pq = (3.0462 * std::pow(10.0, -6)) * ml::eye(3);
    // pb=(9.4018*10^(-13))*eye(3);    %Error Covariance Matrix of gyro bias
    //   9.4018e-13 (rad/s)^2 = (0.2 deg/h)^2
    Mat pb = (9.4018 * std::pow(10.0, -13)) * ml::eye(3);
    // P0=[pq,zeros(3);zeros(3),pb];   %State Covariance Matrix
    Mat P0 = blk(pq, ml::zeros(3), ml::zeros(3), pb);
    // %%%GYRO MODEL :
    // b=((0.0072*pi)/(180))*[1;1;1]; %initial bias     (0.0072 deg/s in-run bias stability)
    Mat b = ((0.0072 * ml::pi) / (180)) * Mat::col({1, 1, 1});
    //     %Gyro Noise Parameters
    // sig_u=sqrt(10)*10^(-10);     rate random walk      [rad/s^(3/2)]
    double sig_u = std::sqrt(10) * std::pow(10.0, -10);
    // sig_v=sqrt(10)*10^(-7);      angle random walk     [rad/s^(1/2)]
    double sig_v = std::sqrt(10) * std::pow(10.0, -7);
    // alpha=1;                     ORIGINAL QUIRK (K14)
    std::size_t alpha = 1;

    // Workspace-style growing arrays (MATLAB creates them on first assignment)
    ml::Grow time, B1_err1, B1_err2, B1_err3, Dtheta_roll, Dtheta_pitch, Dtheta_yaw, DB, ASD;
    ml::Grow theta1, theta2, theta3, RMS_err;
    ml::Grow sigma_3_dtheta_r, sigma_3_minus_dtheta_r, sigma_3_dtheta_p, sigma_3_minus_dtheta_p;
    ml::Grow sigma_3_dtheta_y, sigma_3_minus_dtheta_y, sigma_3_B1, sigma_3_minus_B1;
    ml::Grow sigma_3_B2, sigma_3_minus_B2, sigma_3_B3, sigma_3_minus_B3;
    ml::GrowCols quat_in(4), quat(4), QUATER(4), Area_ESTIMATED(3), Delta_BIAS(3);
    Mat q;  // MATLAB: undefined until q=Quat_QUEST(...) at T==1  (%q=q0;)
    Mat b_act, del_theta, del_b, w;
    Mat P, del_x;

    // for M=1:1:1                  ORIGINAL QUIRK (K14): a one-pass loop
    for (int M = 1; M <= 1; M += 1) {
        // RMS_theta=0;
        double RMS_theta = 0;
        // %q=q0;
        // P=P0;
        P = P0;
        // del_t=1;
        int del_t = 1;
        // del_x=zeros(6,1);
        del_x = ml::zeros(6, 1);
        // T=1;
        std::size_t T = 1;
        // Area_b1=Area_Body(:,1);  Area_b2=Area_Body(:,6);  Area_b3=Area_Body(:,2);
        Mat Area_b1 = Area_Body.colv(1);
        Mat Area_b2 = Area_Body.colv(6);
        Mat Area_b3 = Area_Body.colv(2);
        // b_act=b;                 ORIGINAL QUIRK (K6): bias estimate starts exact
        b_act = b;
        // for t=1:del_t:5400
        for (std::size_t t = 1; t <= 5400; t += del_t) {
            // time(T)=t;
            time(T) = double(t);
            // Area_e1=Area(:,1,T);  Area_e2=Area(:,6,T);  Area_e3=Area(:,2,T);
            Mat Area_e1 = Area.col(1, T);
            Mat Area_e2 = Area.col(6, T);
            Mat Area_e3 = Area.col(2, T);
            // %%%MEASUREMENT   (additive 0.1 % noise on the unit vectors,
            //                  12 rand draws, left to right, as in the listing)
            // r1=Magnetic_Field_ECI(:,t);
            Mat r1 = Magnetic_Field_ECI.colv(t);
            // r1=r1/norm(r1);
            r1 = r1 / ml::norm(r1);
            // e_r1=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_r1 = Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001});
            // r1=r1+e_r1;
            r1 = r1 + e_r1;
            // r1=r1/norm(r1);
            r1 = r1 / ml::norm(r1);
            // r2=Sun_Intensity_Satellite(:,t);
            Mat r2 = Sun_Intensity_Satellite.colv(t);
            // r2=r2/norm(r2);
            r2 = r2 / ml::norm(r2);
            // e_r2=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_r2 = Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001});
            // r2=r2+e_r2;
            r2 = r2 + e_r2;
            // r2=r2/norm(r2);
            r2 = r2 / ml::norm(r2);
            // r_i=[r1,r2];
            Mat r_i = ml::hcat(r1, r2);
            // b1_meas=Magnetic_Field_Body(:,t);
            Mat b1_meas = Magnetic_Field_Body.colv(t);
            // b1_meas=b1_meas/norm(b1_meas);
            b1_meas = b1_meas / ml::norm(b1_meas);
            // e_b1=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_b1 = Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001});
            // b1_meas=b1_meas+e_b1;
            b1_meas = b1_meas + e_b1;
            // b1_meas=b1_meas/norm(b1_meas);
            b1_meas = b1_meas / ml::norm(b1_meas);
            // b2_meas=Sun_Intensity_Body(:,t);
            Mat b2_meas = Sun_Intensity_Body.colv(t);
            // b2_meas=b2_meas/norm(b2_meas);
            b2_meas = b2_meas / ml::norm(b2_meas);
            // e_b2=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_b2 = Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001});
            // b2_meas=b2_meas+e_b2;
            b2_meas = b2_meas + e_b2;
            // b2_meas=b2_meas/norm(b2_meas);
            b2_meas = b2_meas / ml::norm(b2_meas);
            // b_i_meas=[b1_meas,b2_meas];
            Mat b_i_meas = ml::hcat(b1_meas, b2_meas);
            // if T==1
            //     q=Quat_QUEST(b1_meas,b2_meas,r1,r2);    (QUEST initialisation)
            // end
            if (T == 1) {
                q = Quat_QUEST(b1_meas, b2_meas, r1, r2);
            }
            // %%%PROPAGATION
            // eps_q=[q(4),-q(3),q(2);q(3),q(4),-q(1);-q(2),q(1),q(4);-q(1),-q(2),-q(3)];
            //   Xi(q): maps a small rotation vector to a quaternion increment
            Mat eps_q(4, 3, {q(4), -q(3), q(2),
                             q(3), q(4), -q(1),
                             -q(2), q(1), q(4),
                             -q(1), -q(2), -q(3)});
            // % w=Ang_Vel_Satellite(:,t);
            // b_act= b_act + b_act*0.0001*(2*rand-1);     ORIGINAL QUIRK (K6): one rand, 13th draw of the step
            b_act = b_act + b_act * 0.0001 * (2 * ml::rand() - 1);
            // w=Ang_Vel_Satellite(:,t)+b_act;              ORIGINAL QUIRK (K7): no gyro white noise
            w = Ang_Vel_Satellite.colv(t) + b_act;
            // w_cross=[0,-w(3),w(2);w(3),0,-w(1);-w(2),w(1),0];
            Mat w_cross(3, 3, {0, -w(3), w(2),
                               w(3), 0, -w(1),
                               -w(2), w(1), 0});
            // F=[-w_cross,-eye(3);zeros(3),zeros(3)];
            Mat F = blk(-w_cross, -ml::eye(3), ml::zeros(3), ml::zeros(3));
            // G=[-eye(3),zeros(3);zeros(3),eye(3)];
            Mat G = blk(-ml::eye(3), ml::zeros(3), ml::zeros(3), ml::eye(3));
            // %G=[-eye(3)*del_t-w_cross*(del_t^2)/2,-eye(3)*(del_t^2)/2;zeros(3),del_t*eye(3)];
            // Q=[sig_v^(2)*eye(3),zeros(3);zeros(3),sig_u^(2)*eye(3)];
            Mat Q = blk(std::pow(sig_v, 2) * ml::eye(3), ml::zeros(3), ml::zeros(3), std::pow(sig_u, 2) * ml::eye(3));
            // phi=eye(6,6)+F*del_t;                         ORIGINAL QUIRK (K8): 1st-order phi
            Mat phi = ml::eye(6, 6) + F * double(del_t);
            // P=phi*P*phi'+G*Q*G';                          ORIGINAL QUIRK (K8, K9)
            P = phi * P * ml::t(phi) + G * Q * ml::t(G);
            // A = [q(4)^2+q(1)^2-q(2)^2-q(3)^2, ... ]'; %Attitude matrix   (== attitude_matrix)
            Mat A = attitude_matrix(q);
            // del_x=zeros(6,1);
            del_x = ml::zeros(6, 1);
            // for i=1:1:2                  Murrell's sequential update: one 3-vector at a time
            for (std::size_t i = 1; i <= 2; i += 1) {
                // y = [b_i_meas(:,i);zeros(3,1)];
                Mat y = ml::vcat(b_i_meas.colv(i), ml::zeros(3, 1));
                // b1 = A*r_i(:,i);
                Mat b1 = A * r_i.colv(i);
                // h = [b1;zeros(3,1)];
                Mat h = ml::vcat(b1, ml::zeros(3, 1));
                // quat_in(:,T)=q;          ORIGINAL QUIRK (K4)
                quat_in.set(T, q);
                // %%%GAIN
                // b1_cross = [0,-b1(3),b1(2);b1(3),0,-b1(1);-b1(2),b1(1),0];
                Mat b1_cross(3, 3, {0, -b1(3), b1(2),
                                    b1(3), 0, -b1(1),
                                    -b1(2), b1(1), 0});
                // H = [b1_cross,zeros(3);zeros(3,6)];        %Observation Sensitivity Matrix
                Mat H = ml::vcat(ml::hcat(b1_cross, ml::zeros(3)), ml::zeros(3, 6));
                // %Rk=Rk0+H*P*H';
                // K = P*H'/(H*P*H'+Rk);   %Kalman Gain           ORIGINAL QUIRK (K1): 6x6 Rk
                Mat K = ml::mrdivide(P * ml::t(H), (H * P * ml::t(H) + Rk));
                // %%%UPDATE
                // P=(eye(6)-K*H)*P;
                P = (ml::eye(6) - K * H) * P;
                // del_x = del_x+K*(y-h-H*del_x);                 ORIGINAL QUIRK (K3)
                del_x = del_x + K * (y - h - H * del_x);
            }
            // %%%RESET
            // %del_x = K*(y-h);
            // del_theta = del_x(1:3,1);
            del_theta = del_x.block(1, 3, 1, 1);
            // del_b = del_x(4:6,1);
            del_b = del_x.block(4, 6, 1, 1);
            // Delta_BIAS(:,t)=del_b;           ORIGINAL QUIRK (K5): indexed by t
            Delta_BIAS.set(t, del_b);
            // q = q + 0.5*eps_q*del_theta;     multiplicative reset (1st order)
            q = q + 0.5 * eps_q * del_theta;
            // q=q/norm(q);
            q = q / ml::norm(q);
            // quat(:,T)=q;
            quat.set(T, q);
            // b = b + del_b;
            b = b + del_b;
            // B1_err1(T)=del_b(1)*180/pi;%((b_act(1)-b(1))*100)/(b_act(1));   %change in x-axis
            //   ORIGINAL QUIRK (K15): the correction, in deg/s
            B1_err1(T) = del_b(1) * 180 / ml::pi;
            // B1_err2(T)=del_b(2)*180/pi;
            B1_err2(T) = del_b(2) * 180 / ml::pi;
            // B1_err3(T)=del_b(3)*180/pi;
            B1_err3(T) = del_b(3) * 180 / ml::pi;
            // A=[q(4)^2+q(1)^2-q(2)^2-q(3)^2, ... ]';     (updated estimate)
            A = attitude_matrix(q);

            // z=w-b;                        ORIGINAL QUIRK (K10): b already updated
            Mat z = w - b;
            // shy=(sin(0.5*norm(z)*del_t)*z)/norm(z);     (NaN if norm(z)==0 -- kept)
            Mat shy = (std::sin(0.5 * ml::norm(z) * del_t) * z) / ml::norm(z);
            // shy_cross=[0,-shy(3),shy(2);shy(3),0,-shy(1);-shy(2),shy(1),0];
            Mat shy_cross(3, 3, {0, -shy(3), shy(2),
                                 shy(3), 0, -shy(1),
                                 -shy(2), shy(1), 0});
            // THETA=[cos(0.5*norm(z)*del_t)*eye(3)-shy_cross,shy;-shy',cos(0.5*norm(z)*del_t)];
            Mat THETA = ml::vcat(ml::hcat(std::cos(0.5 * ml::norm(z) * del_t) * ml::eye(3) - shy_cross, shy),
                                 ml::hcat(-ml::t(shy), Mat(1, 1, std::cos(0.5 * ml::norm(z) * del_t))));
            // q=THETA*q;                    discrete quaternion propagation to t+1
            q = THETA * q;

            // Dtheta_roll(T)=del_theta(1,1);  Dtheta_pitch(T)=del_theta(2,1);  Dtheta_yaw(T)=del_theta(3,1);
            Dtheta_roll(T) = del_theta(1, 1);
            Dtheta_pitch(T) = del_theta(2, 1);
            Dtheta_yaw(T) = del_theta(3, 1);
            // DB(T)=del_b(1,1);
            DB(T) = del_b(1, 1);
            // %W_TRUE(T)=w_true(1);  %W(T)=w(1);
            // QUATER(:,T)=q;
            QUATER.set(T, q);
            // ASD(T)=QUATER(4,T);
            ASD(T) = QUATER(4, T);
            // %ERR_B1(T)=ERR_B(1,1,T);
            // Area_b1_est=A*Area_e1;  Area_b2_est=A*Area_e2;  Area_b3_est=A*Area_e3;
            Mat Area_b1_est = A * Area_e1;
            Mat Area_b2_est = A * Area_e2;
            Mat Area_b3_est = A * Area_e3;
            // theta1(t)=acosd(dot(Area_b1_est,Area_b1)/(norm(Area_b1_est)*norm(Area_b1)));
            theta1(t) = ml::acosd(ml::dot(Area_b1_est, Area_b1) / (ml::norm(Area_b1_est) * ml::norm(Area_b1)));
            // theta2(t)=acosd(dot(Area_b2_est,Area_b2)/(norm(Area_b2_est)*norm(Area_b2)));
            theta2(t) = ml::acosd(ml::dot(Area_b2_est, Area_b2) / (ml::norm(Area_b2_est) * ml::norm(Area_b2)));
            // theta3(t)=acosd(dot(Area_b3_est,Area_b3)/(norm(Area_b3_est)*norm(Area_b3)));
            theta3(t) = ml::acosd(ml::dot(Area_b3_est, Area_b3) / (ml::norm(Area_b3_est) * ml::norm(Area_b3)));
            // Area_ESTIMATED(:,T)=Area_b1_est;
            Area_ESTIMATED.set(T, Area_b1_est);
            // if T>1000
            //     RMS_theta=RMS_theta+theta1(t)^2;     ORIGINAL QUIRK (K13): 4400 samples
            // end
            if (T > 1000) {
                RMS_theta = RMS_theta + std::pow(theta1(t), 2);
            }
            //   ORIGINAL QUIRK (K12): std over the whole history, every step
            // sigma_3_dtheta_r(T)=3*std(Dtheta_roll);  sigma_3_minus_dtheta_r(T)=-3*std(Dtheta_roll);
            sigma_3_dtheta_r(T) = 3 * stdv(Dtheta_roll);
            sigma_3_minus_dtheta_r(T) = -3 * stdv(Dtheta_roll);
            // sigma_3_dtheta_p(T)=3*std(Dtheta_pitch);  sigma_3_minus_dtheta_p(T)=-3*std(Dtheta_pitch);
            sigma_3_dtheta_p(T) = 3 * stdv(Dtheta_pitch);
            sigma_3_minus_dtheta_p(T) = -3 * stdv(Dtheta_pitch);
            // sigma_3_dtheta_y(T)=3*std(Dtheta_yaw);  sigma_3_minus_dtheta_y(T)=-3*std(Dtheta_yaw);
            sigma_3_dtheta_y(T) = 3 * stdv(Dtheta_yaw);
            sigma_3_minus_dtheta_y(T) = -3 * stdv(Dtheta_yaw);
            // sigma_3_B1(T)=3*std(B1_err1);  sigma_3_minus_B1(T)=-3*std(B1_err1);
            sigma_3_B1(T) = 3 * stdv(B1_err1);
            sigma_3_minus_B1(T) = -3 * stdv(B1_err1);
            // sigma_3_B2(T)=3*std(B1_err1);            ORIGINAL QUIRK (K11): B1_err1, not B1_err2
            sigma_3_B2(T) = 3 * stdv(B1_err1);
            // sigma_3_minus_B2(T)=-3*std(B1_err2);
            sigma_3_minus_B2(T) = -3 * stdv(B1_err2);
            // sigma_3_B3(T)=3*std(B1_err1);            ORIGINAL QUIRK (K11): B1_err1, not B1_err3
            sigma_3_B3(T) = 3 * stdv(B1_err1);
            // sigma_3_minus_B3(T)=-3*std(B1_err3);
            sigma_3_minus_B3(T) = -3 * stdv(B1_err3);
            // T=T+1;
            T = T + 1;
        }
        // RMS_err(alpha)=sqrt(RMS_theta/5000);         ORIGINAL QUIRK (K13)
        RMS_err(alpha) = std::sqrt(RMS_theta / 5000);
        // alpha=alpha+1;
        alpha = alpha + 1;
    }
    // %True_RMS=sum(RMS_err)/100;
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();

    // ---- figure(1)..figure(6) -> CSV ---------------------------------------
    const std::string d = out_dir + "/";
    ml::write_csv(d + "fig1_dtheta_roll.csv", {"time", "Dtheta_roll", "sigma_3_dtheta_r", "sigma_3_minus_dtheta_r"},
                  {&time.vec(), &Dtheta_roll.vec(), &sigma_3_dtheta_r.vec(), &sigma_3_minus_dtheta_r.vec()});
    ml::write_csv(d + "fig2_dtheta_pitch.csv", {"time", "Dtheta_pitch", "sigma_3_dtheta_p", "sigma_3_minus_dtheta_p"},
                  {&time.vec(), &Dtheta_pitch.vec(), &sigma_3_dtheta_p.vec(), &sigma_3_minus_dtheta_p.vec()});
    ml::write_csv(d + "fig3_dtheta_yaw.csv", {"time", "Dtheta_yaw", "sigma_3_dtheta_y", "sigma_3_minus_dtheta_y"},
                  {&time.vec(), &Dtheta_yaw.vec(), &sigma_3_dtheta_y.vec(), &sigma_3_minus_dtheta_y.vec()});
    ml::write_csv(d + "fig4_bias_err1.csv", {"time", "B1_err1", "sigma_3_B1", "sigma_3_minus_B1"},
                  {&time.vec(), &B1_err1.vec(), &sigma_3_B1.vec(), &sigma_3_minus_B1.vec()});
    ml::write_csv(d + "fig5_bias_err2.csv", {"time", "B1_err2", "sigma_3_B2", "sigma_3_minus_B2"},
                  {&time.vec(), &B1_err2.vec(), &sigma_3_B2.vec(), &sigma_3_minus_B2.vec()});
    ml::write_csv(d + "fig6_bias_err3.csv", {"time", "B1_err3", "sigma_3_B3", "sigma_3_minus_B3"},
                  {&time.vec(), &B1_err3.vec(), &sigma_3_B3.vec(), &sigma_3_minus_B3.vec()});
    ml::write_csv(d + "theta.csv", {"t", "theta1_face1_deg", "theta2_face6_deg", "theta3_face2_deg"},
                  {&time.vec(), &theta1.vec(), &theta2.vec(), &theta3.vec()});
    {
        std::vector<std::vector<double>> c(7);
        for (std::size_t k = 1; k <= QUATER.cols(); ++k) {
            for (std::size_t r = 1; r <= 4; ++r) c[r - 1].push_back(QUATER(r, k));
            for (std::size_t r = 1; r <= 3; ++r) c[4 + r - 1].push_back(Delta_BIAS(r, k));
        }
        ml::write_csv(d + "estimate.csv", {"time", "q1", "q2", "q3", "q4", "Delta_BIAS1", "Delta_BIAS2", "Delta_BIAS3"},
                      {&time.vec(), &c[0], &c[1], &c[2], &c[3], &c[4], &c[5], &c[6]});
    }

    // ---- summary ------------------------------------------------------------
    const std::size_t Tn = Dtheta_roll.size();
    double th_max = 0;
    for (std::size_t k = 1001; k <= theta1.size(); ++k) th_max = std::max(th_max, theta1(k));
    std::printf("RMS_err (face 1, T>1000, /5000 quirk) = %.6g deg\n", RMS_err(1));
    std::printf("  same with /4400 (for reference only) = %.6g deg\n", RMS_err(1) * std::sqrt(5000.0 / 4400.0));
    std::printf("max theta1 for T>1000                  = %.6g deg\n", th_max);
    std::printf("final theta1/2/3                       = %.6g %.6g %.6g deg\n", theta1(Tn), theta2(Tn), theta3(Tn));
    std::printf("final del_theta                        = [%.6g, %.6g, %.6g] rad\n", del_theta(1), del_theta(2),
                del_theta(3));
    std::printf("final 3*std(Dtheta_roll/pitch/yaw)     = [%.6g, %.6g, %.6g] rad  (PDR: [1.4434e-06, 1.3292e-06, 1.2843e-06])\n",
                sigma_3_dtheta_r(Tn), sigma_3_dtheta_p(Tn), sigma_3_dtheta_y(Tn));
    std::printf("final 3*std(B1_err1)                   = %.6g deg/s     (PDR: 1.0499e-07 deg/s)\n", sigma_3_B1(Tn));
    std::printf("final bias estimate b                  = [%.10g, %.10g, %.10g] rad/s\n", b(1), b(2), b(3));
    std::printf("true bias b_act                        = [%.10g, %.10g, %.10g] rad/s\n", b_act(1), b_act(2), b_act(3));
    std::printf("b - b_act                              = [%.4g, %.4g, %.4g] rad/s\n", b(1) - b_act(1), b(2) - b_act(2),
                b(3) - b_act(3));
    std::printf("runtime (not in MATLAB)                = %.3f s for %zu steps\n", wall, Tn);
    std::printf("CSV written to %s\n", out_dir.c_str());
    return 0;
}
