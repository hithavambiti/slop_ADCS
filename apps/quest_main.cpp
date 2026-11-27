// =============================================================================
//  ADCS-1 :: apps/quest_main.cpp
// -----------------------------------------------------------------------------
//  Line-for-line port of quest_main.m  (PDR_Second_Draft_ADCS.pdf, Appendix
//  8.1 "QUEST code", pages 53-54; verbatim copy in matlab_original/).
//
//  WHAT THE SCRIPT DOES
//    Monte-Carlo accuracy study of the QUEST attitude estimator: 1000 runs
//    (alpha) x 600 one-second steps (t).  At every step the magnetometer and
//    sun-sensor vectors (body AND reference) are corrupted with 0.1 %
//    multiplicative uniform noise on every component, QUEST is solved
//    inline, and the pointing error of body face 1 is measured as
//        theta(t) = acosd( (A_est*Area(:,1,T)) . Area_Body(:,1) / norms ).
//    The per-run RMS over T > 10 (590 samples) is averaged over the 1000 runs
//    into AVG_RMS -- the team quotes 0.0317 deg (Algorithm.docx).
//    WHY QUEST: see include/adcs/determination.hpp and docs/quest.md.
//
//  USAGE:  quest_main [out_dir=./out_quest_main] [workspace_csv_dir]
//    Without a workspace dir the SUBSTITUTE workspace is generated
//    (docs/workspace.md); with one, the team's exported CSVs are used.
//
//  OUTPUT (instead of the commented-out  %plot(time,theta); ):
//    theta_last_run.csv  : time, theta   (last Monte-Carlo run)       [s, deg]
//    monte_carlo.csv     : M, Av_thetaMat, time_QUEST                 [-, deg, s]
//
//  ORIGINAL QUIRKS PRESERVED (all listed in docs/quest.md):
//    Q1  A single tic before the outer loop, so time_QUEST(M)=toc is the
//        CUMULATIVE time of runs 1..M, not the time of run M.
//    Q2  sum_theta skips T<=10 and is divided by 590 (=600-10): correct
//        count, but hard-coded (would be wrong if the 600 changed).
//    Q3  Two counters, T (workspace column) and t (theta index), always equal.
//    Q4  `max` shadows the MATLAB builtin (here max_).
//    Q5  Fixed 10 Newton iterations, no convergence test; adj() via det*inv.
//    Q6  Noise is MULTIPLICATIVE on the raw vector components
//        (X.*[(2*rand-1)*0.001;...]) before normalisation, i.e. a component
//        that is ~0 gets ~0 noise.  (The MEKF script adds noise instead.)
//    Q7  The truth attitude is never used directly: the error is the angle of
//        ONE face normal (face 1), which is blind to rotation about it.
//    Q8  theta (and time) are never cleared between runs; every run
//        overwrites all 600 entries so this has no effect.
// =============================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <string>

#include "adcs/env_dynamics.hpp"
#include "adcs/workspace.hpp"

using namespace adcs;
using ml::Mat;

int main(int argc, char** argv) {
    const std::string out_dir = argc > 1 ? argv[1] : "./out_quest_main";
    const std::string ws_dir = argc > 2 ? argv[2] : "";
    std::filesystem::create_directories(out_dir);

    // ---- MATLAB workspace (left behind by the team's simulator) -------------
    const Workspace ws = load_or_generate_workspace(ws_dir);
    ws.require(600, "quest_main");  // reads columns T = 1..600
    const Mat& Magnetic_Field_ECI = ws.Magnetic_Field_ECI;
    const Mat& Sun_Intensity_Satellite = ws.Sun_Intensity_Satellite;
    const Mat& Magnetic_Field_Body = ws.Magnetic_Field_Body;
    const Mat& Sun_Intensity_Body = ws.Sun_Intensity_Body;
    const Array3& Area = ws.Area;
    const Mat& Area_Body = ws.Area_Body;
    std::cout << "quest_main: workspace = " << ws.source << "\n";

    // clc;
    // tic;                         -- ORIGINAL QUIRK (Q1): the ONLY tic.
    ml::tic();
    // Area_b1=Area_Body(:,1);
    Mat Area_b1 = Area_Body.colv(1);

    // a1=0.5;  a2=0.5;             -- equal QUEST weights for TAM and sun sensor
    double a1 = 0.5;
    double a2 = 0.5;
    // M=1;
    std::size_t M = 1;
    ml::Grow theta, time, Av_thetaMat, time_QUEST;
    // for alpha = 1:1:1000
    for (int alpha = 1; alpha <= 1000; alpha += 1) {
        // sum_theta=0;
        double sum_theta = 0;
        // T=1;
        std::size_t T = 1;
        // del_t=1;
        int del_t = 1;
        // for t=1:del_t:600        -- ORIGINAL QUIRK (Q3): t and T always equal
        for (int t = 1; t <= 600; t += del_t) {
            // %Measurement  %%ECI
            //   Braced lists are evaluated left to right in C++ (guaranteed),
            //   matching MATLAB's left-to-right evaluation of [..;..;..], so the
            //   12 rand draws per step happen in exactly the listing's order.
            // e_r1=Magnetic_Field_ECI(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_r1 = ml::times(Magnetic_Field_ECI.colv(T),
                                 Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001,
                                           (2 * ml::rand() - 1) * 0.001}));
            // r1=Magnetic_Field_ECI(:,T)+e_r1;
            Mat r1 = Magnetic_Field_ECI.colv(T) + e_r1;
            // r1=r1/norm(r1);
            r1 = r1 / ml::norm(r1);
            // e_r2=Sun_Intensity_Satellite(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_r2 = ml::times(Sun_Intensity_Satellite.colv(T),
                                 Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001,
                                           (2 * ml::rand() - 1) * 0.001}));
            // r2=Sun_Intensity_Satellite(:,T)+e_r2;
            Mat r2 = Sun_Intensity_Satellite.colv(T) + e_r2;
            // r2=r2/norm(r2);
            r2 = r2 / ml::norm(r2);
            // %%BODY
            // e_b1=Magnetic_Field_Body(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_b1 = ml::times(Magnetic_Field_Body.colv(T),
                                 Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001,
                                           (2 * ml::rand() - 1) * 0.001}));
            // b1=Magnetic_Field_Body(:,T)+e_b1;
            Mat b1 = Magnetic_Field_Body.colv(T) + e_b1;
            // b1=b1/norm(b1);
            b1 = b1 / ml::norm(b1);
            // e_b2=Sun_Intensity_Body(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
            Mat e_b2 = ml::times(Sun_Intensity_Body.colv(T),
                                 Mat::col({(2 * ml::rand() - 1) * 0.001, (2 * ml::rand() - 1) * 0.001,
                                           (2 * ml::rand() - 1) * 0.001}));
            // b2=Sun_Intensity_Body(:,T)+e_b2;
            Mat b2 = Sun_Intensity_Body.colv(T) + e_b2;
            // b2=b2/norm(b2);
            b2 = b2 / ml::norm(b2);

            // ---------------- QUEST core (same as adcs::Quat_QUEST) ----------
            // B = (a1*b1*r1')+(a2*b2*r2'); %Attitude covariance matrix
            Mat B = (a1 * b1 * ml::t(r1)) + (a2 * b2 * ml::t(r2));
            // I=[1,0,0;0,1,0;0,0,1];
            Mat I(3, 3, {1, 0, 0,
                         0, 1, 0,
                         0, 0, 1});
            // z = [B(2,3)-B(3,2);B(3,1)-B(1,3);B(1,2)-B(2,1)];
            Mat z = Mat::col({B(2, 3) - B(3, 2), B(3, 1) - B(1, 3), B(1, 2) - B(2, 1)});
            // S=B+B';
            Mat S = B + ml::t(B);
            // X=det(S)*inv(S);       (adj S)
            Mat X = ml::det(S) * ml::inv(S);
            // k=trace(X);
            double k = ml::trace(X);
            // mz=z(1)^2+z(2)^2+z(3)^2;
            double mz = std::pow(z(1), 2) + std::pow(z(2), 2) + std::pow(z(3), 2);
            // v2 = k-2*((trace(B))^2)-mz;
            double v2 = k - 2 * (std::pow(ml::trace(B), 2)) - mz;
            // v3 = z'*S*z+det(S);
            double v3 = (ml::t(z) * S * z).scalar() + ml::det(S);
            // v4 = k*(-(trace(B)^2)-mz)+trace(B)^4+(trace(B)^2)*mz+trace(B)*(z'*S*z+det(S))-z'*S*S*z;
            double v4 = k * (-(std::pow(ml::trace(B), 2)) - mz) + std::pow(ml::trace(B), 4) +
                        (std::pow(ml::trace(B), 2)) * mz +
                        ml::trace(B) * ((ml::t(z) * S * z).scalar() + ml::det(S)) - (ml::t(z) * S * S * z).scalar();
            // max=1;                 -- ORIGINAL QUIRK (Q4): shadows builtin max
            double max_ = 1;
            // for i=1:10             -- ORIGINAL QUIRK (Q5): fixed 10 Newton steps
            for (int i = 1; i <= 10; ++i) {
                // f = (max^4)+v2*(max^2)-v3*(max)+v4;
                double f = (std::pow(max_, 4)) + v2 * (std::pow(max_, 2)) - v3 * (max_) + v4;
                // df = 4*(max^3)+2*v2*max-v3;
                double df = 4 * (std::pow(max_, 3)) + 2 * v2 * max_ - v3;
                // max=max-(f/df);
                max_ = max_ - (f / df);
            }
            // rho = max + trace(B);
            double rho = max_ + ml::trace(B);
            // p=det(rho*I-S)*inv(rho*I-S);
            Mat p = ml::det(rho * I - S) * ml::inv(rho * I - S);
            // l=p*z;
            Mat l = p * z;
            // q1 = [l(1);l(2);l(3);det(rho*I-S)];
            Mat q1 = Mat::col({l(1), l(2), l(3), ml::det(rho * I - S)});
            // q = q1/norm(q1);                    %Optimum Quaternion
            Mat q = q1 / ml::norm(q1);
            // A=[q(4)^2+q(1)^2-q(2)^2-q(3)^2, ... ]';   -- attitude_matrix() is
            //   byte-for-byte this formula incl. the trailing transpose.
            Mat A = attitude_matrix(q);
            // Area_b1_est= A*Area(:,1,T);
            Mat Area_b1_est = A * Area.col(1, T);
            // theta(t)=acosd(dot(Area_b1_est,Area_b1)/(norm(Area_b1_est)*norm(Area_b1)));
            theta(t) = ml::acosd(ml::dot(Area_b1_est, Area_b1) / (ml::norm(Area_b1_est) * ml::norm(Area_b1)));

            // time(T)=T;
            time(T) = double(T);
            // if T>10                -- ORIGINAL QUIRK (Q2): skip first 10 samples
            if (T > 10) {
                // sum_theta=sum_theta+(theta(t))^2;
                sum_theta = sum_theta + std::pow(theta(t), 2);
            }
            // T=T+1;
            T = T + 1;
        }
        // av_theta=sqrt(sum_theta/590);
        double av_theta = std::sqrt(sum_theta / 590);
        // Av_thetaMat(M)=av_theta;
        Av_thetaMat(M) = av_theta;
        // time_QUEST(M)=toc ;    -- ORIGINAL QUIRK (Q1): cumulative since the one tic
        time_QUEST(M) = ml::toc();
        // M=M+1;
        M = M + 1;
    }
    // AVG_RMS=sum(Av_thetaMat)/1000;
    double sum_Av = 0;
    for (double v : Av_thetaMat.vec()) sum_Av += v;
    double AVG_RMS = sum_Av / 1000;
    // %plot(time,theta);   -> CSV

    std::vector<double> Mi(Av_thetaMat.size());
    for (std::size_t j = 0; j < Mi.size(); ++j) Mi[j] = double(j + 1);
    ml::write_csv(out_dir + "/theta_last_run.csv", {"time", "theta_deg"}, {&time.vec(), &theta.vec()});
    ml::write_csv(out_dir + "/monte_carlo.csv", {"M", "Av_thetaMat_deg", "time_QUEST_cumulative_s"},
                  {&Mi, &Av_thetaMat.vec(), &time_QUEST.vec()});

    double mn = Av_thetaMat(1), mx = Av_thetaMat(1);
    for (double v : Av_thetaMat.vec()) { mn = std::min(mn, v); mx = std::max(mx, v); }
    std::printf("AVG_RMS            = %.6f deg   (team result: 0.0317 deg)\n", AVG_RMS);
    std::printf("per-run RMS range  = [%.6f, %.6f] deg over %zu runs\n", mn, mx, Av_thetaMat.size());
    std::printf("time_QUEST(end)    = %.4f s total for 1000 x 600 = 600000 QUEST solutions (%.3f us each)\n",
                time_QUEST(1000), 1e6 * time_QUEST(1000) / 600000.0);
    std::printf("time_QUEST(1)      = %.6f s (= one run of 600 steps; later entries are CUMULATIVE -- quirk Q1)\n",
                time_QUEST(1));
    std::printf("CSV written to %s\n", out_dir.c_str());
    return 0;
}
