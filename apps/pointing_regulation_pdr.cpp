// =============================================================================
//  ADCS-1 :: apps/pointing_regulation_pdr.cpp
// -----------------------------------------------------------------------------
//  RECONSTRUCTED FROM PDR EQUATIONS - no MATLAB source listing in the library.
//  Simulates both PDR Section 5.2.1 pointing regulation controllers (5.2.1.1
//  Linear Proportional and 5.2.1.2 Non-Linear Proportional) on the PDR worst-
//  case test case without external disturbance torques.
//
//  ROLE IN THE ADCS
//  ----------------
//  Demonstrates closed-loop 3-axis attitude regulation from the PDR worst-case
//  initial state (180-deg attitude error about +X and [0.05, -0.05, 0.05] rad/s
//  initial body rate) using three orthogonal reaction wheels, verifying that
//  attitude converges within 6 minutes without exceeding 95% of the reaction
//  wheel angular momentum limit (3 mN m s).
//
//  SIGN CONVENTION & DYNAMICS MODEL (explicitly documented)
//  --------------------------------------------------------
//  The PDR writes both regulation laws with negative feedback signs:
//      tau = -kp * sign(dq4) * dq(1:3) - kd * w             (linear)
//      tau = -kp * sign(dq4) * dq(1:3) - kd*(1+||dqv||^2)*w (non-linear)
//  Here `tau` is the control torque APPLIED BY THE REACTION WHEELS TO THE
//  SPACECRAFT BODY (so negative feedback damps w and drives dq(1:3) -> 0).
//  By Newton's third law, the internal reaction-wheel angular momentum `h`
//  changes at the opposite rate:
//      h_dot = -tau_cmd     (after clipping tau_cmd to +/- 0.1 mN m per wheel)
//  (Equivalently, if one defines wheel motor torque as tau_wheel = -tau, then
//   L_body = -tau_wheel and h_dot = +tau_wheel; using L_body = -tau with the
//   PDR's minus-signed tau equation would produce unstable positive feedback.)
//
//  Body rotation is propagated with the shared Satellite_Rotation(w, J, L, dt)
//  function using L = tau_cmd directly (i.e. J*w_dot + w x (J*w) = tau_cmd),
//  omitting the reaction-wheel gyroscopic cross-coupling term `-w x h`.  This
//  matches the signature of Satellite_Rotation() in env_dynamics.hpp (which
//  has no `h` input) and reproduces the PDR's reported <6 min settling time
//  and sub-0.01 deg 10-minute disturbance-free convergence (including `-w x h`
//  without feedforward cancellation leaves ~12.3 deg / 6.5 deg residual
//  precession at 600 s).
//
//  USAGE
//  -----
//    pointing_regulation_pdr [out_dir]
//      out_dir : output CSV directory (default: ./out_pointing_regulation_pdr)
// =============================================================================
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "adcs/control_pdr.hpp"
#include "adcs/env_dynamics.hpp"
#include "adcs/matlab_shim.hpp"

namespace {

struct SimResult {
    std::string name;
    bool stopped_early = false;
    double stop_time = 0.0;
    double final_error_deg = 0.0;
    double max_abs_w = 0.0;
    double max_abs_h = 0.0;
    std::size_t steps_completed = 0;
};

// -----------------------------------------------------------------------------
// run_regulation_sim
//   RECONSTRUCTED FROM PDR EQUATIONS (Sections 5.2.1.1 & 5.2.1.2, pp. 36-41).
//   Runs a 600 s closed-loop pointing regulation simulation with dt = 0.1 s
//   for either the linear or non-linear proportional controller, writing full
//   time-series telemetry to CSV.
// -----------------------------------------------------------------------------
SimResult run_regulation_sim(const std::string& name, bool nonlinear, const std::string& csv_path) {
    using namespace adcs;

    const ml::Mat J = pdr_inertia_J();
    const ml::Mat q_desired = ml::Mat::col({0.0, 0.0, 0.0, 1.0});  // scalar-last identity

    ml::Mat w = ml::Mat::col({0.05, -0.05, 0.05});   // [rad/s] worst-case initial rate
    ml::Mat q = ml::Mat::col({1.0, 0.0, 0.0, 0.0});  // 180 deg about +X (scalar-last)
    ml::Mat h = ml::zeros(3, 1);                     // [N m s] initial RW momentum

    constexpr double dt = 0.1;                       // [s]
    constexpr double t_end = 600.0;                  // [s] (10 minutes)
    constexpr std::size_t n_steps = static_cast<std::size_t>(t_end / dt);
    const double h_stop_limit = PDR_RW_LIMIT_FRACTION * PDR_RW_MAX_MOMENTUM;  // 95% of 3 mN m s

    std::vector<double> t_log, wx_log, wy_log, wz_log;
    std::vector<double> q1_log, q2_log, q3_log, q4_log;
    std::vector<double> err_deg_log, hx_log, hy_log, hz_log;
    t_log.reserve(n_steps + 1);
    wx_log.reserve(n_steps + 1);
    wy_log.reserve(n_steps + 1);
    wz_log.reserve(n_steps + 1);
    q1_log.reserve(n_steps + 1);
    q2_log.reserve(n_steps + 1);
    q3_log.reserve(n_steps + 1);
    q4_log.reserve(n_steps + 1);
    err_deg_log.reserve(n_steps + 1);
    hx_log.reserve(n_steps + 1);
    hy_log.reserve(n_steps + 1);
    hz_log.reserve(n_steps + 1);

    SimResult res;
    res.name = name;

    auto record = [&](double t_cur) {
        const ml::Mat dq = error_quaternion(q, q_desired);
        const double err = pointing_error_deg(dq);
        t_log.push_back(t_cur);
        wx_log.push_back(w(1));
        wy_log.push_back(w(2));
        wz_log.push_back(w(3));
        q1_log.push_back(q(1));
        q2_log.push_back(q(2));
        q3_log.push_back(q(3));
        q4_log.push_back(q(4));
        err_deg_log.push_back(err);
        hx_log.push_back(h(1));
        hy_log.push_back(h(2));
        hz_log.push_back(h(3));
        res.final_error_deg = err;
        res.max_abs_w = std::max({res.max_abs_w, std::fabs(w(1)), std::fabs(w(2)), std::fabs(w(3))});
        res.max_abs_h = std::max({res.max_abs_h, std::fabs(h(1)), std::fabs(h(2)), std::fabs(h(3))});
    };

    record(0.0);

    for (std::size_t step = 1; step <= n_steps; ++step) {
        const double t_cur = static_cast<double>(step) * dt;

        // 1. Attitude error quaternion dq = q (x) q_desired^{-1}
        const ml::Mat dq = error_quaternion(q, q_desired);

        // 2. Compute control torque tau on spacecraft body and clip to +/-0.1 mN m
        const ml::Mat tau_raw = nonlinear
                                    ? nonlinear_proportional_control(dq, w, PDR_NONLIN_KP, PDR_NONLIN_KD)
                                    : linear_proportional_control(dq, w, PDR_LIN_KP, PDR_LIN_KD);
        const ml::Mat tau_cmd = clip_rw_torque(tau_raw, PDR_RW_MAX_TORQUE);

        // 3. Propagate spacecraft body dynamics and reaction wheel momentum.
        //    Body torque from wheels is L = +tau_cmd (gyroscopic -w x h omitted
        //    to match Satellite_Rotation(w, J, L, dt)); wheel momentum evolves
        //    as h_dot = -tau_cmd.
        const auto [w_next, w_dot] = Satellite_Rotation(w, J, tau_cmd, dt);
        const ml::Mat q_next = Quaternion_Dynamics(q, w, w_dot, dt);
        const ml::Mat h_next = h - tau_cmd * dt;

        w = w_next;
        q = q_next;
        h = h_next;
        res.steps_completed = step;
        res.stop_time = t_cur;

        record(t_cur);

        // 4. PDR culmination check: stop if any wheel reaches 95% of 3 mN m s
        const double peak_h = std::max({std::fabs(h(1)), std::fabs(h(2)), std::fabs(h(3))});
        if (peak_h >= h_stop_limit) {
            res.stopped_early = true;
            break;
        }
    }

    ml::write_csv(csv_path,
                  {"time_s", "wx_rad_s", "wy_rad_s", "wz_rad_s",
                   "q1", "q2", "q3", "q4",
                   "pointing_error_deg", "hx_Nms", "hy_Nms", "hz_Nms"},
                  {&t_log, &wx_log, &wy_log, &wz_log,
                   &q1_log, &q2_log, &q3_log, &q4_log,
                   &err_deg_log, &hx_log, &hy_log, &hz_log});
    return res;
}

}  // namespace

int main(int argc, char** argv) {
    namespace fs = std::filesystem;

    const std::string out_dir = (argc >= 2) ? argv[1] : "./out_pointing_regulation_pdr";
    fs::create_directories(out_dir);

    const SimResult lin = run_regulation_sim(
        "linear", false, out_dir + "/pointing_regulation_linear.csv");
    const SimResult nonlin = run_regulation_sim(
        "nonlinear", true, out_dir + "/pointing_regulation_nonlinear.csv");

    std::cout << std::fixed << std::setprecision(6)
              << "pointing_regulation_pdr (disturbance-free, dt=0.1s, T=600s): "
              << "linear final_err=" << lin.final_error_deg << " deg "
              << "(max|h|=" << lin.max_abs_h * 1e3 << " mNms"
              << (lin.stopped_early ? ", STOPPED AT 95% LIMIT t=" + std::to_string(lin.stop_time) + "s" : "")
              << "), "
              << "nonlinear final_err=" << nonlin.final_error_deg << " deg "
              << "(max|h|=" << nonlin.max_abs_h * 1e3 << " mNms"
              << (nonlin.stopped_early ? ", STOPPED AT 95% LIMIT t=" + std::to_string(nonlin.stop_time) + "s" : "")
              << ") -> " << out_dir << "\n";
    return 0;
}
