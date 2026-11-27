# Murrell's MEKF: `apps/murrell_mekf.cpp`

| | |
|---|---|
| Original | `matlab_original/murrell_mekf.m`, a verbatim copy of PDR_Second_Draft_ADCS.pdf, Appendix 8.2 (pp. 54-57) |
| Port | `apps/murrell_mekf.cpp`, line for line, with every MATLAB statement quoted above its C++ |
| Calls | `Quat_QUEST` (reconstructed, `docs/quest.md`) and `attitude_matrix` (`env_dynamics.hpp`) |
| Inputs | the MATLAB workspace (`docs/workspace.md`) |
| Run | `murrell_mekf [out_dir=./out_murrell_mekf] [workspace_csv_dir]` |

## 1. What the filter estimates

The sensors are a rate gyro, a 3-axis magnetometer (TAM) and a sun sensor, sampled at 1 Hz for t = 1..5400 s (about one orbit).

* **Global attitude:** the unit quaternion `q`, scalar-last, inertial to body. It is carried *outside* the filter's linear state.
* **Gyro bias estimate:** `b` [rad/s]. The gyro model is `w = w_true + b_act` (see quirk K7).
* **Filter error state:** `del_x = [del_theta; del_b]`, 6x1.
  * `del_theta`: a small-angle rotation vector [rad], defined by `q_true ≈ dq(del_theta) ⊗ q`.
  * `del_b`: the bias correction [rad/s].
* **Covariance:** `P` (6x6) is the covariance of `del_x`.

## 2. Why a *multiplicative* EKF?

A quaternion has 4 components but only 3 degrees of freedom, because `|q| = 1`. An additive EKF on `q` would carry a singular 4x4 covariance and would break the norm constraint with every update.

The MEKF estimates a 3-component **attitude error** `del_theta` instead, and folds it back into the quaternion by quaternion multiplication. For a small angle this is the first-order form used in the listing:

    q <- q + 0.5 * Xi(q) * del_theta,   then normalise          (lines 104-105)
    Xi(q) = eps_q = [ q4 -q3  q2;  q3  q4 -q1;  -q2  q1  q4;  -q1 -q2 -q3 ]

This keeps the covariance 3x3 for attitude, so it is non-singular. The estimate stays a proper rotation, and the small-angle linearisation is accurate because `del_theta` is reset to zero after every step.

This is the standard MEKF of Lefferts, Markley and Shuster, and Crassidis and Junkins. The PDR's sensor and noise numbers (`sig_u`, `sig_v`, `pq`, `pb`) follow the Crassidis and Junkins example.

## 3. Why Murrell's version (sequential processing)

At each step there are two 3-vector measurements: TAM and sun sensor. The batch EKF would stack them into a 6x1 residual with a 6x6 innovation covariance to invert.

Murrell's version (Murrell 1978, also in Crassidis and Junkins) processes the vectors **one at a time**. After the first update, `P` is updated, and the second vector is processed against the already-corrected state:

    del_x = 0
    for i = 1:2
        H  = [ [A r_i x]  0 ]                  % sensitivity of b_i to del_theta
        K  = P H' (H P H' + R)^-1
        P  = (I - K H) P
        del_x = del_x + K (y_i - h_i - H del_x)   % residual w.r.t. the current del_x
    end

When the measurement noises of the two vectors are uncorrelated, this is algebraically the same as the batch update. It is cheaper for two reasons:

* Only 3x3 innovation covariances are inverted, instead of one 6x6. Processing scalar components one by one would remove matrix inversion entirely.
* The cost grows linearly with the number of sensors, which matters on an OBC.

The PDR's comparison found Murrell's version "computationally more efficient" than the team's "Mission Mode" MEKF, and selected it.

**Quirk K1:** the listing pads `H`, `y`, `h` and `Rk` to 6 rows and 6x6. The bottom three rows of `H` are zero, so `H P H' + Rk = blkdiag(3x3 innovation, Rk(4:6,4:6))`, and the bottom-right block of the "gain" is zero. The numbers are identical to the 3-row version, but a 6x6 system is solved. `ml::mrdivide` does this with LU, like MATLAB's `/`. Most of the cost advantage is lost; the result is unaffected.

## 4. Discrete model

Lines 70-81:

    w   = Ang_Vel_Satellite(:,t) + b_act                        % gyro output
    F   = [ -[w x]  -I ;  0  0 ]                                % error dynamics
    G   = [ -I  0 ;  0  I ]
    Q   = blkdiag(sig_v^2 I, sig_u^2 I)                         % ARW, RRW
    phi = I + F*del_t                                           % 1st-order transition
    P   = phi P phi' + G Q G'

Then the update loop (section 3) and the **reset** (lines 101-107):

    del_theta = del_x(1:3);  del_b = del_x(4:6);
    q = normalise(q + 0.5*eps_q*del_theta);   b = b + del_b;

Then the **quaternion propagation** (lines 113-117), the closed-form solution of `q_dot = 0.5 Omega(w-b) q` for a rate held constant over `del_t`:

    z     = w - b;   psi = sin(0.5|z|dt) z/|z|
    THETA = [ cos(0.5|z|dt) I - [psi x]   psi ;  -psi'   cos(0.5|z|dt) ]
    q     = THETA * q

`THETA = cos(.)I4 + sin(.)/|z| Omega(z)`. It uses the same `Omega` as `env_dynamics.hpp`, so it matches the truth propagation in the workspace generator.

Measurement model: `h_i = A(q) r_i`. To first order, `b_i ≈ A r_i + [A r_i x] del_theta`, which gives `H = [ [b1 x] 0 ]` (the listing reuses the name `b1` for `A r_i`).

### Initial values

| Quantity | Listing | Value | Meaning |
|---|---|---|---|
| `Rk0` | `(0.057/3)^2 * eye(6)` | 3.61e-4 | see K2 |
| `pq` | `3.0462e-6 * I` | rad^2 | (0.1 deg)^2 |
| `pb` | `9.4018e-13 * I` | (rad/s)^2 | (0.2 deg/h)^2 |
| `b` | `0.0072*pi/180*[1;1;1]` | rad/s | "in-run bias stability 0.0072 deg/s" (PDR) |
| `sig_v` | `sqrt(10)*1e-7` | rad/s^0.5 | angle random walk |
| `sig_u` | `sqrt(10)*1e-10` | rad/s^1.5 | rate random walk |
| `q` | `Quat_QUEST(b1_meas,b2_meas,r1,r2)` | | QUEST at `T==1` |

## 5. Measurement simulation and random-number order

Each step draws 13 `rand` values with `ml::rand()`, the bit-exact MATLAB default stream:

* `e_r1`(3), `e_r2`(3), `e_b1`(3), `e_b2`(3): additive noise of `(2*rand-1)*0.001` on the already-normalised vectors, then renormalised;
* then **one** scalar for the bias walk `b_act = b_act + b_act*0.0001*(2*rand-1)`.

## 6. Original quirks preserved

Each is marked `// ORIGINAL QUIRK` in the code.

| # | Quirk |
|---|---|
| K1 | `Rk` is 6x6 although only 3 rows of `H`, `y`, `h` are non-zero. A 6x6 system is solved (`ml::mrdivide`); the numbers equal the 3x3 version |
| K2 | `Rk0 = (0.057/3)^2 = 0.019^2`. 0.019 is the **degree** figure quoted in the PDR ("standard deviation of 0.019 degrees"), used as a dimensionless unit-vector variance. The true simulated noise is uniform ±0.001 per component (std 5.8e-4), so `Rk` is about 1000x too large and the filter trusts the gyro far more than the sensors |
| K3 | Sequential update `del_x = del_x + K*(y-h-H*del_x)`, with `P` updated between the two vectors and `A` not re-linearised between them |
| K4 | `quat_in(:,T)=q` is written inside the measurement loop (twice per step) |
| K5 | `Delta_BIAS(:,t)` is indexed by `t`, not `T` (always equal) |
| K6 | True-bias random walk `b_act + b_act*0.0001*(2*rand-1)`: multiplicative, with **one** rand shared by all three axes. `b` starts **equal** to `b_act`, so the initial bias error is zero |
| K7 | The gyro "measurement" `w = Ang_Vel_Satellite + b_act` has **no white noise**. `sig_v`/`sig_u` only enter `Q` |
| K8 | `phi = eye(6)+F*del_t` is first order, and `Q` is used without a `del_t` factor (irrelevant at `del_t = 1`) |
| K9 | `P` is propagated at the START of each step, including at `T==1` before the first update. `q` is propagated at the END |
| K10 | `THETA` uses `z = w - b` AFTER the bias update. Division by `norm(z)` gives NaN if `z == 0` (kept; it cannot happen with this data) |
| K11 | **Copy-paste bug:** `sigma_3_B2` and `sigma_3_B3` use `std(B1_err1)`. Their `minus` counterparts correctly use `B1_err2` and `B1_err3`, so figures 5 and 6 have asymmetric "3 sigma" bands |
| K12 | `std()` is recomputed over the whole growing history at every step (O(N^2), kept). It is the spread of the per-step **corrections** `del_x`, not a 3-sigma bound from `P` |
| K13 | `RMS_err = sqrt(RMS_theta/5000)`, but `RMS_theta` sums only `T>1000`, which is 4400 samples. The printout also shows the /4400 value for reference |
| K14 | `for M=1:1:1` is a one-pass loop with a separate `alpha` counter for `RMS_err(alpha)`. It is a leftover of a Monte-Carlo loop (`%True_RMS=sum(RMS_err)/100`) |
| K15 | `B1_err*` = `del_b*180/pi` is the per-step bias **correction** in deg/s, not `b - b_act`. The latter survives only as a comment |
| K16 | Unused bookkeeping is kept: `time`, `quat_in`, `quat`, `QUATER`, `ASD`, `DB`, `Area_ESTIMATED`, `r_i`/`b_i_meas`, `Rk0` |
| K17 | The reported attitude error is the angle of single face normals (faces 1, 6, 2 → +x, -z, +y here), measured with the **updated, not yet propagated** `A` against `Area(:,f,T)` |

## 7. Results

From the substitute workspace (`docs/workspace.md`), `-O2`:

    RMS_err (face 1, T>1000, /5000 quirk) = 0.0333933 deg
    max theta1 for T>1000                  = 0.0644 deg
    final theta1/2/3                       = 0.0644 0.0417 0.0492 deg
    final del_theta                        = [3.99e-07, 1.14e-08, -5.25e-07] rad
    final 3*std(Dtheta_roll/pitch/yaw)     = [5.15e-06, 3.45e-06, 4.03e-06] rad   (PDR: [1.4434e-06, 1.3292e-06, 1.2843e-06])
    final 3*std(B1_err1)                   = 9.90e-08 deg/s                       (PDR: 1.0499e-07 deg/s)
    final b     = [1.25886e-4, 1.26025e-4, 1.26559e-4] rad/s
    final b_act = [1.26351e-4, 1.26351e-4, 1.26351e-4] rad/s   (b - b_act ~ 2e-7 .. 5e-7 rad/s)
    runtime ~0.16 s for 5400 steps (most of it the O(N^2) std of K12)

* **Convergence:** `theta1` falls from the QUEST initial error to about 0.001-0.008 deg between 800 s and 2400 s. This matches "converge in about 1500 s" in the PDR.
* **Late drift:** afterwards it slowly grows to about 0.06 deg by 5400 s. The cause is the model mismatch built into the script: the simulated bias walk (K6, about 4e-3 relative after 5400 steps, or 5e-7 rad/s) is about 20x larger than what the filter's `sig_u` allows (sig_u·√5400 ≈ 2.3e-8 rad/s). On top of that, K2 makes the filter trust the gyro.
* **Diagnostic** (scratch build only, not in the repo): with the walk switched off (`0.0001 → 0`), `RMS_err` = 0.0064 deg and `max theta1` (T>1000) = 0.015 deg.
* The `3*std` values are the same order as the PDR's numbers. They are not identical because the data is substitute data.

## 8. Output files

One CSV per MATLAB figure, written to `out_dir`:

| File | Columns | Units |
|---|---|---|
| `fig1_dtheta_roll.csv` | `time, Dtheta_roll, sigma_3_dtheta_r, sigma_3_minus_dtheta_r` | rad |
| `fig2_dtheta_pitch.csv` | `time, Dtheta_pitch, sigma_3_dtheta_p, sigma_3_minus_dtheta_p` | rad |
| `fig3_dtheta_yaw.csv` | `time, Dtheta_yaw, sigma_3_dtheta_y, sigma_3_minus_dtheta_y` | rad |
| `fig4_bias_err1.csv` | `time, B1_err1, sigma_3_B1, sigma_3_minus_B1` | deg/s |
| `fig5_bias_err2.csv` | `time, B1_err2, sigma_3_B2 (= std of B1_err1, K11), sigma_3_minus_B2` | deg/s |
| `fig6_bias_err3.csv` | `time, B1_err3, sigma_3_B3 (= std of B1_err1, K11), sigma_3_minus_B3` | deg/s |
| `theta.csv` | `t, theta1 (face 1), theta2 (face 6), theta3 (face 2)` | deg |
| `estimate.csv` (extra) | `time, QUATER(1..4), Delta_BIAS(1..3)` | |
