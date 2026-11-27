# PDR Chapter 5 Attitude Control Laws (`control_pdr`)

> **RECONSTRUCTED FROM PDR EQUATIONS - no MATLAB source listing in the library.**
>
> All algorithms in `include/adcs/control_pdr.hpp`, `src/control/control_pdr.cpp`, `apps/pointing_regulation_pdr.cpp`, and `tests/test_control_pdr.cpp` were reconstructed directly from the equations and parameter tables in `General/I - Start Here/PDR_Second_Draft_ADCS.pdf`, Chapter 5 (Sections 5.1.2, 5.1.4, 5.1.5, 5.1.6, 5.2.1.1, 5.2.1.2, and 5.3, pp. 30–43). The PDR notes these laws were implemented and tested in MATLAB, but no `.m` listings for them exist in the library.

## Role in the CubeSat ADCS

Chapter 5 of Team Anant's PDR defines the three control regimes spanning the mission lifecycle:

1. **Detumbling (Magnetometer Low-Pass Filter + B-dot law, Sections 5.1.2–5.1.6)**: Immediately after P-POD deployment, high tumble rates (`~0.1–0.38 rad/s`) must be damped using magnetorquers. Because noisy magnetometer readings are differentiated to form $\dot{B}$, a first-order discrete low-pass filter smooths the measurements first.
2. **3-Axis Pointing Regulation (Sections 5.2.1.1 & 5.2.1.2)**: Once detumbled, three orthogonal reaction wheels slew the CubeSat from arbitrary orientation and residual angular rate to a target quaternion $q_{\text{desired}}$ with zero body rate, staying within hardware torque (`0.1 mN m`) and momentum (`3 mN m s`) limits.
3. **Reaction Wheel Desaturation (Section 5.3)**: Secular disturbance torques accumulate angular momentum $h$ in the reaction wheels. Magnetorquers react against the geomagnetic field $B$ to dump excess wheel momentum before saturation occurs.

## Conventions and Units

- **SI units throughout**: seconds (`s`), radians (`rad`), `rad/s`, `kg m^2`, `N m`, `N m s`, `A m^2`, Tesla (`T`).
- **Quaternions**: **scalar-last** $q = [q_1, q_2, q_3, q_4]^T$ ($q_4$ scalar), matching `include/adcs/env_dynamics.hpp` and Markley & Crassidis (2014) (PDR Reference [4]).
- **Quaternion multiplication (Markley & Crassidis convention)**:
  $$p \otimes q = \begin{bmatrix} p_4 \mathbf{q}_{1:3} + q_4 \mathbf{p}_{1:3} - \mathbf{p}_{1:3} \times \mathbf{q}_{1:3} \\ p_4 q_4 - \mathbf{p}_{1:3} \cdot \mathbf{q}_{1:3} \end{bmatrix}$$
  Verified to satisfy $A(p \otimes q) = A(p) A(q)$ with `adcs::attitude_matrix()` in `env_dynamics.hpp`.
- **Error quaternion**:
  $$\delta q = q \otimes q_{\text{desired}}^{-1}, \qquad q_{\text{desired}}^{-1} = \frac{[-q_{d,1},\; -q_{d,2},\; -q_{d,3},\; q_{d,4}]^T}{\|q_{\text{desired}}\|^2}$$
  so $A(\delta q) = A(q) A(q_{\text{desired}})^T$.
- **Pointing error angle [deg]**: $\theta = 2 \operatorname{acosd}(\min(1, |\delta q_4|)) \in [0^\circ, 180^\circ]$.
- **`sign()` convention**: MATLAB semantics via `adcs::ml::sign(x)`, where `sign(0) == 0`.

## Reconstructed Equations and Functions

### 1. Magnetometer Low-Pass Filter & B-dot Control (PDR Sections 5.1.2, 5.1.4, 5.1.5)

- **Discrete first-order LPF** (`magnetometer_lpf_step`, stateful wrapper `MagnetometerLPF`):
  $$\hat{B}_k = a_1 \hat{B}_{k-1} + a_2 B_k, \qquad a_2 = 1 - a_1$$
  Default $a_1 = 0.863$ (`PDR_LPF_A1_MEAN`, mean of PDR Section 5.1.5 table, p. 32, across 0.5%–4% magnetometer error).
- **Backward finite-difference $\dot{B}$** (`bdot_finite_diff`):
  $$\dot{B}_k = \frac{\hat{B}_k - \hat{B}_{k-1}}{t_{\text{samp}}}$$
- **B-dot dipole command** (`bdot_control_law`):
  $$m = -k \cdot \dot{B}$$
  (`PDR_BDOT_GAIN_K = 4.327e-6` is provided as a named constant from PDR Section 5.1.6, p. 34.)

### 2. Linear & Non-Linear Proportional Pointing Regulators (PDR Sections 5.2.1.1 & 5.2.1.2)

- **Linear proportional regulator** (`linear_proportional_control`, PDR p. 36):
  $$\tau = -k_p \operatorname{sign}(\delta q_4) \delta q_{1:3} - k_d \omega, \qquad k_p = 0.00003,\; k_d = 0.00076$$
- **Non-linear proportional regulator** (`nonlinear_proportional_control`, PDR p. 39):
  $$\tau = -k_p \operatorname{sign}(\delta q_4) \delta q_{1:3} - k_d (1 + \delta q_{1:3}^T \delta q_{1:3}) \omega, \qquad k_p = 0.00004,\; k_d = 0.0009$$
- **Reaction wheel torque saturation** (`clip_rw_torque`): clips each axis of $\tau$ to $\pm 0.1\text{ mN m} = \pm 10^{-4}\text{ N m}$.

### 3. Reaction Wheel Desaturation Controller (PDR Section 5.3, pp. 42–43)

Given wheel angular momentum $h$ [N m s], body-frame magnetic field $B$ [T], unit vector $b = B / \|B\|$, and scalar gain $k$:

- **Magnetorquer dipole moment** (`rw_desaturation_moment`):
  $$m = \frac{k}{\|B\|} (h \times b)$$
- **Resulting magnetic desaturation torque** (`rw_desaturation_torque`):
  $$L = -k (I_3 - b b^T) h$$
  Algebraically identical to $m \times B$, always perpendicular to $b$ ($b^T L = 0$), and dissipative ($h^T L \le 0$). Both functions return `[0; 0; 0]` safely if $\|B\| = 0$.

## Reconstruction Assumptions & Sign Conventions (`pointing_regulation_pdr`)

Because no MATLAB script exists for Section 5.2.1, the following assumptions were made and are explicitly documented:

1. **Torque sign convention**: Both PDR regulation formulas carry negative feedback signs ($\tau = -k_p \operatorname{sign}(\delta q_4)\delta q_{1:3} - k_d \omega$). For closed-loop stability, $\tau$ MUST be the torque **exerted by the reaction wheels on the spacecraft body** ($L_{\text{body}} = +\tau_{\text{cmd}}$). By Newton's third law, the wheel angular momentum evolves as:
   $$\dot{h} = -\tau_{\text{cmd}} \quad \Longrightarrow \quad h_{k+1} = h_k - \tau_{\text{cmd}} \cdot dt$$
   *(Using $L_{\text{body}} = -\tau_{\text{cmd}}$ directly with the PDR's minus-signed formula would invert feedback into unstable positive feedback. Equivalently, if wheel motor torque is defined as $\tau_{\text{wheel}} = -\tau$, then $L_{\text{body}} = -\tau_{\text{wheel}}$ and $\dot{h} = +\tau_{\text{wheel}}$.)*
2. **Rigid-body propagation without $-\omega \times h$**: The app propagates body rate and attitude using the shared `Satellite_Rotation(w, J, tau_cmd, dt)` and `Quaternion_Dynamics(q, w, w_dot, dt)` from `env_dynamics.hpp` with `J = pdr_inertia_J()` (from Appendix 8.3: `[2190, -4.324, -1.884; -4.324, 647, 3.476; -1.884, 3.476, 2227] * 1e-5 kg m^2`). Because `Satellite_Rotation` takes `(w, J, L, dt)` with no wheel-momentum input `h`, the gyroscopic wheel coupling term $-\omega \times h$ is omitted (which also matches the PDR's reported sub-6-minute settling and sub-0.01° disturbance-free convergence; adding $-\omega \times h$ without feedforward cancellation leaves ~12.3° / 6.5° residual precession at 600 s).
3. **Disturbance-free test case**: The PDR mentions *"worst-case disturbance torques"* without specifying their vector magnitude or time profile, so external disturbance torque is set to zero (`0 N m`) and gains are left untouched at the exact PDR values.
4. **95% momentum culmination guard**: Per PDR pp. 36 & 39 (*"culminating before 95% of the limit value is reached by any parameter"*), the simulation halts early and reports the stop time if any wheel's $|h_i|$ reaches $0.95 \times 3\text{ mN m s} = 2.85\text{ mN m s}$.
5. **Step 0 (`dq4 == 0`) behavior**: At $t = 0$, $q_0 = [1, 0, 0, 0]^T$ and $q_{\text{desired}} = [0, 0, 0, 1]^T$, so $\delta q_4 = 0$ and MATLAB `sign(0) == 0` disables the proportional term on step 0 only; rate damping acts immediately and drives $\delta q_4 < 0$ on step 1, after which $\operatorname{sign}(\delta q_4) = -1$ selects the shortest slew path to $[0, 0, 0, -1]^T \equiv q_{\text{desired}}$.

## Usage and Verification Results

```bash
./pointing_regulation_pdr [out_dir]
```

Default `out_dir` is `./out_pointing_regulation_pdr`. Writes:

- `pointing_regulation_linear.csv`
- `pointing_regulation_nonlinear.csv`

Columns: `time_s, wx_rad_s, wy_rad_s, wz_rad_s, q1, q2, q3, q4, pointing_error_deg, hx_Nms, hy_Nms, hz_Nms`.

Observed results (`dt = 0.1 s`, `T = 600 s`, disturbance-free, neither controller hits the 95% momentum limit):

| Controller | Final Error @ 600 s (disturbance-free) | Peak Wheel Momentum `max\|h\|` | PDR Reported @ 600 s (with disturbance) |
| --- | --- | --- | --- |
| Linear (`kp=3e-5, kd=7.6e-4`) | `0.003546 deg` | `1.344711 mN m s` (44.8% of limit) | `0.05 deg` |
| Non-linear (`kp=4e-5, kd=9e-4`) | `0.000456 deg` | `1.211332 mN m s` (40.4% of limit) | `0.02 deg` |
