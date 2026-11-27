# Detumbling simulation, w × B law (`apps/detumbling_wxB.cpp`)

**Source:** `matlab_original/detumbling_wxB.m`, a verbatim transcription of
PDR_Second_Draft_ADCS.pdf, Appendix 8.3 (pp. 57-61). The port follows it **line for line**: the
same constants, statement order, 1-based indexing and variable names, with the MATLAB
line quoted above each C++ statement. Nothing was tuned, fixed or cleaned up.
Every oddity is kept and marked `// ORIGINAL QUIRK:` in the source. All of them are listed below.

Helpers it calls (`decyear`, `position_eci`, `Lat_Long`, `wrldmagm`, `ecef2eci`, `sig`,
`Satellite_Rotation`, `Quaternion_Dynamics`) are documented in `docs/env_dynamics.md`.

## Build / run

```sh
cmake -S . -B build && cmake --build build --target detumbling_wxB
./build/detumbling_wxB [outdir=./out_detumbling_wxB] [stride=1]
# or directly
g++ -std=c++17 -O2 -Wall -Wextra -Iinclude -DADCS1_DATA_DIR="\"$PWD/data\"" src/env/*.cpp apps/detumbling_wxB.cpp -o det
```

`stride` writes only every n-th column to the CSVs. The full run gives about 266k rows per file, roughly 170 MB in total.

Outputs (CSV; the original listing has no plot commands, so these are the workspace arrays one would plot):
`time.csv` (count, T), `Ang_vel.csv`, `q.csv`, `m.csv`, `I.csv`, `power.csv` (mW), `L.csv`,
`B_body.csv` (T), `lat_long.csv` (deg). Column j of a MATLAB array corresponds to t = (j−1)·T_samp.

## What the script does, and why

### Why detumbling, and why w × B

After deployment from the P-POD the CubeSat tumbles. The PDR budgets for more than 3 rev/min, and the
initial condition is w₀ = (−0.2, 0.25, 0.2) rad/s, |w₀| = 0.3775 rad/s. Payload operations and the
reaction-wheel pointing mode cannot start until the rates have been damped. The only actuators that can
remove angular momentum from the spacecraft without fuel are the **magnetorquers**. They produce
`L = m × B`, a torque that is always perpendicular to the local geomagnetic field B.

The classic **B-dot** law `m = −k Ḃ` uses only the magnetometer. The **modified B-dot or "w × B"** law
(PDR §5.1.2) also uses the gyro rate:

  m = (k / |B|) · (w × b), with b = B/|B|.

The resulting torque is `L = (k/|B|)(w × b) × B = −k (I − b bᵀ) w`. This is
`−k w⊥`: pure damping of the rate component perpendicular to B, so rotational kinetic energy decreases
monotonically (`dE/dt = wᵀL = −k|w⊥|² ≤ 0`). Since B rotates with the orbit, roughly twice per orbit for a
polar orbit, every rate component is eventually damped.
Global asymptotic stability is shown by Avanzini & Giulietti, "Magnetic detumbling of a rigid
spacecraft", J. Guidance, Control, and Dynamics 35(4), 2012 (PDR reference [5]).

### Gain (line 74)

```matlab
k = (4*pi*Jmin*(1+sin(i-(11.5*pi/180))))/Torb ;
```

This is the Avanzini & Giulietti optimal gain `k = (4π/T_orb)(1 + sin ξ_m) J_min`. Here ξ_m is the inclination
of the orbit relative to the **geomagnetic** equator, approximated as i − 11.5° (11.5° is the tilt of the
geomagnetic dipole). J_min = 647e-5 kg m² is the smallest principal inertia. If the gain is too high,
w⊥ dies quickly but the satellite ends up spinning about B, which is then slow to damp. If it is too low,
everything is slow. With a = 6978 km, `Torb = 2π√(a³/GM) = 5801.15 s`, which gives
**k = 2.8001228e-05 kg m²/s**.
(The PDR text, p. 34, quotes k = 4.327e-6. That is 6.47 times smaller than what this line evaluates to;
6.47 = J_min/1e-3, so the text value looks like the formula evaluated with J_min = 1e-3. The code value is used.)

### Magnetorquer model (lines 52-72, 188-218)

* Two **torque rods** (x and z axes): N_Rod = 8700 turns, core radius 2 mm, relative permeability
  μr = 75000, demagnetising factor N_d = 0.0056. The effective core gain is
  `C = 1 + (μr − 1)/(1 + N_d(μr − 1)) = 179.147`, so the dipole per ampere is
  `KR = π r² N_Rod C = 19.5857 A m²/A`.
* One **air coil** (y axis): N_Coil = 500, area 0.007396 m², so `KC = N A = 3.698 A m²/A`.
* Saturation: |m_x|, |m_z| ≤ mr_max = 0.3317726767 A m², and |m_y| ≤ mc_max = 0.3240680923 A m².
* Current `I = [m_x/KR; m_y/KC; m_z/KR]` and power `P = |I|·5000` mW (5 V supply, A → mW).
  power_Max = (72.5, 481, 72.5) mW is defined but never used. It is inconsistent with mr_max: saturating a
  rod draws mr_max/KR·5000 = 84.7 mW > 72.5 mW. The coil limit, mc_max/KC·5000 = 438.2 mW, is below its 481 mW budget.

### Magnetometer sampling counter (lines 164-174)

`count` counts control steps (T_samp = 0.014 s, which the PDR says was chosen from the torquer
discharge time). `count_mag` counts magnetometer samples. A new field sample `B_body_m` and rate sample
`Ang_vel_m` are taken whenever `mod(count−1, T_mag(1)) == 0`, i.e. every 7 steps (0.098 s), at
count = 1, 8, 15, … The dipole between samples is computed from the **held** sample
(`B_body_m(:,count_mag)`, `Ang_vel_m(:,count_mag)`). The torque, however, uses the **true**
field at every step, `L = m × B_body(:,count)`.

**What `count_mag > 1` does exactly:** count_mag becomes 1 at count = 1 and 2 at count = 8, and never
decreases. So for count = 1…7 the satellite spins **torque-free** (the else-branch, `L = [0;0;0]`). From
count = 8 onward the controller runs at **every** step, using the latest held sample. Apart from
that first 0.098 s there is no "torquers off while the magnetometer measures" interval. The line that
was presumably meant to do that zeroes the wrong column (quirk Q2).

### Environment chain (lines 124-162)

decyear → mean anomaly `ma = n T` → `position_eci` → geocentric `Lat_Long` → `wrldmagm` (NED, nT) →
`ecef2eci(T)·B·1e-9` (T, "ECI") → body frame via the quaternion product of lines 146-160.

### Stop criterion (lines 104-120)

`for T = 0 : T_samp : 11600` covers about 2 orbits. Each pass first tests the **latest** rate column
`Ang_vel(:,count+1)`, before count is incremented. It increments `T_fin` if all three |w_i| ≤ 0.01 rad/s
and resets it to 0 otherwise. When `T_fin >= T_stop(2) = 714`, i.e. the rates have stayed below
0.01 rad/s for 714 consecutive checks (≈ 10 s), the loop **breaks** before doing any work in that pass.
`T_stop(1) = 200` is unused.

**Loop indices:** MATLAB builds the colon vector up front. The port iterates kk = 0 … floor(11600/0.014 + few ulp)
= 0 … 828571, with T = kk·0.014 computed from the start rather than accumulated. (Strictly, MATLAB's colon
computes the second half of the vector backwards from its last element, a + n·d. This differs from kk·d by at most
an ulp of T, about 5e-13 s, which is irrelevant here.)

## ORIGINAL QUIRKS preserved

| # | Line(s) | Quirk | Effect in this run |
|---|---|---|---|
| Q1 | 196, 202 | Saturation of axes 2 and 3 uses `sig(m(1,count))`, the sign of the **x** dipole, instead of each axis's own sign. | Would flip torque on y/z when they saturate. **Never triggers here**: max |m| stays below the limits; max powers are 82.3 / 378.7 / 79.6 mW, against 84.7 / 438.2 / 84.7 mW at saturation. |
| Q2 | 206-210 | `m(:,count_mag) = zeros(3,1)` zeroes column **count_mag**, not count. The applied dipole m(:,count) is untouched; an **old history column** is wiped instead. | Dynamics unaffected. In the stored history, columns 2…count_mag_final (2…38029, the first ~1/7 of `m.csv`) are zero even where the controller was on. I, power and L were computed before the wipe, so they are not affected. |
| Q3 | 172 vs 178 | `b(:,count_mag) = B_body(:,count_mag)/norm(...)` writes into `b` in the **count_mag** index space, using an **old** B_body column; `b(:,count)` is written in the count index space. | `b(:,count−1)` read by `b_dot` can be such an overwritten column, or a zero column (at count = 8). Affects only the unused b_dot. |
| Q4 | 180, 184 | `b_dot` is computed but **unused**. The B-dot law line is commented out. | None (stored only). |
| Q5 | 228 | In the torque-free branch, `[Ang_vel(:,count+1),w_dot] = ...` **replaces the whole variable** w_dot with a 3×1 vector, wiping its history. At count = 8, `w_dot(:,8) = ...` regrows it to 3×8: column 1 holds the count-7 value and columns 2-7 are zero. | Modelled exactly (w_dot is reset to a fresh 1-column GrowCols). No effect on dynamics: only the current derivative is ever used. |
| Q6 | 134, 138 | `wrldmagm` returns **North-East-Down** components, but the comment says ECEF and the vector is rotated with `ecef2eci` **as if** it were ECEF. | Physically wrong field direction in ECI/body. This matters for the dynamics and is the original's model, kept on purpose. |
| Q7 | 132→134 | The geocentric latitude from `Lat_Long` is passed where `wrldmagm` expects geodetic latitude, and `Altitude = 600000` is held constant (height above the ellipsoid ≠ r − R_Earth away from the equator). | Field error of order 0.1 %. |
| Q8 | 48 | `mu = sqrt(a^3/(G*Mass_Earth))` is **not** the gravitational parameter but 1/n (s/rad). `Torb = 2*pi*mu` is the period, and `n = 2*pi/Torb` (recomputed every pass, line 126) equals 1/mu. | None. |
| Q9 | 43 | `v = 0` (true anomaly) is never used; `position_eci` gets the mean anomaly. | None. |
| Q10 | 76, 84, 86, 88 | `B=zeros(3:1)`, `R_Sat=zeros(3:1)`, `M=zeros(3:1)` (twice). `3:1` is an **empty** range, so these produce 0×0 `[]`; they are no-ops. M is never used. | None. |
| Q11 | 52 | `I=zeros(3,1)` (commented "Parameters for Magnetorquers") is reused as the **current history** `I(:,count)`. | Columns 1-7 of I are zero. |
| Q12 | 19, 27, 29-31, 100 | `R_Earth`, `m_Max`, `power_Max`, `I_Max` and `T_stop(1)` are defined but unused. `m = min(m,m_Max)` is commented out. | None. |
| Q13 | 146-160 | The body field is computed with a hand-written quaternion sandwich. With the project's convention (`A(q)` inertial→body, `q̇ = ½Ω(w)q`, as in QUEST/MEKF and `Quaternion_Dynamics`), it evaluates to **`[A(q)ᵀ·B_eci; 0]`**, not `A(q)·B_eci` (checked numerically). Either the original had this inconsistency, or the lost `Quaternion_Dynamics` used the opposite convention; that cannot be decided from the listing. The port keeps lines 146-160 verbatim and the contract's kinematics. | It changes the dynamics (see the sensitivity runs below). Also note the confusing names: `q0..q3` are elements 1..4 of `q_compl`, so `q3` is the scalar part. |

## Results vs PDR

Run: `./build/detumbling_wxB` (real WMM2015 coefficients, stride 1, about 2.4 s).

| Quantity | C++ port | PDR (§5.1.6, p. 35) |
|---|---|---|
| iterations (`count`) at break | **266 197** | "under 50,000 iterations (i.e. about two orbit period)" |
| first time all |w_i| ≤ 0.01 rad/s | column 265 485, t = **3716.8 s** (≈ 0.64 orbit); never above again | — |
| loop T at break | 3726.758 s | — |
| final `Ang_vel(:,count+1)` [rad/s] | **(0.0099090489, −0.0017578319, −0.0046841170)** | (−0.0019976663, −0.0000204341, 0.0003577060) |
| max power x / y / z [mW] | 82.32 / 378.72 / 79.55 | "well below the maximum possible magnetic moment" |
| count_mag at end | 38 029 | — |

**The port does not reproduce the PDR numbers. Nothing was tuned to match them.** Observations:

* The PDR's own statement is internally inconsistent with this listing. With T_samp = 0.014 s,
  50 000 iterations is 700 s, not "about two orbit periods" (2·T_orb = 11 602 s, which would need
  T_samp ≈ 0.232 s). The PDR also describes a low-pass-filtered, noisy magnetometer (filter coefficient
  0.863) that does not appear in this listing, and a gain of 4.327e-6 rather than the 2.80e-5 the listing
  computes. The listing is therefore very probably not the exact code that produced the PDR figure.
* The PDR's final state is well inside the 0.01 rad/s box on all axes. With this listing's break rule
  (stop after only 10 s below 0.01), the exit state necessarily sits close to the 0.01 boundary on at least
  one axis, as the port's does (w_x = 0.0099). The PDR also says the rate "continued to have a decreasing trend after that and
  approached almost zero", i.e. their run went on past the threshold.
* The order of magnitude is consistent with the physics of this gain. The damping rate of w⊥ is about
  k/J ≈ 2.8e-5/0.022 ≈ 1.3e-3 s⁻¹ for the large axes, times roughly 2/3 for the average fraction of w perpendicular to B.
  That gives τ ≈ 1200 s, and ln(0.25/0.01) ≈ 3.2 time constants ≈ 3800 s. The port detumbles in 3717 s.
* Sensitivity, scratch builds only (the shipped app is unchanged):
  (a) with lines 146-160 replaced by `A(q)·B_eci` (see Q13), the break comes at 438 677 iterations (≈ 6131 s);
  (b) with the commented-out alternatives `T_samp = 0.05` and `T_mag = [2;20]`, it comes at 89 844 iterations (≈ 4457 s).
  Neither is below 50 000.
* The reconstructed helpers (`docs/env_dynamics.md`) are a further source of difference.
  This applies especially to the lost `Quaternion_Dynamics` and `Satellite_Rotation` integrators and conventions, and to `Lat_Long`'s θ₀ convention.
