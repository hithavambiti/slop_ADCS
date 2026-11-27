# Environment & dynamics helpers (`env_dynamics`)

Files: `include/adcs/env_dynamics.hpp` (contract), `src/env/attitude.cpp`,
`src/env/time_orbit.cpp`, `src/env/wrldmagm.cpp`, `src/env/dynamics.cpp`,
`data/WMM2015.COF`, `tests/test_env_dynamics.cpp`.

The PDR detumbling listing (`matlab_original/detumbling_wxB.m`, PDR Appendix 8.3)
calls ten helpers whose source code is **not** in the library:

| Helper | Called from (detumbling_wxB.m) | Origin | Status in ADCS-1 |
|---|---|---|---|
| `attitude_matrix` | (QUEST / MEKF listings: the `A = [...]'` expression) | PDR formula | ported verbatim |
| `Omega` | line 156 pattern, MEKF `THETA` | PDR formula | ported from the pattern |
| `decyear` | line 124 | MATLAB Aerospace Toolbox built-in | re-implemented to MATLAB's definition |
| `position_eci` | line 130 | team-written, lost | **RECONSTRUCTED** |
| `Lat_Long` | line 132 | team-written, lost | **RECONSTRUCTED** |
| `wrldmagm` | line 134 | MATLAB Aerospace Toolbox built-in | re-implemented (real WMM2015, official NOAA coefficients) |
| `ecef2eci` | line 136 | team-written, lost (not the toolbox function, different signature) | **RECONSTRUCTED** |
| `sig` | lines 190, 196, 202 | team-written, lost | **RECONSTRUCTED** (= `sign`) |
| `Satellite_Rotation` | lines 222, 228 | team-written, lost | **RECONSTRUCTED** |
| `Quaternion_Dynamics` | lines 224, 230 | team-written, lost | **RECONSTRUCTED** |

A RECONSTRUCTED function is a best guess, made from the call site (arguments,
outputs, units of what goes in and comes out) and from the textbook method
the PDR cites (Markley & Crassidis). It is not a recovered original. Wherever
the original's behaviour cannot be known, the simplest standard choice was
made and is listed under "Assumptions" below.

## Shared conventions

* SI units (m, s, rad, kg m², N m, A m², T). `wrldmagm` returns **nT**, like MATLAB.
* Quaternions are **scalar-last**, `q = [q1 q2 q3 q4]'`, `q4 = cos(angle/2)`.
* `A(q)` maps **inertial → body** (`v_B = A(q) v_I`), Markley & Crassidis:
  `A(q) = (q4² − |e|²) I − 2 q4 [e×] + 2 e eᵀ`, with `e = q(1:3)`.
  Checked in the test: `A(q) v` equals the vector part of the Hamilton product `q* ⊗ v ⊗ q`.
* Kinematics: `q̇ = ½ Ω(w) q`, `Ω(w) = [−[w×] w; −wᵀ 0]`, `w` = body rate.
  This gives `dA/dt = −[w×] A` (checked in the test).
* Earth: rotation `OMEGA_EARTH = 7.2921150e-5 rad/s`. ECI and ECEF are aligned at `T = 0`.
  There is no precession, nutation or polar motion.

---

## attitude_matrix(q)

* **Original:** the attitude-matrix line of the PDR QUEST/MEKF listings
  ```matlab
  A = [q4^2+q1^2-q2^2-q3^2, 2*(q1*q2-q4*q3), 2*(q4*q2+q1*q3);
       2*(q4*q3+q1*q2), q4^2-q1^2+q2^2-q3^2, 2*(q2*q3-q4*q1);
       2*(q1*q3-q4*q2), 2*(q4*q1+q2*q3), q4^2-q1^2-q2^2+q3^2]';
  ```
* **Port:** builds the bracketed matrix element by element and returns its transpose. q is not normalised first.
* **Role:** the measurement model of QUEST/MEKF (it predicts body-frame sensor vectors from inertial reference vectors), and the way truth sensor readings are synthesised in simulation.

## Omega(w)

* `Ω(w) = [0 w3 −w2 w1; −w3 0 w1 w2; w2 −w1 0 w3; −w1 −w2 −w3 0]`.
* **Source of the pattern:** detumbling line 156 builds exactly `Ω(B_eci)`
  (`B_eci_cross = [ 0, Bq3, -Bq2, Bq1 ; -Bq3, 0, Bq1, Bq2 ; Bq2, -Bq1, 0, Bq3 ; -Bq1,-Bq2, -Bq3, 0 ]`),
  and the MEKF's `THETA = cos(½|w|Δt) I₄ + sin(½|w|Δt)/|w| Ω(w)` uses the same generator.
* Properties (tested): skew-symmetric, `Ω² = −|w|² I₄`, so `exp(½Ω t)` has the closed form above.

## decyear(Y, M, D, h, m, s) — MATLAB built-in

* **Call:** `dy = decyear( [ 2019 , 3 , 21 , 3 , 28, T] ) ;`. The sim starts on 2019-03-21 03:28:00, and the elapsed time T (0 … 11600 s) goes into the **seconds** slot.
* **MATLAB definition:** MATLAB converts the date vector with `datenum`, which carries any overflow (s > 60, min > 60, h > 24, month > 12) into the larger units. The result is
  `dy = Y + (datenum(date) − datenum(Y,1,1)) / (365 + isleap(Y))`, where Y is the calendar year of the carried date.
* **Port:** a scalar `datenum` using MATLAB's `datenummx` algorithm
  (`365y + ceil(y/4) − ceil(y/100) + ceil(y/400) + cumdays + d (+1 if leap and month>2) + (3600h + 60m + s)/86400`).
  Y is then found by stepping until the carried date lies within it. Leap years use the Gregorian rule.
* **Role:** the WMM is time-dependent (secular variation in nT/yr), so the field model needs the epoch as a decimal year.
* **Tests:** 2019-03-21 00:00 → 2019 + 79/365. Carries of 3600 s and 11600 s. Carry across a year end into leap year 2020. The leap-year rule for 2000, 2020 and 2100.

## position_eci(a, e, i, w, o, ma) — RECONSTRUCTED

* **Call:** `R_Sat(:,count)= position_eci(a,e,i,w,o,ma ) ;`, with `ma = n*T` the **mean** anomaly (lines 126-128).
* **Reconstruction:**
  1. Kepler's equation `E − e sin E = ma` is solved by Newton's method from `E₀ = ma`. It stops when `|ΔE| < 1e-12` rad, or after 100 iterations.
  2. Perifocal position: `r_pf = [a(cos E − e); a√(1−e²) sin E; 0]`.
  3. `r_ECI = R3(−Ω) R1(−i) R3(−ω) r_pf`, where `R1, R3` are the passive (frame) rotation matrices.
* **Why this is the reconstruction:** the argument list gives the six classical elements, in the order (a, e, i, ω, Ω, M). For a correct implementation the output is fixed up to round-off; only the solver details are a choice.
* **Role:** tells the simulation where the satellite is, so the geomagnetic field can be looked up.
* **Units:** a in m, angles in rad, returns m.
* **Tests:** with e = 0, |r| = a. With e = 0.3, |r| = a(1 − e cos E), with E from an independent bisection solve. r lies in the orbit plane. At M = 0 the perigee is along the P-vector.

## Lat_Long(R, T, theta0_deg) — RECONSTRUCTED

* **Call:** `[lat(count), long(count)] = Lat_Long(R_Sat(:,count),T,0);`
* **Reconstruction:** `θ = θ₀·π/180 + ω_E T`, `r_ECEF = R3(θ) r_ECI`,
  `lat = atan2d(z, √(x²+y²))`, `long = atan2d(y, x) ∈ [−180, 180]`.
  This is a **geocentric** latitude. The third argument is read as the Greenwich angle at T = 0 in degrees; the script passes 0.
* **Assumption:** geocentric rather than geodetic, because a short team-written helper on a spherical Earth is the plausible original. Note that `wrldmagm` expects geodetic latitude; the two differ by at most about 0.19° (see the quirks in `docs/detumbling_wxB.md`).
* **Role:** gives the sub-satellite point at which the field model is evaluated.
* **Tests:** a known vector at 45°/45°; −x gives ±180°; a quarter Earth turn; a θ₀ offset; round trip with `ecef2eci`.

## wrldmagm(height, lat, lon, dyear, '2015') — MATLAB built-in

* **Call:** `B = wrldmagm(Altitude, lat(count), long(count), dy, '2015') ;  %gives the magnetic field vector in ECEF`
* **What MATLAB returns:** the field in **North-East-Down** components, in nT. The comment in the original is wrong: the field is not in ECEF. The port of `wrldmagm` returns NED, as MATLAB does. The app keeps the original's misuse of the result.
* **Coefficients:** the **official NOAA WMM2015** file (`WMM.COF` from
  `https://www.ngdc.noaa.gov/geomag/WMM/data/WMM2015/WMM2015COF.zip`, header `2015.0 WMM-2015 12/15/2014`, sha256 `a1521c78…5d5495`). It is the original WMM2015 release, not the 2019 WMM2015v2, and is stored unmodified as `data/WMM2015.COF`.
  The official test-value report from the same NOAA directory is `data/WMM2015testvalues.pdf`, with a text extraction in `data/WMM2015testvalues.txt`.
* **File lookup:** first the `ADCS1_WMM_COF` environment variable, if set. Otherwise `ADCS1_DATA_DIR "/WMM2015.COF"`; CMake defines `ADCS1_DATA_DIR` as the absolute `data/` path, and a plain `g++` build without the macro falls back to `data`, relative to the working directory.
* **Fallback:** if the file cannot be loaded, a degree-1 dipole is used, built from the IGRF-12 epoch-2015 terms
  g₁⁰ = −29442.0, g₁¹ = −1501.0, h₁¹ = 4797.1 nT, with secular variation 10.3, 18.1 and −26.6 nT/yr. A one-time warning is printed on stderr. The test will then **fail**, because the dipole does not reproduce the NOAA test values, so a missing file cannot go unnoticed.
* **Algorithm** (WMM2015 technical report, eqs. 7-17):
  1. WGS-84 geodetic to geocentric conversion (A = 6378.137 km, 1/f = 298.257223563):
     `Rc = A/√(1−e² sin²φ)`, `p = (Rc+h)cos φ`, `z = (Rc(1−e²)+h) sin φ`, `r = √(p²+z²)`, `φ' = asin(z/r)`.
  2. Secular variation: `g(t) = g + (t−2015.0) ġ`, and likewise for h.
  3. Synthesis to degree and order 12 with Schmidt semi-normalised associated Legendre functions, using the standard recursions in colatitude, and reference radius a = 6371.2 km:
     `X' = −Σ (a/r)^(n+2) Σ (g cos mλ + h sin mλ) dP/dφ'`,
     `Y' = (1/cos φ') Σ (a/r)^(n+2) Σ m (g sin mλ − h cos mλ) P`,
     `Z' = −Σ (n+1)(a/r)^(n+2) Σ (g cos mλ + h sin mλ) P`.
     At the geographic pole the `1/cos φ'` limit is taken analytically, using `P_n¹/sin θ`.
  4. Rotation back to geodetic NED by `ψ = φ' − φ`:
     `X = X' cos ψ − Z' sin ψ`, `Y = Y'`, `Z = X' sin ψ + Z' cos ψ`.
* **Out-of-range inputs:** as in MATLAB, a dyear outside [2015, 2020] or a height outside [−1, 850] km still computes, with a warning (printed once per process). A model string other than `'2015'` throws `std::invalid_argument`.
* **Role:** magnetorquers can only produce the torque `m × B`, so this field is the physical environment of magnetic detumbling. It is also what the magnetometer measures.
* **Tests:** all **12 official NOAA WMM2015 test values** (2015.0 and 2017.5; 0 and 100 km; 80°N, 0° and 80°S) agree within 0.05 nT, i.e. within the table's 0.1 nT rounding. |B| over the globe at 600 km in 2019.2 spans 17.8–49.9 µT; the minimum is in the South Atlantic Anomaly, so the plausibility band is 15–65 µT rather than 20–65 µT. The pole value is finite and continuous. Unsupported epochs are rejected.

## ecef2eci(T) — RECONSTRUCTED

* **Call:** `A_theta= ecef2eci(T) ;  B_eci(:,count)= A_theta*B*10^-9 ;`
* **Reconstruction:** `θ = ω_E T`, `A_θ = [cos θ −sin θ 0; sin θ cos θ 0; 0 0 1]`, i.e. a rotation about z with no Earth-orientation corrections. It is the inverse of the rotation inside `Lat_Long`.
* **Why:** a one-argument function of time can only be a simple Earth-rotation matrix. The toolbox `ecef2eci` needs a UTC date and a position vector, so it is not the function being called.
* **Role:** moves the Earth-fixed field into the inertial frame, where the attitude is defined.
* **Tests:** orthonormal with det = +1 at several values of T; a quarter turn maps x_ECEF to y_ECI.

## sig(x) — RECONSTRUCTED

* **Call:** `m(1,count) = sig(m(1,count))*mr_max ;` (and on lines 196 and 202, where the argument is wrongly `m(1,count)`).
* **Reconstruction:** MATLAB `sign` (−1, 0, +1). MATLAB has no built-in called `sig`, and the saturation logic only makes sense if it returns the sign.

## Satellite_Rotation(w, J, L, dt) — RECONSTRUCTED

* **Calls:**
  `[ Ang_vel(:,count+1),w_dot(:,count)] = Satellite_Rotation(Ang_vel(:,count),J,L(:,count),T_samp);` and
  `[Ang_vel(:,count+1),w_dot] = Satellite_Rotation(Ang_vel(:,count),J,[0;0;0],T_samp);`
* **Reconstruction:** Euler's rotational equation `ẇ = J \ (L − w × Jw)` (MATLAB `mldivide`), followed by an explicit-Euler step `w⁺ = w + ẇ dt`. The function returns `{w⁺, ẇ}`.
* **Why explicit Euler:** the second output is the rate derivative at the **current** state, which Quaternion_Dynamics then uses. A one-step method that returns that derivative is most naturally forward Euler. The original might have used another integrator, which cannot be known.
* **Role:** this is the plant that the w × B controller acts on.
* **Tests:** with no torque, energy and angular-momentum drift over 10 s is 2.4e-4 and 1.4e-4 at dt = 1e-3, and both halve when dt halves (first order, as expected). `J ẇ + w×Jw = L` holds exactly.

## Quaternion_Dynamics(q, w, w_dot, dt) — RECONSTRUCTED

* **Calls:**
  `[q( :, count+1)] =Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot(:,count),T_samp) ;` and
  `[q( :, count+1)] = Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot,T_samp) ;`
* **Reconstruction:** a second-order Taylor step. The `w_dot` argument would be pointless in a first-order step.
  `q̇ = ½Ω(w)q`, `q̈ = ½(Ω(ẇ)q + Ω(w)q̇)`, `q⁺ = q + dt q̇ + ½dt² q̈`, then `q⁺ /= |q⁺|`.
* **Role:** propagates the attitude, so the inertial field can be expressed in the body frame.
* **Tests:** |q| stays 1 to within 2e-16. Against the closed form `(cos(½|w|t) I + sin(½|w|t)/|w| Ω(w)) q₀` with constant w, the error is 2.1e-5 after 100 s at dt = 0.014. The step is consistent with `dA/dt = −[w×]A`.

---

## Assumptions (summary)

1. `Lat_Long` returns geocentric latitude, with Greenwich angle θ₀ = 3rd argument in degrees.
2. `ecef2eci` and `Lat_Long` use a uniformly rotating Earth, aligned with ECI at T = 0 (the script's `Lat_Long(...,T,0)` suggests θ₀ = 0).
3. `position_eci` takes the **mean** anomaly; its Newton tolerance is 1e-12 rad.
4. `Satellite_Rotation` uses explicit Euler; `Quaternion_Dynamics` uses a second-order Taylor step with renormalisation (as the header contract specifies).
5. `sig` = `sign`.
6. `wrldmagm` uses the original WMM2015 coefficients (Dec 2014), as MATLAB's `'2015'` epoch does. Only `'2015'` is supported.
7. The quaternion convention (scalar-last, `A(q)` inertial → body, `q̇ = ½Ω(w)q`) is the project-wide contract. See `docs/detumbling_wxB.md` for how lines 146-162 of the original relate to it: the original's body-field product equals `A(q)ᵀ B_eci`.
