# The MATLAB workspace: a SUBSTITUTE generator and a CSV drop-in

| | |
|---|---|
| Code | `include/adcs/workspace.hpp`, `src/workspace/generator.cpp`, `src/workspace/workspace_csv.cpp` |
| Used by | `apps/quest_main.cpp`, `apps/murrell_mekf.cpp` (optional 2nd argument = CSV directory) |
| Tested by | `tests/test_determination.cpp` |

## 1. Why this exists

`quest_main.m` and `murrell_mekf.m` are not self-contained. They read seven variables that the team's orbit/attitude simulator left in the MATLAB workspace ("The reference and inertial vectors were obtained from the orbit propagator", PDR §4.1). **That simulator is not in the library.**

To run the ports, this module provides **substitute** data. It is new code, not a port. It is meant to be physically sensible and self-consistent, and it is **not** the team's data. The scripts' numbers (`AVG_RMS`, `RMS_err`) therefore match the team's results only statistically, not exactly.

When the real workspace is available, export it to CSV (section 4) and pass the directory as the 2nd argument of either app.

## 2. Variables

Shapes and names are exactly as in MATLAB. Column `k` corresponds to time `t = (k-1)·dt`.

| Variable | Shape | Content | Units |
|---|---|---|---|
| `Magnetic_Field_ECI` | 3xN | geomagnetic field at the satellite, ECI | nT |
| `Sun_Intensity_Satellite` | 3xN | satellite-to-Sun **unit** vector, ECI | — |
| `Magnetic_Field_Body` | 3xN | `A(q_true) * Magnetic_Field_ECI` | nT |
| `Sun_Intensity_Body` | 3xN | `A(q_true) * Sun_Intensity_Satellite` | — |
| `Area` | 3x6xN | `Area(:,f,k) = A(q_true(k))' * Area_Body(:,f)`: face area vectors in ECI | m² |
| `Area_Body` | 3x6 | outward face normal × face area, body frame | m² |
| `Ang_Vel_Satellite` | 3xN | TRUE body angular rate, body axes | rad/s |
| `Quaternion_True` (extra) | 4xN | true attitude, scalar-last, ECI to body | — |
| `Position_ECI` (extra) | 3xN | satellite position, ECI | m |

`A(q)` is `adcs::attitude_matrix`, the listings' formula including its trailing transpose (inertial to body).

Both scripts score the estimate with

    theta = acosd(dot(A_est*Area(:,f,T), Area_Body(:,f)) / (norm(.)*norm(.)))

so `A_est·A_trueᵀ·Area_Body(:,f)` must equal `Area_Body(:,f)` when `A_est = A_true`. The test checks that theta is 0 for faces 1, 6 and 2 at every sample.

The scripts normalise every vector they read, so the field's units (nT here) do not matter to them. Team data in tesla works unchanged.

## 3. Modelling choices of the generator

Defaults are in `WorkspaceConfig`. Each item lists the choice, then the reason.

**Time base**
* `dt = 1 s`. Both scripts use `del_t = 1` and index the workspace by step number.
* `N = 5600`. The MEKF reads `t = 1..5400` and QUEST reads `T = 1..600`; the extra 200 columns are margin. The apps call `Workspace::require()` and stop with a MATLAB-style "Index exceeds matrix dimensions" message if the data is too short.

**Epoch**
* 2019-03-21 03:28:00 UTC. The PDR assumes a vernal-equinox launch, and `decyear([2019,3,21,3,28,T])` is the epoch in `detumbling_wxB.m`.

**Orbit**
* `a = 6978000 m`, `e = 0.0000715`, `i = 97.8°`, `w = pi` (argument of perigee), `RAAN = 337.5°`, all from `detumbling_wxB.m` lines 37-46.
* Mean anomaly `ma = n·t`, with `n = 2pi/Torb` and `Torb = 2pi·sqrt(a³/(G·Mass_Earth))`, `G = 6.67428e-11`, `Mass_Earth = 5.972e24`. These are the detumbling script's own formulas and constants.
* The position comes from the shared `position_eci(a,e,i,w,o,ma)`.
* `M0 = 0` at the epoch. The detumbling script likewise starts with `ma = n·0` and a "true anomaly = 0 at deployment" comment.
* Two-body motion only: no J2, no drag.

**ECI/ECEF rotation**
* Greenwich angle = **GMST at the actual epoch** (Meeus eq. 12.4), and ECEF to ECI = `[c -s 0; s c 0; 0 0 1]`.
* This is deliberately **not** the `ecef2eci(T)` convention of the detumbling port. That port aligns ECEF with ECI at T=0 (θ0 = 0), which would place the Sun and the field in two different "inertial" frames. Here both share one physical frame.
* UTC is used as UT1. The error is under 1 s and irrelevant.

**Geomagnetic field, done properly**
1. ECI to ECEF.
2. WGS-84 geodetic latitude, longitude and height (iterative), at the orbit's actual altitude (about 599-621 km; it varies with latitude because of Earth's flattening).
3. `wrldmagm(h, lat, lon, decyear, '2015')`, the WMM2015 field in **NED**.
4. NED to ECEF with the local North/East/Down basis, then ECEF to ECI.

This step is new code, so it is done the physically correct way. **The detumbling port keeps its original quirks:** it treats the NED vector from `wrldmagm` as if it were ECEF ("%gives the magnetic field vector in ECEF"), and it feeds geocentric `Lat_Long` latitudes and a fixed 600 km altitude. The generator does neither. The resulting |B| is 18.7-48.2 µT over the orbit.

**Sun**
* The low-precision solar ephemeris of the Astronomical Almanac (about 0.01° accuracy, 1950-2050):
  * `L = 280.460 + 0.9856474 n`, `g = 357.528 + 0.9856003 n`, with `n = JD - 2451545`;
  * `λ = L + 1.915 sin g + 0.020 sin 2g`, `ε = 23.439 - 4e-7 n`;
  * `R = 1.00014 - 0.01671 cos g - 0.00014 cos 2g` AU.
* The result is in mean-of-date axes, used as ECI. Precession since J2000 is about 0.27°, which is irrelevant here.
* The satellite-to-Sun vector `R_sun - R_sat` is normalised (parallax of about 5e-5 rad included).
* At the epoch the Sun's declination is +0.09°, as expected 5.5 h after the 2019-03-20 21:58 UTC equinox.

**No eclipse**
* The Sun vector is provided at every sample, including in Earth's shadow. The scripts have no eclipse logic; the team's data presumably did the same, or the filter would need a sun-sensor-valid flag.

**Truth attitude**
* Torque-free rigid body (no disturbance torques).
* `J = [2190 -4.324 -1.884; -4.324 647 3.476; -1.884 3.476 2227]·1e-5 kg m²` (detumbling line 7).
* `w0 = [0.001, -0.0005, 0.0008] rad/s`, a small rate like fine pointing.
* `q0 = normalise([1/2 1/2 0 1/√2])` (detumbling `q_init`).
* Propagated with the shared `Satellite_Rotation(w,J,[0;0;0],dt)` and `Quaternion_Dynamics(q,w,w_dot,dt)`, the same call pattern as the torque-free branch of the detumbling script. Column k holds the state at t=(k-1)·dt.
* |J·w| is conserved to 3e-4 over 5600 steps with the 1 s explicit-Euler rate step.
* The MEKF propagates its estimate with `THETA(w(t))` from column t to t+1, consistent with this truth propagation up to O((|w|dt)³).

**Body vectors**
* `X_Body = attitude_matrix(q_true)·X_ECI`. They are noise-free; each script adds its own noise.

**Faces (`Area_Body`)**
* A 3U CubeSat with outward normal × area. The long axis is body **y**, because `J_yy = 647e-5` is clearly the smallest inertia.
* Column order: **1:+x (0.03 m²), 2:+y (0.01 m²), 3:+z (0.03 m²), 4:-x, 5:-y, 6:-z**.
* With this order, the faces the MEKF scores (1, 6, 2 → +x, -z, +y) are three mutually orthogonal normals.
* The team's real face order is unknown. If their data is loaded from CSV, their own `Area_Body` and `Area` are used.

**Gyro**
* `Ang_Vel_Satellite` is the TRUE rate. The MEKF script adds its own bias `b_act` and no white noise (quirk K7).

## 4. CSV drop-in format

Pass a directory as the 2nd argument:

    quest_main   out_dir  path/to/workspace_csv
    murrell_mekf out_dir  path/to/workspace_csv

The directory holds **one file per variable**, named `<MATLAB name>.csv`. Each file is plain numbers, comma-separated, **no header**, with MATLAB rows as lines and columns as fields. This is exactly what `writematrix` produces. Export from MATLAB with:

```matlab
d = 'workspace_csv'; mkdir(d);
writematrix(Magnetic_Field_ECI,      fullfile(d,'Magnetic_Field_ECI.csv'));       % 3 x N
writematrix(Sun_Intensity_Satellite, fullfile(d,'Sun_Intensity_Satellite.csv'));  % 3 x N
writematrix(Magnetic_Field_Body,     fullfile(d,'Magnetic_Field_Body.csv'));      % 3 x N
writematrix(Sun_Intensity_Body,      fullfile(d,'Sun_Intensity_Body.csv'));       % 3 x N
writematrix(reshape(Area,18,[]),     fullfile(d,'Area.csv'));                     % 18 x N  (!)
writematrix(Area_Body,               fullfile(d,'Area_Body.csv'));                % 3 x 6
writematrix(Ang_Vel_Satellite,       fullfile(d,'Ang_Vel_Satellite.csv'));        % 3 x N
% optional extras
% writematrix(Quaternion_True, fullfile(d,'Quaternion_True.csv'));                % 4 x N
% writematrix(Position_ECI,    fullfile(d,'Position_ECI.csv'));                   % 3 x N
```

Rules:

* `Area` is 3-D, so it is stored as `reshape(Area,18,[])`. Row `3*(f-1)+i` holds `Area(i,f,:)`.
* Row counts are checked: 3, 18, 3x6, and 4 for the quaternion. A transposed (N x 3) file is rejected with a message rather than guessed at.
* Blank lines and CRLF line endings are tolerated. `NaN` and `Inf` are accepted.
* `N` = the shortest per-sample variable. Each app then requires at least 600 (QUEST) or 5400 (MEKF) columns.
* Units are free: every vector is normalised by the scripts.

`save_workspace_csv(ws, dir)` writes the same format, with 17 significant digits; the round trip is exact and is tested. The team can also use it to export the substitute data to MATLAB (`reshape(readmatrix('Area.csv'),3,6,[])`).

## 5. API summary

```cpp
Workspace generate_workspace(const WorkspaceConfig& cfg = {});
Workspace load_workspace_csv(const std::string& dir);
void      save_workspace_csv(const Workspace& ws, const std::string& dir);
Workspace load_or_generate_workspace(const std::string& csv_dir_or_empty);
// helpers: julian_date, gmst_rad, sun_position_eci, ecef_to_geodetic,
//          ned_to_ecef, ecef_to_eci_gmst, cubesat_area_body,
//          write_matrix_csv, read_matrix_csv
```
