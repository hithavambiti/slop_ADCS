# ADCS-1: C++ port of Team Anant's MATLAB ADCS code

This is a line-for-line C++17 port of every piece of MATLAB in the ADCS library.
The algorithms, constants, loop structure, indexing and variable names are the same as in the MATLAB.
**Nothing was cleaned up or fixed.** Where the original has a bug or an oddity, the port behaves the same way.
Each one is marked `// ORIGINAL QUIRK:` in the code and listed in the module's doc.

## Where the MATLAB came from

The library contains only **one** `.m` file. The rest of the team's MATLAB exists only as
listings printed in the PDR appendix (`General/I - Start Here/PDR_Second_Draft_ADCS.pdf`, Appendix 8).
Those listings were transcribed **verbatim** into `matlab_original/`. The only changes were removing
page numbers and re-joining lines the PDF had wrapped. The transcription used `pdftotext -layout`,
because the plain extraction silently drops minus signs at line breaks.

| MATLAB source (`matlab_original/`) | Origin | C++ port | Doc |
|---|---|---|---|
| `quest_main.m` | PDR App. 8.1, QUEST Monte-Carlo (1000 × 600 s) | `apps/quest_main.cpp` | `docs/quest.md` |
| `murrell_mekf.m` | PDR App. 8.2, Murrell's-version MEKF (gyro + TAM + sun sensor) | `apps/murrell_mekf.cpp` | `docs/murrell_mekf.md` |
| `detumbling_wxB.m` | PDR App. 8.3, ω×B magnetorquer detumbling + torquer model | `apps/detumbling_wxB.cpp` | `docs/detumbling_wxB.md` |
| `photodiode_coverage_main.m`, `AEtoXYZ.m`, `XYZtoAE.m`, `SS_fov.m` | PDR App. 8.4, coarse-sun-sensor sky coverage | `src/sensors/photodiode.cpp`, `apps/photodiode_coverage.cpp` | `docs/photodiode_coverage.md` |
| `plotty.m` | `Orbit Propagator/Orbit Propagation Verification/Orbit 2- 2bd/` | `apps/plotty.cpp` | `docs/plotty.md` |

### Functions the listings call that are not in the library (reconstructed)

| Function | What it is | C++ | Doc |
|---|---|---|---|
| `Quat_QUEST` | Team function, lost. Rebuilt as exactly the inline QUEST core of 8.1 | `src/determination/quat_quest.cpp` | `docs/quest.md` |
| `wrldmagm` | MATLAB Aerospace Toolbox. Full WMM2015 (deg 12), **official NOAA coefficients** in `data/WMM2015.COF`, passes all 12 NOAA test values | `src/env/wrldmagm.cpp` | `docs/env_dynamics.md` |
| `decyear` | MATLAB Aerospace Toolbox | `src/env/time_orbit.cpp` | 〃 |
| `position_eci`, `Lat_Long`, `ecef2eci`, `sig` | Team functions, lost | `src/env/time_orbit.cpp`, `src/env/dynamics.cpp` | 〃 |
| `Satellite_Rotation`, `Quaternion_Dynamics` | Team functions, lost (Euler equation; 2nd-order quaternion step) | `src/env/dynamics.cpp` | 〃 |
| The MATLAB **workspace** (`Magnetic_Field_ECI`, `Sun_Intensity_*`, `Magnetic_Field_Body`, `Area`, `Area_Body`, `Ang_Vel_Satellite`) | Came from the team's orbit simulator, which is not in the library | `src/workspace/` (a *substitute* generator, plus a CSV loader for the real data) | `docs/workspace.md` |
| `M` (celestial-sphere directions) for 8.4 | Tegmark icosahedron pixelisation (PDR ref. [2]), not included | geodesic-icosahedron substitute + CSV loader | `docs/photodiode_coverage.md` |

### Rebuilt from PDR equations (no MATLAB listing exists)

The PDR text says these were "implemented in MATLAB", but no code survives, so they were rebuilt from the
equations in §5 and are labelled as such everywhere: the magnetometer low-pass filter and B-dot
(a1 = 0.863), the linear and non-linear quaternion PD regulators, and reaction-wheel desaturation.
→ `src/control/control_pdr.cpp`, `apps/pointing_regulation_pdr.cpp`, `docs/control_pdr.md`.

### Not ported, because no code exists

The **orbit propagator** (two-body, J2, precession/nutation, drag, SRP) exists in the library only as
a write-up (`Orbit Propagator/I - Start Here/OP Documentation.pdf`) and as its output CSVs. The
106-term nutation table is an image in that PDF's appendix. There is no source to port, so none was invented.

## Layout

```
ADCS-1/
├── CMakeLists.txt          src/**/*.cpp → libadcs_core; apps/*.cpp → one exe each; tests/*.cpp → CTest
├── matlab_original/        verbatim MATLAB being ported (the reference)
├── include/adcs/
│   ├── matlab_shim.hpp     MATLAB semantics: 1-based Mat, LU inv/det, A/B, auto-growing arrays,
│   │                       bit-exact MATLAB rand stream, std(), cosd/atand…, tic/toc, CSV
│   ├── env_dynamics.hpp    shared conventions + reconstructed helpers (scalar-last quaternions)
│   ├── determination.hpp   Quat_QUEST
│   ├── workspace.hpp       synthetic/CSV MATLAB workspace
│   ├── photodiode.hpp      AEtoXYZ / XYZtoAE / SS_fov
│   └── control_pdr.hpp     PDR §5 control laws
├── src/{env,determination,workspace,sensors,control}/
├── apps/                   one program per MATLAB script
├── tests/                  4 test programs
├── data/                   WMM2015.COF + official NOAA test values
└── docs/                   one detailed doc per module
```

Why a home-made `matlab_shim.hpp` instead of Eigen: keeping the C++ readable as the MATLAB it ports
(`q(4)`, `B(2,3)`, `theta(t) = …` with automatic growth, `P*H'/(…)`) is what makes a "don't clean
anything up" port checkable line by line. `ml::rand()` reproduces MATLAB's default stream
(first draws 0.8147…, 0.9058…), and every port calls it in the original order.

## Build and run

```bash
cmake -S . -B build && cmake --build build -j
(cd build && ctest)                   # 4/4 pass
build/quest_main [outdir] [workspace_csv_dir]
build/murrell_mekf [outdir] [workspace_csv_dir]
build/detumbling_wxB [outdir] [stride]
build/photodiode_coverage [outdir] [M.csv]
build/plotty [outdir] [data_dir]
build/pointing_regulation_pdr [outdir]
```
Each MATLAB `figure`/`plot` is written as a CSV in `outdir` (default `./out_<app>`).

## Results (on the substitute workspace)

| Program | Port | Team / PDR figure |
|---|---|---|
| `quest_main` | AVG_RMS **0.0307°** | 0.0317° (Algorithm.docx) |
| `murrell_mekf` | RMS_err 0.0334°; bias error 2–5e-7 rad/s; 3σ bias 9.9e-8 °/s | 3σ bias 1.05e-7 °/s |
| `detumbling_wxB` | all axes < 0.01 rad/s at t = 3717 s; break after **266 197** iterations | "under 50 000 iterations" |
| `photodiode_coverage` | 0 % of sky unseen, 94 % seen by ≥ 4 diodes | — |
| `plotty` | STK − GMAT max error ≈ 1.3e-6 km | — |
| `pointing_regulation_pdr` | 0.0035° linear / 0.00046° non-linear after 600 s (no disturbance) | 0.05° / 0.02° *with* worst-case disturbance |

The discrepancies come from the original code and were not tuned away:
- **Detumbling:** the listing's own gain formula gives k = 2.80e-5, but the PDR text quotes 4.327e-6. The PDR's "50 000 iterations ≈ 2 orbits" implies a step of about 0.23 s, not the listing's 0.014 s. The PDR result was evidently produced by a different version of the script. See `docs/detumbling_wxB.md`.
- **MEKF drift after about 2400 s:** in the original, the simulated bias random walk is about 20 times larger than the filter's `sig_u`, and `Rk` is about 1000 times too large.
- **Body-field product in 8.3:** under the listings' quaternion convention, lines 146–162 compute `A(q)ᵀ·B`, not `A(q)·B`. It is kept verbatim (quirk Q13).
