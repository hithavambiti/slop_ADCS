# Photodiode Coverage Analysis (`photodiode_coverage`)

## Role in the CubeSat ADCS

Team Anant's CubeSat uses a coarse sun-sensor array of **14 surface-mounted photodiodes** (Silonex SLCD-61N8, PDR Section 3.1.1) mounted across all six spacecraft faces because mass, volume, and power budgets prohibit full-sky coverage with fine sun sensors.

A single photodiode only measures one cosine projection of the unit sun vector (`I ∝ cos θ`). To reconstruct an unambiguous 3-component sun direction vector for attitude determination (QUEST / Murrell MEKF), **at least 3 photodiodes** must view the sun simultaneously, and **0-diode blind spots** must not exist. This module verifies the full-sky visibility distribution of the 14-diode layout over the celestial sphere for a given photodiode full field-of-view cone angle `h = 140°` (half-angle `70°`).

## Original MATLAB Sources

Verbatim transcriptions of `General/I - Start Here/PDR_Second_Draft_ADCS.pdf`, Appendix 8.4 (pp. 61–64):

- `matlab_original/photodiode_coverage_main.m` → `apps/photodiode_coverage.cpp`
- `matlab_original/AEtoXYZ.m` → `adcs::AEtoXYZ` in `src/sensors/photodiode.cpp`
- `matlab_original/XYZtoAE.m` → `adcs::XYZtoAE` in `src/sensors/photodiode.cpp`
- `matlab_original/SS_fov.m` → `adcs::SS_fov` in `src/sensors/photodiode.cpp`

Declarations live in `include/adcs/photodiode.hpp`; unit tests live in `tests/test_photodiode.cpp`.

## Conventions and Units

- **Angles**: azimuth `A` ∈ `[-180°, 180°]` (measured from `+X` toward `+Y`), elevation `E` ∈ `[-90°, 90°]` (measured from the `XY` plane toward `+Z`), and full field-of-view `h` are all in **degrees**.
- **Spherical-to-Cartesian conversion (`AEtoXYZ`)**:
  ```text
  x = cosd(E) * cosd(A)
  y = cosd(E) * sind(A)
  z = sind(E)
  ```
- **Visibility criterion (`SS_fov`)**: a photodiode with boresight `B(j,:)` sees celestial direction `A(i,:)` when
  ```text
  cosd(h / 2) <= dot(A(i,:), B(j,:)) / (norm(A(i,:)) * norm(B(j,:))) <= 1
  ```
- **Indexing**: 1-based MATLAB matrix indexing via `adcs::ml::Mat`.

## Celestial Sphere Sampling Matrix `M` (Substitute Generator)

The original MATLAB listing `photodiode_coverage_main.m` begins with `iter = size(M);` without defining `M` (`N × 3` matrix of unit directions on the celestial sphere). PDR Section 3.1.1 and Reference [2] state that `M` was generated using **Max Tegmark's equal-area icosahedron pixelisation** (*ApJ Lett.* 470, L81–L84, 1996; `https://space.mit.edu/home/tegmark/icosahedron.html`), whose output file is not present in the library.

Because the team's exact `M` matrix is absent, this port provides:

1. **`adcs::celestial_sphere_directions(int resolution)`** — a **geodesic icosahedron subdivision** (dividing each edge of a regular icosahedron into `resolution` segments and radially normalizing all vertices/edge/face grid points onto the unit sphere), producing exactly `N = 10 * resolution^2 + 2` unique unit vectors. **Note:** radial geodesic subdivision is a documented substitute for Tegmark's equal-area tangent-plane projection (used by default with `resolution = 20`, giving `N = 4002` directions).
2. **`adcs::load_directions_csv(const std::string& path)`** — loads any `N × 3` CSV file passed as `argv[2]` to `photodiode_coverage`, allowing the team's original Tegmark `M` matrix to be dropped in directly.

## Functions Ported

| C++ Function | Original MATLAB | Description |
| --- | --- | --- |
| `AEtoXYZ(P)` | `AEtoXYZ.m` (lines 7–26) | Converts `num × 2` `[A, E]` degrees to `num × 3` unit `[x, y, z]`. |
| `XYZtoAE(M, v)` | `XYZtoAE.m` (lines 7–47) | Converts first `v` rows of `M` (`[x, y, z]`) to `v × 2` `[A, E]` degrees using `atand`, explicit `M(i,1)==0` and `M(i,1)<0` quadrant fixes, and the `[0,0,0] -> (0,0)` override. |
| `SS_fov(A, B, h)` | `SS_fov.m` (lines 7–38) | Tallies how many rows of `B` lie within half-angle `h/2` of each row of `A`; returns `dim × 4` `[x, y, z, count]`. Local variable `cos` is renamed `cos_` in C++ to avoid shadowing `std::cos`. |
| `default_photodiode_angles_Po()` | `photodiode_coverage_main.m` (lines 10–25) | Returns the exact `14 × 2` `Po` table from Appendix 8.4.1. |

## Original Quirks Preserved

1. **Output-argument mismatch in `XYZtoAE` call**: `XYZtoAE.m` declares a single return matrix `X2 = [x2, y2]` (`v × 2`), yet `photodiode_coverage_main.m` (lines 51–54) invokes `[To1x, To1y] = XYZtoAE(T1, iter)`, which throws *"Too many output arguments"* in MATLAB. The C++ `XYZtoAE` returns the `v × 2` matrix faithfully, and `apps/photodiode_coverage.cpp` unpacks column 1 as `To*x` and column 2 as `To*y`.
2. **Spurious `(0, 0)` points from zero-filled `T1..T4`**: `photodiode_coverage_main.m` pre-allocates `T1..T4 = zeros(iter, 3)` and fills only matching rows `i`. Non-matching rows remain `[0, 0, 0]`, which `XYZtoAE` explicitly maps to `(0°, 0°)`. Every output CSV `To1..To4` preserves these `iter`-length arrays including the spurious `(0, 0)` rows.
3. **`Po` table discrepancies vs. PDR Section 3.1.1 text (p. 7)**:
   - All 12 non-polar elevations in `photodiode_coverage_main.m` have the opposite sign (`-15°` and `+30°`) relative to the PDR text table (`+15°` and `-30°`).
   - Two `±Y` side photodiodes listed as `116°` and `-116°` (`±(90° + 26°)`) in the PDR table appear as `126°` and `-126°` in `photodiode_coverage_main.m` (likely a typo).
   - `photodiode_coverage_main.m` sets `h = 140°` (half-angle `70°`), whereas the PDR component table lists Silonex SLCD-61N8 half-angle as `60°` (`h = 120°`). All code constants are preserved verbatim.
4. **Pole and negative-X azimuth edge cases in `XYZtoAE`**:
   - For `(0, 0, ±1)`, `M(i,1) == 0` and `M(i,2) < 0` is false, so `x(i) = +90°` (not `0°`); elevation evaluates `atand((±1)/0.0) = ±90°` via IEEE-754 signed infinity.
   - For `(-x, 0, z)` with `x > 0`, `x1(i)` is not `< 0`, so azimuth evaluates to `-180°` rather than `+180°`.
   - Line 21 of `XYZtoAE.m` contains a stray `[1]` after the semicolon (a PDF footnote marker); it has no effect on `x(i)`.
5. **Strict upper bound `cos <= 1` in `SS_fov`**: `SS_fov.m` line 30 checks `(cos >= bound) && (cos <= 1)`. For collinear vectors, floating-point rounding can occasionally yield `val / mag = 1.0 + 2.22e-16 > 1.0`, causing that diode to be skipped. The exact check `(cos_ >= bound) && (cos_ <= 1.0)` is preserved.
6. **Zero-diode blind spots not plotted**: `photodiode_coverage_main.m` only classifies `T(i,4) == 1, 2, 3, >=4` (`T1..T4`). Our app preserves `T1..T4` identically while also reporting the `0`-diode count in `coverage_summary.csv` and stdout.

## Usage and Outputs

```bash
./photodiode_coverage [out_dir] [M_csv_path]
```

Writes five CSV files into `out_dir` (default `./out_photodiode_coverage`):

- `To1_seen_by_1.csv` (`az_deg,el_deg`, `iter` rows)
- `To2_seen_by_2.csv` (`az_deg,el_deg`, `iter` rows)
- `To3_seen_by_3.csv` (`az_deg,el_deg`, `iter` rows)
- `To4_seen_by_4plus.csv` (`az_deg,el_deg`, `iter` rows)
- `coverage_summary.csv` (`min_diodes_class_4_means_4plus,direction_count,percent`)

With the default geodesic icosahedron (`resolution = 20`, `N = 4002` directions, `h = 140°`):

- **0 diodes**: `0` (`0.00%`)
- **1 diode**: `7` (`0.17%`, concentrated near the `-Z` pole where all `-15°` side diodes sit `75° > 70°` away)
- **2 diodes**: `4` (`0.10%`)
- **3 diodes**: `223` (`5.57%`)
- **≥4 diodes**: `3768` (`94.15%`)
