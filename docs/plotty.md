# Orbit Propagator Verification Plot (`plotty`)

## Role in the CubeSat ADCS

During development of Team Anant's custom Orbit Propagator (OP) — which supplies spacecraft ECI position to the geomagnetic field (`wrldmagm`) and sun-vector models used by the detumbling and attitude determination pipelines — the team verified their two-body RK4 propagator against two industry-standard orbital mechanics tools, **GMAT** and **STK**, over a 24-hour (`86400 s`) test orbit (`Orbit 2- 2bd`).

`plotty.m` loads the three verification reports (`report_OP_RK4.csv`, `report_GMAT_RK4_dt1e0.csv`, `report_STK.csv`), converts STK's millimetre coordinates into kilometres, and computes the axis-wise position difference `p3 - p2` (STK minus GMAT) across `86400` 1-second samples.

## Original MATLAB Source

- `matlab_original/plotty.m` → `apps/plotty.cpp`

## Input Files and `csvread` Semantics

Default data directory:

```text
<ADCS1_LIBRARY_ROOT>/Orbit Propagator/Orbit Propagation Verification/Orbit 2- 2bd/
```

The three CSV files have different column layouts and units:

| Variable | File | `csvread` call | Header / Layout | Position Units |
| --- | --- | --- | --- | --- |
| `p1` | `report_OP_RK4.csv` | `csvread(..., 1, 0)` | 1 header row, 9 numeric cols (`Pos_1..3, Vel_1..3, Acc_1..3`), 86,402 data rows | km |
| `p2` | `report_GMAT_RK4_dt1e0.csv` | `csvread(..., 1, 1)` | 1 header row, col 0 = UTCG timestamp string, cols 1–6 = `X,Y,Z,VX,VY,VZ`, 86,401 data rows | km |
| `p3` | `report_STK.csv` | `csvread(..., 1, 1)` | 1 header row, col 0 = UTCG timestamp string, cols 1–6 = `x,y,z,vx,vy,vz`, 86,401 data rows (+ trailing blank line) | mm → scaled by `/ 1e6` to km |

The local helper `csvread(path, R, C)` in `apps/plotty.cpp` implements MATLAB's exact 0-based offset semantics:

- Skips the first `R` lines of the file.
- Ignores trailing/empty lines and strips `\r` (handling both CRLF and LF files).
- Skips the first `C` comma-separated fields on each row (bypassing the `UTCG` timestamp string column in GMAT and STK exports).
- Parses the remaining numeric columns into a 1-based `adcs::ml::Mat`.

## Algorithm Ported

1. Read `p1`, `p2`, `p3` with offsets `(1,0)`, `(1,1)`, `(1,1)`.
2. Scale `p3 = p3 / 1e6` (converting `mm` → `km` and `mm/s` → `km/s`).
3. For `i = 1 : 86400`:
   ```text
   err_x(i) = p3(i, 1) - p2(i, 1)
   err_y(i) = p3(i, 2) - p2(i, 2)
   err_z(i) = p3(i, 3) - p2(i, 3)
   ```
4. Export `(index, err_x_km, err_y_km, err_z_km)` to CSV (replacing MATLAB `plot(err_x)`, `plot(err_y)`, `plot(err_z)`) and print `max|err|` per axis.

## Original Quirks Preserved

1. **`clear clc` typo (line 3)**: In MATLAB, `clear clc` clears a variable named `clc` rather than executing `clear; clc`. Preserved as a documented comment (no-op in C++).
2. **`p1` is loaded but unused (line 5)**: Despite the header comment claiming to show the quality of the custom orbit propagator (`report_OP_RK4.csv`), `p1` is never referenced after loading. The active loop computes `p3 - p2` (STK minus GMAT), which agree to ~`1e-6 km` (~1 mm). Preserved verbatim (`p1` is still read and verified; `(void)p1` silences `-Wunused-variable`).
3. **86,400 vs. 86,401 samples (line 26)**: Both GMAT and STK files contain `86401` rows (`t = 0` through `t = 86400 s` inclusive), yet the MATLAB loop runs `for i = 1 : 86400`, omitting the final epoch `t = 86400 s`. Preserved verbatim.
4. **Dead variables `w_rad` and `phi` (lines 48, 52)**: `w_rad = 0.001078007612467` rad/s (mean motion for a 7000 km circular orbit) and `phi = 0` are assigned after the plot even though the circular-orbit comparison block that uses them (lines 50–82) is commented out. Preserved verbatim with `(void)` casts and the commented-out blocks reproduced as comments.

## Usage and Verification Output

```bash
./plotty [out_dir] [data_dir]
```

Default `out_dir` is `./out_plotty`; writes `<out_dir>/plotty_errors.csv`.

Observed summary on `Orbit 2- 2bd`:

- `max|err_x| = 3.856385e-07 km` (`~0.39 mm`)
- `max|err_y| = 1.014708e-06 km` (`~1.01 mm`)
- `max|err_z| = 1.250180e-06 km` (`~1.25 mm`)
