# QUEST: `apps/quest_main.cpp` and `adcs::Quat_QUEST`

| | |
|---|---|
| Original | `matlab_original/quest_main.m`, a verbatim copy of PDR_Second_Draft_ADCS.pdf, Appendix 8.1 (pp. 53-54) |
| Port | `apps/quest_main.cpp` (line for line, QUEST written inline as in the script) |
| Reconstructed | `Quat_QUEST(b1,b2,r1,r2)` in `include/adcs/determination.hpp` and `src/determination/quat_quest.cpp` |
| Inputs | the MATLAB workspace (`docs/workspace.md`): generated substitute data, or the team's CSVs |
| Run | `quest_main [out_dir=./out_quest_main] [workspace_csv_dir]` |

## 1. The problem: Wahba's problem

Two sensors each give a direction in the **body** frame:

* `b1`: the magnetometer (TAM) reading of the geomagnetic field,
* `b2`: the sun-sensor reading of the Sun direction.

Models give the same two directions in the **inertial** (ECI) frame:

* `r1`: the field from WMM,
* `r2`: the Sun from an ephemeris.

We want the rotation matrix `A` (inertial to body) that best explains the measurements. Wahba (1965) stated this as minimising

    L(A) = 1/2 * sum_i a_i |b_i - A r_i|^2 ,   A orthogonal, det A = +1.

`a_i` are weights. The script uses `a1 = a2 = 0.5`, so both sensors count equally and the weights sum to 1.

Minimising L is the same as maximising `trace(A B')` with the **attitude profile matrix**

    B = sum_i a_i b_i r_i'          (quest_main.m line 36:  B = (a1*b1*r1')+(a2*b2*r2'))

Written as a quaternion problem, this is Davenport's result: the optimal quaternion is the eigenvector of the 4x4 matrix

    K = [ S - s I   z ]      S = B + B',  s = tr(B),
        [   z'      s ]      z = [B23-B32; B31-B13; B12-B21]

that belongs to its **largest** eigenvalue `lambda_max`. With noise-free data, `lambda_max = a1 + a2 = 1`.

## 2. Why QUEST?

PDR §4 sorts the deterministic methods into two families:

* matrix methods: TRIAD, Markley's SVD, FOAM;
* quaternion methods: Davenport's q-method, QUEST, ESOQ, ESOQ2.

It picks the quaternion family because it is "computationally less demanding and almost as robust as SVD". Within that family:

* Davenport's q-method needs a full 4x4 symmetric eigen-decomposition. That is too heavy for a small on-board computer (OBC).
* **QUEST** (Shuster 1981) gets only `lambda_max`, as a root of the scalar characteristic polynomial, using a few Newton steps started at the sum of the weights. It then builds the eigenvector in closed form with a 3x3 adjugate. Both steps are cheap and need no iteration over matrices.
* TRIAD trusts the first vector exactly and uses the second only to fix the roll about it. QUEST weights both vectors.
* QUEST outputs a quaternion directly, and the MEKF (`docs/murrell_mekf.md`) needs a quaternion to start from. That is why the MEKF calls `Quat_QUEST` at `T==1`.

The team's comparison (Algorithm.docx) gives the same accuracy for all four quaternion methods: 0.0317 deg RMS. The run times were QUEST 0.145 s, q-method 0.120 s, ESOQ 0.157 s and ESOQ2 0.151 s.

## 3. Characteristic polynomial: how `v2, v3, v4` map onto the PDR's `a, b, c, d`

The PDR writes the QUEST characteristic polynomial as

    Psi(lambda) = lambda^4 - (a+b) lambda^2 - c lambda + (a b + c s - d)
    a = s^2 - tr(adj S),  b = s^2 + z'z,  c = det S + z'Sz,  d = z'S^2 z

The listing uses its own names. Expanding the PDR coefficients term by term gives:

| listing (line) | expression in the code | PDR |
|---|---|---|
| `X=det(S)*inv(S)` (40) | `adj(S)`, valid when S is invertible | |
| `k=trace(X)` (41) | `tr(adj S)` | |
| `mz` (42) | `z'z` | |
| `v2 = k-2*((trace(B))^2)-mz` (43) | `tr adj S - 2s^2 - z'z` | **`-(a+b)`** |
| `v3 = z'*S*z+det(S)` (44) | `z'Sz + det S` | **`c`** |
| `v4 = k*(-(s^2)-mz)+s^4+s^2*mz+s*(z'Sz+det S)-z'*S*S*z` (45) | `(s^2 - k)(s^2 + z'z) + c s - d` | **`ab + cs - d`** |

So the code's `f = max^4 + v2*max^2 - v3*max + v4` is exactly `Psi_QUEST(lambda)` with `lambda = max`. Its derivative is `df = 4 max^3 + 2 v2 max - v3`.

## 4. Newton iteration and the quaternion

    max=1;                         % lambda0 = a1 + a2 = 1
    for i=1:10
        f  = max^4 + v2*max^2 - v3*max + v4;
        df = 4*max^3 + 2*v2*max - v3;
        max = max - f/df;
    end

`lambda_max` sits just below `sum a_i = 1`, so Newton started at 1 converges within one or two steps for 0.1 % noise. The ten steps are a fixed count with no convergence test (quirk Q5).

The eigenvector then follows from the classical Shuster form:

    rho = lambda_max + tr(B)
    q   ∝ [ adj(rho I - S) z ;  det(rho I - S) ]        (lines 53-57)

The adjugate is computed as `det(M)*inv(M)`. The PDR text gives the equivalent alpha/gamma/X form:

    alpha = lambda^2 - s^2 + tr adj S,  gamma = alpha (lambda + s) - det S,
    X = (alpha I + (lambda - s) S + S^2) z,  q = [X; gamma] / sqrt(gamma^2 + |X|^2)

By Cayley-Hamilton, `adj(rho I - S) = alpha I + (lambda - s) S + S^2` and `det(rho I - S) = gamma`, so the two forms give the same quaternion. The code uses the det*inv form.

The PDR also says that for two observations "the characteristic equation has a closed solution" (it prints `lambda_max = sqrt(a1^2 + a2^2 + 2 a1 a2 [...])`). The listing does **not** use that formula; it still runs Newton. This is kept.

### Conventions

* The quaternion is scalar-last, `q(4)` = scalar part.
* `A(q)` is the listing's matrix, written with a trailing transpose (Markley and Crassidis' `A(q)`, inertial to body). It is `adcs::attitude_matrix`.
* With these conventions, `b = A(q) r` for the QUEST quaternion. The test checks this to 1e-15.

## 5. `Quat_QUEST` (RECONSTRUCTED)

The MEKF calls `q=Quat_QUEST(b1_meas,b2_meas,r1,r2)`. The team's `Quat_QUEST.m` is not in the library, so it was rebuilt as exactly the inline core of `quest_main.m` (lines 12-13 and 36-57), moved into a function:

* the same weights, `a1 = a2 = 0.5`;
* the same `B`, `z`, `S`, and `adj` through `det*inv`;
* the same `k, mz, v2, v3, v4`;
* 10 Newton steps from 1;
* the same `rho`, `adj(rho I - S) z`, and normalised `q`.

The MATLAB variable `max` shadows the builtin `max()`. In C++ it is renamed `max_`. Inputs are not re-normalised, because the caller already does that, as in the script.

**Assumption:** the lost function used the same weights as the only QUEST printed in the PDR. If it used others, only the MEKF's initial quaternion changes.

## 6. The Monte-Carlo script (`quest_main.m`), ported line for line

* There are 1000 runs (`alpha`), each 600 one-second steps (`t`). The column counter `T` runs alongside `t` and is always equal to it.
* Every step draws 12 `rand` values, left to right, in the listing's order: `e_r1`(3), `e_r2`(3), `e_b1`(3), `e_b2`(3). C++ braced lists are evaluated left to right, and `ml::rand()` is the bit-exact MATLAB default stream. A fresh MATLAB session with the same workspace therefore sees the same noise.
* Noise: `X.*[(2*rand-1)*0.001; ...]` means each component gets **multiplicative** uniform noise of ±0.1 %, applied before normalising.
* Error metric: `theta(t) = acosd(dot(A*Area(:,1,T), Area_Body(:,1))/norms)`, the pointing error of face 1.
* Per-run RMS: `sqrt(sum_{T>10} theta^2 / 590)`. `AVG_RMS = sum(Av_thetaMat)/1000`.
* Timing: `time_QUEST(M)=toc` with a single `tic` before the loops.

## 7. Original quirks preserved

Each is marked `// ORIGINAL QUIRK` in the code.

| # | Quirk | Effect |
|---|---|---|
| Q1 | One `tic` before the outer loop; `time_QUEST(M)=toc` each run | `time_QUEST` is **cumulative**: entry M is the time for runs 1..M, not for run M |
| Q2 | `sum_theta` skips `T<=10`, divided by the literal `590` | correct for 600 steps, wrong if the loop length changes |
| Q3 | two counters `t` and `T` | always equal; kept |
| Q4 | variable `max` shadows the builtin | renamed `max_` |
| Q5 | 10 fixed Newton steps, no convergence test; adjugate as `det*inv` (NaN/Inf if singular) | negligible cost, kept |
| Q6 | noise is multiplicative on raw components (`.*`), not additive on the unit vector | a near-zero component gets almost no noise; the MEKF script adds noise instead |
| Q7 | the error metric is the angle of ONE face normal (face 1, +x here) | blind to rotation about that normal, which under-reports the 3-axis error |
| Q8 | `theta`/`time` are not cleared between runs | no effect: all 600 entries are overwritten each run |
| Q9 | the PDR's two-observation closed-form `lambda_max` is not used | Newton is used instead |

## 8. Results

These come from the substitute workspace (`docs/workspace.md`), built with `-O2`:

    AVG_RMS            = 0.030733 deg   (team result: 0.0317 deg)
    per-run RMS range  = [0.028407, 0.033632] deg over 1000 runs
    time_QUEST(end)    = ~0.88 s total for 600000 QUEST solutions (~1.5 us each)
    time_QUEST(1)      = ~0.0009 s  (one 600-step run)

* `AVG_RMS` agrees with the team's 0.0317 deg to about 3 %. The rest of the gap is expected from the different orbit and attitude data: our workspace is a substitute, and the field/Sun geometry over the first 600 s is not the team's.
* The team's "0.145 s" is not comparable. It is a MATLAB time with unknown scope (possibly `time_QUEST(1)` or a different run length).
* The ported C++ is not bit-identical to MATLAB's LAPACK `inv`/`det`. The rand stream is bit-exact, but results agree only to rounding.

Output files in `out_dir`:

* `theta_last_run.csv`: `time, theta_deg` for the last run, matching the commented `%plot(time,theta)`.
* `monte_carlo.csv`: `M, Av_thetaMat_deg, time_QUEST_cumulative_s`.
