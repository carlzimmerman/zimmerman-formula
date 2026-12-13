# QW8_BAND_TOP — FROZEN CRITERIA

Lane `QW8_BAND_TOP`, qwen_4_push wave 2026-12-12. This file is committed **alone**, before this
folder holds any script, number, `.out` file or results JSON. It freezes the question, the
instrument, every acceptance bar, the grading rule, and the words. Nothing below may be re-barred
after a number is seen; a later contradiction is recorded in `DEPARTURES.md`, never silently
adjusted. `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**; footings are never pooled;
this lane adopts nothing and changes no gate word.

---

## 1 · The frozen question

`QW8_BAND_KAQUAL` established that Arm A's G2 band, re-derived in the record's own kernel
**K-AQUAL** (`mu(x) = x/(1+x)`, `nu(y) = (1+sqrt(1+4/y))/2`), has a computable **FLOOR**
(`1.161400` canonical / `1.189200` alt at the Amendment-10 base seeds) and **no TOP**, because
the record's PART C2 QUMOND two-body composition benchmark fails its own `q -> 0` control
(`0.2908` / `0.1057` against bars `0.01` / `0.05`) and does not converge under a resolution
change (`f_tm` sign flips; max relative change `2.643`).

This lane is the named next step (QW8_BAND_KAQUAL §9, step 1; QW8_KERNEL_ATTR §8): **build the
missing upper endpoint** — a two-body composition benchmark in K-AQUAL whose subtraction is
derived, not fitted — and, only if it passes its own controls, compute the K-AQUAL band TOP with
the record's Amendment-10 harness and grade the K-AQUAL asymptote
`1.177377079762465` canonical / `1.2128001984655021` alt (`QW8_EFE_ASYMPTOTE`) against the
resulting band, per footing.

The primary word is about the **TOP**:

- **TOP-COMPUTED** — the K-AQUAL benchmark passes every gate of §5 and the benchmark-corrected
  TOP exists and is above the FLOOR on both footings;
- **TOP-IMPOSSIBLE** — the benchmark cannot be built: gate C-B1 (`q -> 0`) or C-B2
  (resolution doubling) fails structurally, with the exact obstruction printed;
- **OPEN** — any other gating failure, a non-formed band on a footing, or a membership ambiguity
  under the frozen knife-edge rule of §7, with the exact step named.

The **grade** of the asymptote (`BAND-IN` / `BAND-OUT` / `OPEN`) is reported per footing beside
the word; it is not a gate word and is never pooled across footings.

---

## 2 · Frozen inputs and what is held fixed

- The band being rebuilt is the Amendment-10 band of `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py`
  (PART D/E), as kernel-abstracted by `QW8_BAND_KAQUAL/qw8bk_band.py` (HEAD `d9328aa353`,
  working-tree sha256 `a5d182e…072f978`). The whole harness — population, selection, errors,
  `N_PRE = 140000`, `N_KEEP = 30000`, master `400000`, seeds `4242` canonical / `4243` alt,
  battery `4242/1111/2222/3333/5555/7777`, `EDGES`, `VTCAP = 6.0`, `MINBIN = 80`,
  anchored-kappa `fit_gamma`, `GRID = 0.90…1.50` step `0.0025`, the debiasing control, the
  EFE-shape scale `yE` = the pipeline's own a0-line inversion (`1.464688270` canonical /
  `1.151321638` alt) — is **held fixed byte-for-byte** by importing the committed module.
- **Replaced, and only replaced:** `part_c2` — the two-body composition benchmark — by the
  derived monopole-subtracted benchmark of §3, and nothing else. The kernel is K-AQUAL
  throughout the production run.
- Harness-fidelity control C5 uses the **record's own** `part_c2` unchanged (the import's
  original function), because C5 asks whether the unmodified harness reproduces the four
  registered anchors `1.1614 / 1.1814 / 1.1917 / 1.2267`.
- Footings: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`; reported separately,
  never averaged, never mixed.
- The asymptote is the frozen `QW8_EFE_ASYMPTOTE` value
  `1.177377079762465` canonical / `1.2128001984655021` alt; the pipeline-banked-`a0`
  recomputation (`TA_of(f)["gamma_v"]`) is a second reading, reported beside.

---

## 3 · The benchmark: derived monopole subtraction (the method is frozen here)

Units: `G = 1`, `a0 = 1`, `M_tot = 1`; length unit `r_M = sqrt(G M_tot/a0)`. Two point masses
`M1 = M_tot/(1+q)`, `M2 = q M_tot/(1+q)` on the `z` axis at `z1 = -r0/2`, `z2 = +r0/2`, with
`r0 = sqrt(M_tot/y_tot)`. The Newtonian field is `g_N = g_1 + g_2` with
`g_i = -M_i (x - x_i)/|x - x_i|^3`.

QUMOND: `g = g_N + g_1^ph`, `grad^2 phi_ph = grad · [(nu(|g_N|/a0) - 1) g_N]`. The record's
quadrature uses

    S(x) = -dnu/dy(|g_N|) * (grad|g_N| · g_N)          (the record's sign convention: S = -div[(nu-1)g_N])

evaluated pointwise on a cylindrical grid, and the force at an on-axis point `z*`

    a_ph(z*) = -(1/2) ∫∫ S(rho,z) * (z* - z) rho / (rho^2 + (z* - z)^2)^(3/2) d rho dz .

**The derived subtraction.** For an isolated star `i` at `x_i`, `S_i` is the same expression
evaluated on the isolated field `g_i`; explicitly, with `s_i = |x - x_i|`,

    S_i(s_i) = -dnu/dy(M_i/s_i^2) * (2 M_i^2 / s_i^5) .

Decompose `S = S_1 + S_2 + S_res`, `S_res = S - S_1 - S_2`, pointwise. `S_res` is smooth at both
stars by construction. Then, by linearity of the integral and the shell theorem:

    a_ph(z_1) = +(nu(M_2/r0^2) - 1) M_2/r0^2 + ∫∫ S_res * Ker_z(z_1) d rho dz
    a_ph(z_2) = -(nu(M_1/r0^2) - 1) M_1/r0^2 + ∫∫ S_res * Ker_z(z_2) d rho dz

- the **self-cloud force** of star `i` at its own position is exactly zero (spherically
  symmetric density, shell theorem), and on a `z`-grid symmetric about `z_i` the discretized
  integral is exactly zero to machine precision (§5 C-B5);
- the **other star's isolated cloud** is spherically symmetric about its own centre, so its
  force at star `i` is exactly `(nu(M_j/r0^2) - 1) M_j/r0^2` (attractive; sign toward the other
  star);
- what remains, `S_res`, carries the genuinely two-body part (the external-field response of
  each cloud) and has no point singularity at either star, so the quadrature converges.

No parameter, amplitude, clip or correction is fitted anywhere: the decomposition is exact
algebra on the record's own `S`, and the only free choices are the numerical grid range and
resolution fixed in §4.

The relative-force excess and the benchmark factor follow the record's definitions:

    eps_ex  = [M_tot/r0^2 + (a_ph(z_1) - a_ph(z_2))] / (M_tot/r0^2) - 1
    eps_tm  = nu(y_tot) - 1
    f_tm(y) = median_{q in (0.3,0.5,0.7,1.0)} [ eps_tm / eps_ex ] ,  clipped at 1.0

---

## 4 · Frozen instrument and grid

- Cylindrical grid per star: `rho` log-spaced `[inner*r0, rmax]`, `z` log-spaced
  `[-rmax, rmax]` about the star, `inner = 1e-5`, `rmax = 3e3 * max(r0, 1)`.
  The inner cut is chosen by scale: the small star's near-zone transition is at
  `sqrt(q) r0`, i.e. `1e-3 r0` at the `q -> 0` control; `1e-5` resolves it. (= the record's
  `1e-3` inner cut relies on a numerical cancellation and is not used.)
- Production resolution `480 x 960` (rho x z). Convergence pair `480 x 960` vs `960 x 1920`.
- `y_tot` benchmark rows: `Y_BENCH = [3.162, 5.62, 10.0, 17.8, 31.6]`; `q` set
  `(0.3, 0.5, 0.7, 1.0)`; `q -> 0` control `q = 1e-6` at `y = 1` and `y = 10`.
- Both kernels run through the **same code**: K-AQUAL is the production kernel; K-ROUTEA
  (`nu = 1/(1-e^{-sqrt y})`) is the record-fidelity control.
- The benchmark is computed **before** any band or top number, and the drive must abort to
  TOP-IMPOSSIBLE if C-B1 or C-B2 fails — no band number may be quoted from a failed benchmark.

---

## 5 · Benchmark gates (all must pass before the TOP is quoted)

| id | gate | bar | why this bar |
|---|---|---|---|
| C-B1 | `q -> 0` control in K-AQUAL: `|(1+eps_ex)/nu(y_tot) - 1|` at `q = 1e-6`, `y = 1` and `y = 10` | `< 0.01` at `y=1`, `< 0.05` at `y=10` | the record's own PART C2b bars, unchanged |
| C-B1R | the identical code on K-ROUTEA passes the same two bars | same | proves the instrument is not kernel-cooked |
| C-B2 | resolution doubling: `F_TM(480x960)` vs `F_TM(960x1920)` | max row-level `|dF|/|F| < 0.05`, same sign on all 20 rows, all finite; medians change `< 0.02` | a benchmark claiming convergence for a long-range kernel must be far tighter than the record's 20 % C2 bar; 5 % is the declared benchmark-quality bar |
| C-B3 | Route A fidelity: this benchmark's K-ROUTEA medians at `480x960` vs the record's printed medians `1.595, 1.679, 1.739, 1.694, 1.409` | max `|d| <= 0.03` | ~2 % of the printed values; the record's docstring range is `1.4-1.7` |
| C-B4 | deep-MOND limit: `f_tm(y=1e-3)` vs the analytic total-mass factor `1/a_ex(q)` from the record's `deep_factors(q)`, for `q = 0.3` and `1.0`, both kernels | `|ratio - 1| <= 0.02` | both kernels must approach the same kernel-independent deep-MOND two-body force |
| C-B5 | self-cloud discretization: isolated cloud of a unit mass at its own centre on its centred production grid | `|a_self| <= 1e-12` (units `M/r0^2`) both kernels | the shell-theorem zero must be exact in the discretization |
| C-B6 | deep-MOND composition sanity | per-star `1.68-1.82`, total-mass `1.24-1.29` (record C2a) | kernel-independent closed form |
| C-B7 | positivity: all 20 `f_tm` rows finite and positive; medians `> 1` after clipping | as stated | a sign change is a failure, never clipped away |
| C-B8 | box/inner robustness: `rmax` `3e3 -> 1e4 r0` and `inner` `1e-5 -> 1e-4 r0` at probes `(y,q) = (10,0.3), (10,1.0), (3.162,0.5), (31.6,0.7)`, both kernels | max relative change `< 0.05` | the residual's `1/r^2` tail must not make the result box-dependent |

Harness gates, run from the imported module and gating the band:

- **C5 harness fidelity** (first kill): the unmodified Route-A harness reproduces the four
  registered anchors to `1e-4`;
- **C-V2** isolated-MOND solver limit `<= 5e-3`; **C-V3** saturation vs the analytic tensor as
  written (`1e-3/1e-2` axes, max angular `<= 0.02`); **C-V4** half-resolution re-solve
  `<= 5e-3`;
- **C1** kernel identity (sympy residuals `0`, inversion round-trip `<= 1e-12`, FD `<= 1e-6`);
  **C7** pair-sample identity (bit-equal arrays, same seed); **C9** interior-argmin guard.

`C6` (estimator null) and `C10` (measured-pairs reproduction) are recorded as **information
only**, not gating: QW8_BAND_KAQUAL established that their literal bars are contradicted by
the record's own accepted construction (its D2/D3). The gating control for the estimator is C5.

---

## 6 · Band computation (frozen)

Run `qw8bk_band.compute_run("kaqual", battery_on=True)` with `part_c2` replaced by §3. The
base-seed results (`4242` canonical, `4243` alt) define the registered endpoints:

- **FLOOR** `L` = total-mass composition, base seed;
- **TOP** `U` = benchmark-corrected composition, base seed;
- **band** = `[min(L,U), max(L,U)]` on each footing; the band is **formed** on a footing iff
  `U > L`. Footings are reported separately; nothing is pooled.
- The 6-seed battery gives centre ± rms **beside** the band (not an endpoint), exactly as in
  Amendment 10 / QW8_BAND_KAQUAL.
- The estimator returns `gamma_hat` on the record's grid (`0.0025` quantum). The registered
  endpoints are the grid values; a parabolic continuous vertex of the corrected-grade `chi2` is
  reported as a **declared diagnostic only**, never as the band endpoint.
- FLOOR and TOP carry the harness's `sigma_fit`; every comparison quotes the margin in absolute
  units and in `sigma` of the relevant endpoint.

---

## 7 · Grading rule and words

Per footing, with `gamma_v` the frozen asymptote and `[L,U]` the base-seed band:

- **INSIDE** iff `L <= gamma_v <= U`; **OUTSIDE** otherwise; margins to both endpoints are
  printed (`gamma_v - L`, `gamma_v - U`) and expressed in `sigma_floor` / `sigma_top`.
- **Knife-edge rule:** the word is **OPEN** if the frozen asymptote and the pipeline-banked-`a0`
  recomputation give different membership on either footing.
- The **word** of the lane is then: **TOP-COMPUTED** if C-B1..C-B8 and C5 pass and `U > L` on
  both footings; **TOP-IMPOSSIBLE** if C-B1 or C-B2 fails (exact obstruction printed; no band
  number quoted); **OPEN** otherwise, with the exact failing gate or missing step named.
- The asymptote grade (`BAND-IN` on both footings / `BAND-OUT` on both / `OPEN` if one in and
  one out) is reported beside the word. It is not a gate word; the lane changes no record word.
- "Inside" is always a statement about central values. A margin smaller than one `sigma` is
  printed as such; the sigma is never used to move the endpoint.

---

## 8 · First kill and failure rules

The **first kill is C5**: if the unmodified harness does not reproduce the four registered
anchors to `1e-4`, every K-AQUAL band number is void and the lane reports the failure, not a
band. The **second kill is C-B1**: a benchmark that fails its own `q -> 0` control cannot
furnish a TOP, by the record's own C2b rule. The **third kill is C-B2**: a benchmark that does
not settle under resolution cannot furnish a TOP, by QW8_BAND_KAQUAL's own finding. Any other
failed gate voids the number it guards and moves the word to OPEN. A negative result is a
deliverable; an invented pass is the one fatal error.

---

## 9 · Twins and control

Each twin asserts a deliberately **false** statement, prints the computed numbers that
contradict it, and exits 1. A twin that passes means these criteria are wrong and must be
declared in `DEPARTURES.md`.

| twin | false assertion |
|---|---|
| T1 | "the record's un-subtracted PART C2 quadrature is valid in K-AQUAL" |
| T2 | "the K-AQUAL `f_tm` equals the Route A `f_tm` to 10 %" |
| T3 | "the K-AQUAL band equals the K-ROUTEA band to `1e-4` on both footings" |
| T4 | "the benchmark correction is a no-op: the TOP equals the FLOOR" |
| T5 | "the self-cloud quadrature is negligible at star 1 in K-AQUAL (< 1 % of the phantom force)" |
| T6 | "the K-AQUAL band has no TOP" (the QW8_BAND_KAQUAL conclusion, now falsified if this lane succeeds) |

`control` mode reruns the `q -> 0` control and one resolution probe and must exit 0. It is the
passing counterpart of the twins.

---

## 10 · Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone first), `REPORT.md`, `DEPARTURES.md`,
`SOURCES.md`, `qw8bt_bench.py`, `qw8bt.out`, `QW8_BAND_TOP_results.json`, `twins/twin_T1..T6.out`.
Scratch stays in `_scratch/` and is not committed. Every number in the report is reproducible by
`python3 qw8bt_bench.py derive`; twins by `python3 qw8bt_bench.py twin T1..T6`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
