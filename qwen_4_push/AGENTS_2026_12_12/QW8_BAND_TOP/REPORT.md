# QW8_BAND_TOP — REPORT

Lane `QW8_BAND_TOP`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed
**alone** as `8bd95e50bd` before this folder held any script, number, `.out` or results JSON.
Run: `python3 qw8bt_bench.py derive` → `qw8bt.out` + `QW8_BAND_TOP_results.json` (exit 0,
wall 139.0 s, one process, `/usr/bin/python3` 3.9.6, numpy 1.26.2; the imported harness is
`qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/qw8bk_band.py`, sha256 `a5d182e…072f978`,
held byte-for-byte). Twins: `python3 qw8bt_bench.py twin T1..T6`, each exit 1; control:
`python3 qw8bt_bench.py control`, exit 0. **Information only: adopts nothing; changes no gate
word.** `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings never pooled; every
number below is per footing.

---

## 1 · The word

**WORD: TOP-COMPUTED.**
**GRADE: BAND-IN on both footings, at the record's base-seed band endpoints.**

The K-AQUAL two-body composition benchmark was built, passes its own `q -> 0` control
(`0.000593` at `y=1`, `0.000117` at `y=10` against the record's `0.01` / `0.05` bars), converges
under resolution doubling (`0.17 %` max row change, 480×960 → 960×1920), and reproduces the
record's own printed Route A `f_tm` rows to `0.0131`. With it, the record's Amendment-10 harness
forms the missing K-AQUAL band TOP on both footings:

| | canonical | alt |
|---|---|---|
| **K-AQUAL FLOOR** (total-mass, base seed `4242`/`4243`) | **`1.161400`** ± `0.016250` | **`1.189200`** ± `0.016250` |
| **K-AQUAL TOP** (benchmark-corrected, base seed) | **`1.181400`** ± `0.016250` | **`1.224200`** ± `0.020000` |
| **K-AQUAL BAND** `[floor, top]` | **`[1.161400, 1.181400]`** | **`[1.189200, 1.224200]`** |
| band width | `0.020000` | `0.035000` |
| 6-seed floor centre ± rms (beside, not the endpoint) | `1.162233` ± `0.011475` | `1.195450` ± `0.009585` |
| 6-seed top centre ± rms (beside) | `1.186817` ± `0.014613` | `1.228367` ± `0.007188` |
| registered K-ROUTEA band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` |
| shift, K-AQUAL − K-ROUTEA (floor / top) | `+0.000000` / `+0.000000` | `−0.002500` / `−0.002500` |
| frozen asymptote `gamma_v` | `1.177377080` | `1.212800198` |
| **position** | **INSIDE** | **INSIDE** |
| above the floor | `+0.015977` (`0.98` σ_floor) | `+0.023600` (`1.45` σ_floor) |
| below the top | `−0.004023` (`0.25` σ_top) | `−0.011400` (`0.57` σ_top) |
| asymptote at the pipeline's banked `a0` | `1.177377082`, INSIDE | `1.212591132`, INSIDE |
| continuous vertex of the corrected `chi2` (diagnostic, not the endpoint) | `1.182142` | `1.224609` |

So the grade that `QW8_BAND_KAQUAL` could not read now reads two-sidedly: in the record's own
kernel, with a benchmark that passes its own controls, the K-AQUAL asymptote `1.177377 / 1.212800`
lies **inside** the K-AQUAL band on **both** footings. The canonical membership is marginal
(`0.25` σ_top below the top, `0.98` σ_floor above the floor, and one of six battery seeds puts the
top below the asymptote); the alt membership is comfortable (`0.57` σ_top, all six battery seeds
inside). §6 states this robustness with the numbers; it is not a hidden qualification of the word.

**Number provenance.** Every number in the table is produced by `qw8bt_bench.py derive` and stored
in `QW8_BAND_TOP_results.json`; the asymptote is `QW8_EFE_ASYMPTOTE` W1 (`w = 1/3`, its frozen
`1.177377079762465 / 1.2128001984655021`); the harness is `QW8_BAND_KAQUAL` (Amendment 10's
construction). The exact hypothesis set is H1-H5 in §2.

---

## 2 · The benchmark: the derived monopole subtraction

### 2.1 Hypothesis set

- **H1 — kernel.** K-AQUAL: `mu(x) = x/(1+x)`, `nu(y) = (1+sqrt(1+4/y))/2`; derived from the
  record's form B law `g^2/(a0+g) = g_N` and its action/lattice/solver chain (QW8_KERNEL_ATTR
  §§2, five record statements). `a0 = 1`, `G = 1`, `M_tot = 1` in the benchmark.
- **H2 — instrument.** The derived monopole subtraction of §2.2, production grid `480 × 960`
  (`rho × z`), `inner = 1e-5 r0`, `rmax = 3e3 max(r0,1)`, `q in {0.3,0.5,0.7,1.0}`,
  `Y_BENCH = [3.162, 5.62, 10.0, 17.8, 31.6]`, `q -> 0` control `q = 1e-6` at `y = 1, 10`.
- **H3 — harness.** Amendment-10's frozen population/selection/error model, `N_PRE = 140000`,
  `N_KEEP = 30000`, master `400000`, seeds `4242/4243`, battery `4242/1111/2222/3333/5555/7777`,
  `EDGES`, `VTCAP`, `MINBIN`, anchored-kappa `fit_gamma`, `GRID` step `0.0025`, the debiasing
  control, `yE` held at the pipeline's a0-line inversion (`1.464688270` canonical /
  `1.151321638` alt). Only `part_c2` is replaced.
- **H4 — asymptote.** `QW8_EFE_ASYMPTOTE` W1: `sqrt((B_par + 2 B_perp)/3)` with
  `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)`, at `x_e = 1.9`; no free parameter.
- **H5 — footings.** Canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`; never pooled.

### 2.2 The derivation (no fitted parameter)

The record's PART C2 quadrature evaluates the QUMOND phantom source

    S(x) = -dnu/dy(|g_N|) (grad|g_N| . g_N),        [the record's sign: S = -div((nu-1) g_N)]

pointwise on a cylindrical grid, and the force at an on-axis point `z*`

    a_ph(z*) = -(1/2) INT INT S(rho,z) (z* - z) rho / (rho^2 + (z* - z)^2)^(3/2) d rho dz.

For an isolated star `i` at `x_i`, the same expression evaluated on `g_i` is, with
`s_i = |x - x_i|`,

    S_i(s_i) = -dnu/dy(M_i/s_i^2) * (2 M_i^2 / s_i^5).

Decompose `S = S_1 + S_2 + S_res`, `S_res = S - S_1 - S_2`, pointwise. `S_res` is smooth at both
stars: near star `i`, the singular part of `(nu(|g|)-1)g` is exactly the isolated cloud because
`g = g_i +` smooth. Then, by linearity of the integral and the shell theorem,

    a_ph(z_1) = +(nu(M_2/r0^2) - 1) M_2/r0^2 + INT INT S_res Ker_z(z_1) d rho dz
    a_ph(z_2) = -(nu(M_1/r0^2) - 1) M_1/r0^2 + INT INT S_res Ker_z(z_2) d rho dz

- the **self-cloud force** of star `i` at its own position is exactly zero (spherically symmetric
  density; shell theorem), and on a `z`-grid symmetric about `z_i` the discretized integral is
  zero to machine precision (C-B5: `8.9e-16` K-AQUAL, `1.1e-16` Route A);
- the **other star's isolated cloud** is spherically symmetric about its own centre, so its force
  at star `i` is exactly `(nu(M_j/r0^2) - 1) M_j/r0^2`, attractive;
- what remains, `S_res`, carries the genuinely two-body part (the external-field response of each
  cloud) and has no point singularity at either star, so the quadrature converges.

Nothing is fitted: the decomposition is exact algebra on the record's own `S`; the only free
choices are the numerical grid range and resolution fixed in the criteria. The result is a
`f_tm(y) = median_q [(nu(y) - 1) / eps_ex]`, clipped at 1.0, exactly the record's definition.

### 2.3 Why the record's own quadrature failed in K-AQUAL

The record's grid is symmetric about the **centre of mass**, not about each star. The isolated
cloud of the star being asked about is therefore sampled asymmetrically, and its discretized
self-force is **not** zero. At `q = 1e-6`, `y = 10`, the record-grid self-force at star 1 is

| | record grid (CoM-symmetric, inner `1e-3 r0`) | star-centred grid (this lane) |
|---|---|---|
| K-AQUAL | `+1.136666` (1.24× the single-star phantom force `F1 = 0.916080`) | `+8.9e-16` |
| K-ROUTEA | `+6.6e-07` (0.00× its `F1 = 0.442002`) | `+1.1e-16` |

In K-ROUTEA the spurious self-term is small and the record's `q -> 0` control passes by a benign
cancellation. In K-AQUAL the phantom source is long-range (`nu - 1 ~ 1/sqrt(y)`), the self-term is
large, and the cross term does not cancel it: the record's own C2 returns `0.2908 / 0.1057`
against the `0.01 / 0.05` bars and its `f_tm` rows sign-flip under resolution (max relative change
`2.643`). That is the obstruction `QW8_BAND_KAQUAL` named; the derived subtraction removes it.

A second, independent defect of the record grid is the near-zone scale: the small star's MOND
transition is at `sqrt(q) r0 = 1e-3 r0` for the `q = 1e-6` control, exactly the record's inner
cut. The production instrument uses `inner = 1e-5 r0`, resolving it; the same code at the record's
`1e-3` cut fails the `q -> 0` control at `1.7-1.8 %` even with the subtraction (DEPARTURES D1).

---

## 3 · The benchmark's own controls (C-B1 … C-B8)

| id | control | K-AQUAL | K-ROUTEA | bar | verdict |
|---|---|---|---|---|---|
| C-B1 | `q -> 0`, `|exact/nu - 1|` at `y=1` / `y=10` | `0.000593` / `0.000117` | `0.000500` / `0.000067` | `0.01` / `0.05` | **PASS** |
| C-B2 | resolution `480×960` vs `960×1920`, max row rel change; same sign | `0.001734`; `True` | `0.006260`; `True` | `0.05`; same sign | **PASS** |
| C-B3 | Route A medians vs the record's printed `1.595, 1.679, 1.739, 1.694, 1.409` | — | max `|d| = 0.013054` | `0.03` | **PASS** |
| C-B4 | deep-MOND `f_tm(1e-3)` vs `1/a_ex(q)`, `q = 0.3, 1.0` | `+0.44 %, +0.46 %` | `+0.44 %, +0.46 %` | `2 %` | **PASS** |
| C-B5 | self-cloud quadrature at its own centre | `+8.9e-16` | `+1.1e-16` | `1e-12` | **PASS** |
| C-B6 | deep-MOND factors (record C2a) | per-star `1.685-1.811`, total-mass `1.241-1.280` | same | `1.68-1.82` / `1.24-1.29` | **PASS** |
| C-B7 | all 20 `f_tm` rows finite, positive; medians `>1` | yes | yes | as stated | **PASS** |
| C-B8 | box/inner: `rmax 3e3 -> 1e4`, `inner 1e-5 -> 1e-4`, 8 probes | max `0.005542` | max `0.005542` | `0.05` | **PASS** |

The `q -> 0` control at `0.059 % / 0.012 %` is far inside the record's bars (17× and 427×).
The benchmark is also validated where an analytic answer exists: at `y = 1e-3` the kernel-dependent
`f_tm` approaches the kernel-independent deep-MOND total-mass factor `1/a_ex(q)`
(`1.2415` at `q=0.3`, `1.2803` at `q=1.0`) to `0.44-0.46 %` in **both** kernels. That is a
non-trivial check of the full nonlinear two-body force, not only of the subtraction.

**Record-fidelity of the same code on Route A** (the control that the instrument is not cooked):

| `y_tot` | 3.162 | 5.62 | 10.0 | 17.8 | 31.6 |
|---|---|---|---|---|---|
| record printed medians | `1.595` | `1.679` | `1.739` | `1.694` | `1.409` |
| this benchmark, Route A, 480×960 | `1.597295` | `1.684114` | `1.740446` | `1.707054` | `1.413746` |
| this benchmark, Route A, 960×1920 | `1.596069` | `1.680276` | `1.740873` | `1.696361` | `1.411317` |

At the production resolution the largest deviation is `0.0131` at `y = 17.8` (0.8 %); at the
doubled resolution it is `0.0024`. The record's own quadrature in the same harness gives its
printed rows exactly (C5's Route-A run), so the two instruments agree on what `f_tm` means.

The full gating run is **17/17**: the ten C-B checks above plus C5 (four registered anchors to
`1.6e-15`), C-V2 (`1.09e-03 / 4.94e-03`, bar `5e-3`), C-V3 (max angular `0.39 % / 0.47 %`, bar
`2 %`), C-V4 (`0.16 %`, bar `5e-3`), C1 (sympy `0/0`, round-trip `2.33e-15`, FD `1.60e-09`), C7
(`66,969` pairs, 12 arrays bit-equal) and C9 (all fits in `[1.0989, 1.2367]`). The captured lines
are in `qw8bt.out`.

---

## 4 · The K-AQUAL `f_tm` table

Medians over `q = 0.3, 0.5, 0.7, 1.0` of `f_tm(y) = eps_totmass / eps_exact`:

| `y_tot` | 3.162 | 5.62 | 10.0 | 17.8 | 31.6 |
|---|---|---|---|---|---|
| K-AQUAL, 480×960 (**production**) | `1.441021` | `1.454747` | `1.459697` | `1.464636` | `1.463021` |
| K-AQUAL, 960×1920 | `1.440238` | `1.452827` | `1.459656` | `1.462097` | `1.461983` |
| K-ROUTEA, 480×960 | `1.597295` | `1.684114` | `1.740446` | `1.707054` | `1.413746` |

Per-`q` rows (K-AQUAL, 480×960), `q = 0.3 / 0.5 / 0.7 / 1.0`:

| `y_tot` | rows |
|---|---|
| 3.162 | `1.38955 / 1.43162 / 1.45042 / 1.45774` |
| 5.62 | `1.40026 / 1.44603 / 1.46346 / 1.46955` |
| 10.0 | `1.40584 / 1.45037 / 1.46902 / 1.47654` |
| 17.8 | `1.40882 / 1.45624 / 1.47304 / 1.47891` |
| 31.6 | `1.40938 / 1.45242 / 1.47362 / 1.48226` |

The K-AQUAL table is smooth, single-signed and nearly flat (`1.441-1.465`), unlike the record's
K-AQUAL rows (`+0.161, −0.693, +0.316, +0.138, −0.162`). The two kernels' `f_tm` differ by up to
`16.1 %` (twin T2), which is why the benchmark has to be run in the kernel it is used in.

---

## 5 · The K-AQUAL band

The record's harness, with only `part_c2` replaced, gives the base-seed band in §1. The 6-seed
battery, per footing (base-seed endpoint first, battery values beside):

| footing | grade | seeds `4242 / 1111 / 2222 / 3333 / 5555 / 7777` | centre ± rms |
|---|---|---|---|
| canonical | FLOOR | `1.161400 1.171400 1.156400 1.163900 1.143900 1.176400` | `1.162233 ± 0.011475` |
| canonical | TOP | `1.181400 1.193900 1.178900 1.191400 1.166400 1.208900` | `1.186817 ± 0.014613` |
| alt | FLOOR | `1.189200 1.181700 1.206700 1.204200 1.191700 1.199200` | `1.195450 ± 0.009585` |
| alt | TOP | `1.224200 1.219200 1.236700 1.236700 1.229200 1.224200` | `1.228367 ± 0.007188` |

**The band is nearly the K-ROUTEA band.** The canonical floor and top are identical to the
registered `1.161400 / 1.181400` (both shifts `+0.000000`); the alt floor and top are one grid
quantum (`0.0025`) below the registered `1.191700 / 1.226700`. This is a stronger statement than
`QW8_BAND_KAQUAL` could make: it is not only the floor that is kernel-independent at the frozen
`N`; the benchmark-corrected **top** is too, once the benchmark is computed correctly. The reason
is the balance of two effects: the K-AQUAL `f_tm` is smaller than Route A's (less correction of the
total-mass overshoot), while the K-AQUAL total-mass response at the same `y` is larger; the fitted
corrected `gamma_hat` lands on the same grid point canonical and one step lower alt.

**Grid quantisation.** The estimator returns `gamma_hat` on the record's grid (`0.0025` quantum);
the endpoints are those grid values by construction (Amendment 10's own convention). The parabolic
vertex of the corrected-grade `chi2`, debiased identically, is

| | continuous vertex | grid endpoint | grid − vertex |
|---|---|---|---|
| canonical | `1.182142` | `1.181400` | `−0.000742` |
| alt | `1.224609` | `1.224200` | `−0.000409` |

The continuous vertex is a **declared diagnostic only** (FROZEN_CRITERIA §6), never the band
endpoint; it confirms that the grid quantum, not a physical half-step, is what separates the
numbers. Against the continuous vertices the asymptote margins become `−0.004765` canonical and
`−0.011809` alt; both still inside.

---

## 6 · The grade, per footing, and its robustness

**Canonical.** `1.177377080` is inside `[1.161400, 1.181400]`: `+0.015977` above the floor
(`0.98` σ_floor) and `−0.004023` below the top (`0.25` σ_top). At the pipeline's banked `a0` the
recomputation `1.177377082` gives the same membership and the same margin. Of the six battery
tops, five are above the asymptote; seed `5555` gives top `1.166400`, below it, so that one seed
would put the asymptote outside (above the top). The base-seed endpoint is the record's convention;
the battery centre (`1.186817`) is above the asymptote, which keeps the centre reading inside.

**Alt.** `1.212800198` is inside `[1.189200, 1.224200]`: `+0.023600` above the floor
(`1.45` σ_floor) and `−0.011400` below the top (`0.57` σ_top). At the pipeline's `a0` the
recomputation `1.212591132` is inside with top margin `−0.011609`. All six battery tops are above
the asymptote (`1.2192` minimum), and all six floors are below it (`1.2067` maximum), so the alt
membership is stable across the battery.

**Knife-edge rule.** The frozen asymptote and the pipeline-`a0` recomputation agree on membership
on both footings, so the word is not forced to OPEN by FROZEN_CRITERIA §7. **Footings are never
pooled**: the canonical and alt statements above are separate; no average is computed or quoted.

**What the grade is not.** It is a statement about the record's frozen interval and the harness's
central values, not a sharp measurement. The canonical top margin `0.004023` is `0.25` of the
top's own `sigma_fit` and one seed of six moves the top below the asymptote; the alt margin is
`0.57` σ_top and stable. This is the same kind of statement `QW8_EFE_ASYMPTOTE` §5 makes about its
`0.0040` canonical margin against the registered band — the interval is the object, not a
measurement of `gamma_v`.

---

## 7 · The record's own C2 obstruction, re-run (information only)

The imported original `part_c2` was run in K-AQUAL in this lane (not used for any band number):

| | K-AQUAL, record quadrature |
|---|---|
| `q -> 0`, `y=1 / y=10` | `0.2908 / 0.1057` (bars `0.01 / 0.05`) |
| `f_tm` rows 480×960 | `+0.161, −0.693, +0.316, +0.138, −0.162` |
| `f_tm` rows 240×480 | `−0.107, +0.125, +0.837, −0.223, +0.267` |
| max relative change / same sign | `2.643` / `False` |
| benchmark valid | `False` |

These reproduce `QW8_BAND_KAQUAL`'s finding exactly. The record's quadrature is a Route-A-grade
instrument for a compact phantom source; with the long-range K-AQUAL source its CoM-symmetric grid
leaves a large self-term (`+1.136666` at star 1, §2.3), and no resolution removes it. The derived
subtraction replaces that numerical accident with an exact shell-theorem cancellation.

---

## 8 · Twins — 6 of 6 bite on content (each exit 1)

| twin | false assertion | what the run prints | verdict |
|---|---|---|---|
| T1 | "the record's un-subtracted PART C2 quadrature is valid in K-AQUAL" | `q->0 0.2908/0.1057`; `f_tm` rows sign-flip; `valid False` | **BITES** |
| T2 | "the K-AQUAL `f_tm` equals the Route A `f_tm` to 10 %" | `1.441…1.463` vs `1.597…1.414`; max relative disagreement `0.161` | **BITES** |
| T3 | "the K-AQUAL band equals the K-ROUTEA band to `1e-4` on both footings" | worst `|d| = 0.002500` (alt floor and top) | **BITES** |
| T4 | "the benchmark correction is a no-op: TOP = FLOOR" | canonical `|top−floor| = 0.020000`, alt `0.035000` | **BITES** |
| T5 | "the self-cloud quadrature is negligible at star 1 in K-AQUAL (< 1 %)" | `+1.136666` vs `F1 = 0.916080`, ratio `1.24` | **BITES** |
| T6 | "the K-AQUAL band has no TOP" (the QW8_BAND_KAQUAL conclusion) | `top_evaluable True/True`; tops `1.181400 / 1.224200` | **BITES** |

No twin passed, so the criteria are not wrong on that test. `control` reruns the `q -> 0` control
and one resolution probe from the stored configuration and exits 0 (`|d| = 0` at every point).

---

## 9 · What the word does and does not say

**Does say.** The missing upper endpoint of the G2 band exists in K-AQUAL. A derived,
parameter-free monopole subtraction turns the record's own PART C2 QUMOND two-body benchmark into a
convergent instrument: it passes the record's `q -> 0` bars (17× / 427× inside), settles
under resolution doubling, reproduces the record's printed Route A rows to `0.013`, and reproduces
the analytic deep-MOND total-mass factors to `0.5 %`. With that benchmark the Amendment-10 harness
forms the K-AQUAL band `[1.161400, 1.181400]` canonical and `[1.189200, 1.224200]` alt, and the
K-AQUAL asymptote `1.177377 / 1.212800` lies inside on both footings.

**Does not say** the K-AQUAL band is a measurement: it is a pipeline-grade interval with
`sigma_fit = 0.016250` (floor both footings), `0.016250` canonical top and `0.020000` alt top, and
the canonical membership is `0.25` σ_top marginal. It does not say the membership is seed-robust on
the canonical footing: one of six battery seeds puts the top below the asymptote (seed `5555`,
top `1.166400`). It does not say the alt and canonical numbers may be averaged; they are separate
footings.

**Does not say** the K-ROUTEA band is wrong: the unmodified harness reproduces its four registered
anchors to `1.6e-15` (C5), and the K-AQUAL band coincides with it canonical and sits one grid
quantum below it alt. The top being kernel-near is a computed result, not an assumption.

**Does not say** the benchmark is AQUAL-primary: it is QUMOND with the monopole self-term removed
(the task's second allowed route). The AQUAL-primary cross-check is a named open step (§10). The
benchmark's kernel-dependence is real: the K-AQUAL and Route A `f_tm` differ by up to `16.1 %`;
what is kernel-near is the final band, not the benchmark factor.

**Does not adjudicate** the record's kernel question (`QW8_KERNEL_ATTR`) or any gate word. G2's
line remains PRX1 §3's; this lane supplies the like-for-like K-AQUAL band that `QW8_BAND_KAQUAL`
named as the missing object, and nothing else.

---

## 10 · Remaining open steps, named

1. **An AQUAL-primary cross-check.** The benchmark here is monopole-subtracted QUMOND. A primary
   AQUAL solve of the two-body system (no phantom source at all, star-centred far field) would be
   an independent instrument; reproducing the K-AQUAL `f_tm` rows within C-B2's `5 %` would close
   the last instrument-level question. Not required by the frozen criteria, which admitted either
   route.
2. **The canonical top's seed/grid sensitivity.** The base-seed top margin is `0.25` σ_top and one
   of six battery seeds (seed `5555`) puts the top below the asymptote. A finer `GRID` (the
   record's estimator is `0.0025`-quantised) or a larger battery would sharpen the canonical
   membership; the alt membership is already stable (`6/6`).
3. **The EFE-shape `yE`.** Held at the pipeline's a0-line inversion (`1.464688270` canonical /
   `1.151321638` alt), not K-AQUAL's own closure inversion (`1.244828 / 0.962335`), by the
   record's band definition. A kernel-consistent `yE` shifts both endpoints (QW8_BAND_KAQUAL §9
   item 2); its effect on this K-AQUAL top is not measured here.
4. **The `f_tm` table outside `Y_BENCH`.** The harness applies the correction only for
   `y_tot >= 3.162` (interpolating within `[3.162, 31.6]`, `fcorr = 1` below); the benchmark rows
   exist only on `Y_BENCH`. An extension to lower `y` would test the interpolation, not the band.
5. **The record's kernel/band ownership decision.** QW8_KERNEL_ATTR §8 step 2 stands: the record
   must decide whether the DR4 band is re-filed in K-AQUAL or declared an empirical-kernel object.
   This lane supplies the K-AQUAL band; it makes no decision.
6. **G2 itself.** PRX1 §3's line is unchanged; this lane has no new G2 word. The row's grade is
   still the record's to give.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
