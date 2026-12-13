# QW8_DR4_KERNEL — REPORT

Lane `QW8_DR4_KERNEL`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone**
as `f673e46a75` before this folder held any script, number, `.out` or results JSON. Run:
`python3 -B qw8dk_derive.py derive` → `qw8dk.out` + `QW8_DR4_KERNEL_results.json` (exit 0, wall
`499.2 s`, one process, `/usr/bin/python3` 3.13.9, numpy 1.26.4); twins `python3 -B qw8dk_derive.py twin
T1|…|T6`, each exit 1. **Information only: adopts nothing; changes no gate word.** `kappa = 1/2`, the
share `5.41` and `L*` are **FITTED**. Footings never pooled; every number below is per footing.

---

## 1 · The word

**WORD: LABEL-STABLE.**

Six kernel × footing cells, each with that kernel's own anchor **and** that kernel's own fit, return
the filed word `UNDECIDED` — no cell reaches a 3-sigma line, no gate or guard trips — on both the
frozen primary table and the exact-pairing table. The **label does not move**; two of the record's
quoted numbers do (§6).

| cell | `g = gamma_hat` | `sigma_fit` | `sigma_b` | anchor `gamma_v` | `z_N = (g-1)/sigma_b` | `z_A = (A-g)/sigma_b` | label |
|---|---|---|---|---|---|---|---|
| filed (mixed) | 1.1375 | 0.0475 | 0.06291 | 1.1614 (Amdt-10 floor) | **+2.186** | **+0.380** | UNDECIDED |
| K-A0LINE canonical | 1.1375 | 0.0475 | 0.06291 | 1.097505 | +2.186 | **−0.636** | UNDECIDED |
| K-AQUAL canonical | 1.1375 | 0.0475 | 0.06291 | 1.177377 | +2.186 | **+0.634** | UNDECIDED |
| K-ROUTEA canonical | 1.1400 | 0.0475 | 0.06291 | 1.153674 | +2.225 | +0.217 | UNDECIDED |
| filed (mixed) alt | 1.1575 | 0.0487 | 0.05720 | 1.1917 (Amdt-10 floor) | **+2.754** | **+0.598** | UNDECIDED |
| K-A0LINE alt | 1.1575 | 0.0487 | 0.05720 | 1.119849 | +2.754 | **−0.658** | UNDECIDED |
| K-AQUAL alt | 1.1550 | 0.0500 | 0.05831 | 1.212591 | +2.658 | **+0.988** | UNDECIDED |
| K-ROUTEA alt | 1.1550 | 0.0500 | 0.05831 | 1.190798 | +2.658 | +0.614 | UNDECIDED |

Caption: `sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)` with the **filed** `sigma_sys(b)`
(`0.04124999999999912` / `0.02999999999999936`); the anchor is the freed A1 object of §3 (each
kernel's own derived-weight asymptote); `g` is the record's own pipeline with **only** `y_extN` swapped
(§4). The two "filed" rows are the record's committed cell (`outcome_map_dr4.json`), reproduced here to
`0.00e+00` (control C1).

**What moved and what did not.** The **anchor channel** moves `z_A` by `1.270 sigma_b` (canonical:
`−0.636 → +0.634`) and `1.646 sigma_b` (alt: `−0.658 → +0.988`) — a swing larger than either band width
divided by `sigma_b`. The **fit channel** moves `g` by at most `0.0025` (`0.044 sigma_b`), which is one
fit-grid step and at or below the estimator's own seed scatter (§4). Neither channel approaches the
3-sigma lines (§7), which is why the label is stable while the number `0.38` is not.

---

## 2 · What the label is, and the complete list of its kernel-dependent inputs

The label is the record's own frozen function of four numbers (`dr4_outcome_map.py`, copied verbatim in
semantics and controlled against its committed JSON): `k = 3`, Newton `1.000`, guard `1.23`, gate
`sigma_sys(b) < 0.048 / 0.058`, `sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)`, four rows
(`LAW_FIRST_EXCLUDED` if `A − g ≥ k sigma_b`; `SCREENED_EXCLUDED` if `g − 1 ≥ k sigma_b`; both;
else `UNDECIDED`), plus the (a)/(e)/(g2) robustness sub-labels.

A kernel can enter this object in **exactly two places**, and the lane checked the record's code for
others (there are none):

1. **`yE = y_extN(a0)` — the fit.** The pipeline's model is a one-parameter prescription
   `gamma(y) = 1 + (gamma_inf − 1) · yE/(yE + y)`, and `yE` is its only kernel-dependent argument
   (`vtilde_of` → `gamma_of_y(..., yE)`; `yE = y_K(GEXT_PHYS/a0)`, the Newtonian inversion of the fixed
   physical external field). The population, the cuts, the binning `log10(g_proj/a0)`, the estimator,
   the kappa anchor, the fit grid and `VTCAP` read no kernel. A kernel therefore changes `g` and
   `sigma_fit` **only** through `yE`.
2. **`A` — the law-first anchor.** What the law predicts. The record's filed anchor is an Amendment-10
   **band floor**, a K-ROUTEA full-nonlinear-solve object.

`sigma_sys(b)` is data-side (ladder refits); its kernel dependence is quantified separately (§8) and is
`<= 0.0025`.

---

## 3 · The three kernels at the external field

`x_e = g_ext/a0 = 1.900000000` canonical / `1.573805309735` alt (the pipeline's rounded footings
`9.36e-11` / `1.13e-10`, `GEXT_PHYS = 1.9·a0_can` — the constants that produced the filed numbers).

| kernel | `nu(y)` | `y_e` can / alt | `nu_e` can / alt | `L0` can / alt | **`gamma_v` can / alt** |
|---|---|---|---|---|---|
| **K-A0LINE** (`y_newt_from_obs`; Amdt 8(c) `alpha=1`) | `sqrt(1+1/y)` | 1.464688270 / 1.151321638 | 1.297204353 / 1.366955382 | 0.254493299 / 0.302787772 | **1.097505438 / 1.119849231** |
| **K-AQUAL** (form B, the record's closing law) | `(1+sqrt(1+4/y))/2` | 1.244827586 / 0.962335086 | 1.526315789 / 1.635402609 | 0.344827586 / 0.388529776 | **1.177377080 / 1.212591129** |
| **K-ROUTEA** (Amendment 8, the DR4 band's kernel) | `1/(1−e^{−sqrt y})` | 1.289692546 / 0.992719344 | 1.473219339 / 1.585347682 | 0.367437028 / 0.411644731 | **1.153673808 / 1.190797893** |

`gamma_v = sqrt((B_par + 2 B_perp)/3)`, `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)`, `w = <cos²ψ> = 1/3` —
the record's own tensor construction (Amendment 10's PDE response uses the same two entries;
`aqual_efe_full_solve_2026.py` PART A). Control C3: at `QW8_KERNEL_ATTR`'s own footings these six
numbers reproduce its six committed values to `max |d| = 4.7e-10` (bar `1e-6`). Control C4: `mu·nu = 1`
to `1.1e-16`, `L0` analytic vs Richardson finite difference to `8.8e-12`, every inversion residual to
`0.0` (bar `1e-10`). Control C5: `y_newt_from_obs` **is** the a0-line to `1.14e-16` relative, and its
`nu_e` at Amendment 8(c)'s `x = 1.89929` is `1.297327768` vs the amended table's `1.29733`
(`|d| = 2.2e-6`, bar `1e-5`).

**The record's own anchor is not any of these three.** The Arm A floor is `1.1614` canonical /
`1.1917` alt — `+0.007726` / `+0.000902` **above** K-ROUTEA's own point-field asymptote, because
Amendment 10 grades the floor as "total-mass" and the top as "benchmark-corrected". That gap is
reported, not repaired (`DEPARTURES D4`), and it is why the filed `0.38` is not the K-ROUTEA
like-for-like number either (`+0.257`).

---

## 4 · The fits — the record's own pipeline, one function changed

Four runs of `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (sha256 `7c884e0e…07c9`, the frozen
hash CQ2 records) on the registered pair sample `wide_binaries_dr4.csv` (7,416 pairs, sha256
`43badf73…27b3`), seed `20261216`, `NM = 3,000,000`, identical argv. The **only** edit in the kernel
runs is `y_extN`.

| run | canonical `g ± sigma_fit` | alt `g ± sigma_fit` | pre-catalog output |
|---|---|---|---|
| **UNMODIFIED** (control C2) | **1.1375 ± 0.0475** | **1.1575 ± 0.0487** | reference |
| **A0LINE** (`y_newt_from_obs`'s own kernel) | 1.1375 ± 0.0475 | 1.1575 ± 0.0487 | **bit-identical** to UNMODIFIED |
| **AQUAL** | 1.1375 ± 0.0475 | 1.1550 ± 0.0500 | **differs** |
| **ROUTEA** | 1.1400 ± 0.0475 | 1.1550 ± 0.0500 | **differs** |

**Control C2 PASSES exactly:** the unmodified pipeline reproduces the record's four numbers to
`0.00e+00` (`|d| = 0` on `1.1375 / 0.0475 / 1.1575 / 0.0487`). The A0LINE run reproduces them too,
which is C5's operative form: swapping `y_extN` for the identical a0-line function changes nothing.

**Control C6 FAILS — and that is a finding.** The criteria expected the pipeline to be RNG-paired
across kernels. It is not: with only `y_extN` changed, `AQUAL` and `ROUTEA` print **different**
pre-catalog numbers (e.g. the first gate recovery `0.9850 ± 0.0137` under A0LINE vs `0.9850 ± 0.0125`
under AQUAL). A kernel value reaches an RNG call indirectly: the model's `vt < VTCAP` count per bin
depends on `yE`, which changes the shape of the bootstrap draw in `bin_medians`. So the per-kernel
pipeline differences above carry a model-MC/seed component on top of the kernel effect
(`DEPARTURES D3`).

**The paired refit (added control, `DEPARTURES D6`) removes it.** One master population (the record's
seed and `NM`), one data bootstrap, one model finite-MC error held at its A0LINE value — only the
model's **median curve** changes with the kernel:

| kernel | canonical `g ± sigma_fit` | alt `g ± sigma_fit` |
|---|---|---|
| K-A0LINE | 1.1325 ± 0.0450 | 1.1575 ± 0.0475 |
| K-AQUAL | 1.1325 ± 0.0450 | 1.1550 ± 0.0475 |
| K-ROUTEA | 1.1350 ± 0.0450 | 1.1550 ± 0.0475 |

Kernel-induced shift against the a0-line cell: `+0.0000` (K-AQUAL canonical), `+0.0025` (K-ROUTEA
canonical, `+0.041 sigma_b`), `−0.0025` (both alt, `−0.044 sigma_b`); `sigma_fit` unchanged. **The
fit channel is at or below the estimator's own seed scatter** — two independent realizations of the
*same* fit already differ by 1-2 grid steps (`1.1375` at `NM = 3e6` vs `1.1400` at `NM = 1e6`). The
lane claims the bound, not a sign.

---

## 5 · The channel decomposition — which input moves the label

| kernel | footing | anchor only (`z_A`) | fit only (`z_A`) | single-kernel (`z_A`) | labels |
|---|---|---|---|---|---|
| K-A0LINE | canonical | −0.636 | +0.380 | −0.636 | UNDECIDED ×3 |
| K-AQUAL | canonical | **+0.634** | +0.380 | **+0.634** | UNDECIDED ×3 |
| K-ROUTEA | canonical | +0.257 | +0.340 | +0.217 | UNDECIDED ×3 |
| K-A0LINE | alt | −0.658 | +0.598 | −0.658 | UNDECIDED ×3 |
| K-AQUAL | alt | **+0.988** | +0.629 | **+0.988** | UNDECIDED ×3 |
| K-ROUTEA | alt | +0.582 | +0.629 | +0.614 | UNDECIDED ×3 |

The anchor channel carries essentially all of the movement; the fit channel is a few hundredths of a
sigma. The **sign** of `z_A` is kernel-dependent and flips: in the a0-line kernel `gamma_hat` sits
**above** the law's prediction (`−0.64` canonical, `−0.66` alt), in K-AQUAL it sits `0.63` / `0.99`
below. That flip is the substance of §6.

---

## 6 · Do the `0.38 sigma_b` and `2.19 sigma` statements survive?

**No for `0.38`; not as a number for `2.19`; yes for `2.19`'s reading.** Judged by the frozen rule
(§5 P8: the *reading* — above Newton, the anchor's side as filed, no 3-sigma line reached — **and** the
record's own 2-decimal number).

| statement | canonical | alt | verdict |
|---|---|---|---|
| `(A − g)/sigma_b = +0.38` | filed `+0.380`; K-A0LINE **`−0.636`**; K-AQUAL **`+0.634`**; K-ROUTEA `+0.217` | filed `+0.598`; K-A0LINE **`−0.658`**; K-AQUAL **`+0.988`**; K-ROUTEA `+0.614` | **DOES NOT SURVIVE** — 0/6 cells; the number swings by `1.27` / `1.65 sigma_b` and **changes sign** in the a0-line kernel |
| `(g − 1)/sigma_b = +2.19` | filed `+2.186`; K-A0LINE `+2.186`; K-AQUAL `+2.186`; K-ROUTEA `+2.225` | filed `+2.754`; K-A0LINE `+2.754`; K-AQUAL `+2.658`; K-ROUTEA `+2.658` | **number: 1/6 cells** (`+2.19` only in K-AQUAL canonical, which is literally the filed fit); **reading: 6/6** |

The asymmetry is structural, not accidental: `2.19` is `(g − 1)/sigma_b`, a **data-side** quantity — it
can only move through the fit channel, which is `<= 0.044 sigma_b`, so its *reading* (a `2.2-2.8 sigma_b`
excess above Newton that never reaches 3) is kernel-independent. `0.38` is `(A − g)/sigma_b`, an
**anchor-side** quantity — it moves by `1.3-1.6 sigma_b` with the kernel, and in the a0-line kernel it
changes **sign**, so even its direction is a kernel choice. **The record's `+0.38 sigma_b` is a
mixed-kernel number: an Arm-A band floor computed in K-ROUTEA, measured against a `gamma_hat` fitted
with the a0-line's inversion.** Re-derived in one kernel it is `+0.63` (K-AQUAL), `+0.22` (K-ROUTEA),
or `−0.64` (a0-line) canonical.

---

## 7 · Why the label is stable — the exact flip budget

Every edge is printed to six decimals in `qw8dk.out` §M. The label moves **only** if

- `LAW_FIRST_EXCLUDED`: `A ≥ g + 3 sigma_b` = `1.326233` canonical / `1.329096` alt (filed `sigma_b`).
  The largest anchor in any kernel is `1.212591` (K-AQUAL alt): margin `+0.117`.
- `SCREENED_EXCLUDED`: `g ≥ 1 + 3 sigma_b` = `1.188733` canonical / `1.171596` alt. The nearest cell is
  the filed **alt** one, `1.1575`: margin `0.0141` = `0.246 sigma_b`. Under K-AQUAL/ROUTEA the margin
  grows to `0.0199` (`0.34 sigma_b`), because the fit moves **down** and `sigma_b` up.

So the kernel-induced movement has to be compared with a budget of `1.3-1.6 sigma_b` on the anchor side
(available: `1.27` / `1.65` — it reaches it but the *direction* is toward the anchor being exceeded, not
toward `A ≥ g + 3 sigma_b`) and `0.25-0.35 sigma_b` on the `g` side (available: `0.044`). The alt
screened edge is the one live margin in the whole object, and the kernel cannot reach it.

---

## 8 · `sigma_sys(b)` under each kernel (information, `DEPARTURES D8`)

By the D2/O12 recipe with the NSS-off seed-mean entry held at the filed `Delta_bar` (`+0.0018` /
`+0.0053`), `NM = 1,000,000`, the DP3 lane's own settings:

| kernel | canonical rungs (V0 / V1 / V2 / V3) | `(b)` can | alt rungs | `(b)` alt | label |
|---|---|---|---|---|---|
| K-A0LINE | 1.1375 / 1.2100 / 1.1775 / 1.1393 | 0.03625 | 1.1525 / 1.2125 / 1.1850 / 1.1578 | 0.03000 | UNDECIDED both |
| K-AQUAL | 1.1375 / 1.2150 / 1.1700 / 1.1393 | 0.03875 | 1.1550 / 1.2150 / 1.1800 / 1.1603 | 0.03000 | UNDECIDED both |
| K-ROUTEA | 1.1400 / 1.2175 / 1.1750 / 1.1418 | 0.03875 | 1.1525 / 1.2175 / 1.1875 / 1.1578 | 0.03250 | UNDECIDED both |

The kernel-induced part of `(b)` is `<= 0.0025` (one grid step); the difference from the filed
`0.04125` is mostly the model-MC realization, not the kernel. **No label changes.** This channel is
information only: the 50-seed sweep behind the filed `Delta_bar` is not re-run.

---

## 9 · Controls — 6 of 7 PASS, C6 FAILS (by design, and it changed the method)

| id | control | number | verdict |
|---|---|---|---|
| C1 | filed label reproduced from the filed inputs | `0.00e+00` on `sigma_b`, three edges, `z_N`, `z_A`; exact words incl. the (a)/(e)/(g2) robustness | **PASS** |
| C2 | the record's fits reproduced by the **unmodified** pipeline | `1.1375 ± 0.0475`, `1.1575 ± 0.0487`, `|d| = 0` | **PASS** |
| C3 | the three anchors reproduce `QW8_KERNEL_ATTR` at its own footings | `max |d| = 4.66e-10` (bar `1e-6`) | **PASS** |
| C4 | kernel algebra: `mu·nu = 1`, `L0` analytic vs FD, inversion residual | `max 8.75e-12` (bar `1e-10`) | **PASS** |
| C5 | `y_newt_from_obs` **is** K-A0LINE; Amendment 8(c) `alpha=1` | `1.14e-16` relative; `2.23e-6` vs `1.29733` | **PASS** |
| C6 | RNG-stream pairing across the kernel runs | identical for A0LINE, **not** for AQUAL / ROUTEA | **FAIL → finding** (`DEPARTURES D3`, method repaired by §G2) |
| C7 | robustness sub-labels | folded into C1: `UNDECIDED/UNDECIDED/UNDECIDED` canonical, `UNDECIDED/SCREENED_EXCLUDED/UNDECIDED` alt | **PASS** |

`qw8dk.out` prints every control line and both survival tables. `qw8dk_pipeline_{UNMODIFIED,A0LINE,AQUAL,ROUTEA}.out`
are the four raw pipeline captures (the record's own stdout, unedited).

---

## 10 · Twins — 6 of 6 bite on content (each exit 1)

| twin | assertion | what the run prints | verdict |
|---|---|---|---|
| T1 | "the three kernels give the same anchor distance `z_A`" | anchors `1.097505 / 1.177377 / 1.153674`; spread `0.079872` = `1.270 sigma_b` | **BITES** |
| T2 | "`y_newt_from_obs` is law S's inversion" | `1.464688270` vs `1.244827586`, `|d| = 0.219861` | **BITES** |
| T3 | "the Arm A floor `1.1614` equals K-ROUTEA's `gamma_v`" | `1.1614` vs `1.153673808`, `|d| = 0.007726` | **BITES** |
| T4 | "`yE` is the same for K-AQUAL and the a0-line" | `1.244827586` vs `1.464688270`, `|d| = 0.219861` | **BITES** |
| T5 | "`g` is kernel-independent" | `gamma_hat` `1.1375 / 1.1375 / 1.1400`, spread `0.0025` | **BITES** |
| T6 | "the a0-line's anchor is above `gamma_hat`" | `1.097505` vs `1.1375` | **BITES** |

No twin passed, so the criteria are not wrong on that test (`DEPARTURES D1` records one frozen bar
that was stated absolutely where a relative reading is correct, and `D2` one text-order difference;
neither moves a target).

---

## 11 · What the word does and does not say

**Does say.** Re-deriving the registered 7,416-pair wide-binary label with **every kernel-dependent
input taken from one kernel** leaves the label word **`UNDECIDED`** on both footings in all three
kernels, on the frozen primary table and on the exact-pairing table, with the margins of §7 printed.
In the record's own closing kernel — **K-AQUAL** — the single-kernel label reads `g = 1.1375` /
`1.1550`, anchor `1.177377` / `1.212591`, `z_N = +2.19` / `+2.66`, `z_A = +0.63` / `+0.99`,
`UNDECIDED` both footings: `2.19` survives as a reading, `0.38` does not survive as a number (it is
`+0.63` there). The label's stability is structural: the anchor channel can move `z_A` by
`1.270` (canonical) / `1.646` (alt) sigma_b, which is large, but the 3-sigma lines sit `2.05-3.66 sigma_b`
beyond these anchors; the fit channel moves `g` by `<= 0.044 sigma_b` against a `0.25-0.35 sigma_b`
margin at the nearest edge.

**Does not say** that the record's `1.1614` band floor is wrong: it is reproduced (not recomputed) in
its own kernel, and it sits `0.007726` above that kernel's point-field asymptote for a reason the
record itself states (total-mass grade vs benchmark-corrected grade).

**Does not say** which anchor the record *should* use, or that a K-AQUAL band exists — it does not, and
computing one (a full nonlinear solve in `mu = x/(1+x)`) is named below as the missing step. The lane
uses the analytic counterpart in all three kernels and never invents a band.

**Does not say** the label is a measurement of the framework: `UNDECIDED` is neither survival nor
exclusion, and this lane changes no gate word, re-grades no G15/G2 row, and makes no claim about D15
(no such sample exists).

**Does not say** the `2.19` number is stable: it is not, at the record's printed precision, in 5 of 6
cells — because `sigma_b` and `g` move by one grid step. What is stable is the reading, not the digits.

---

## 12 · Remaining open steps, named

1. **A K-AQUAL band** — the Amendment-10-grade full nonlinear solve (PART D/E) rerun with
   `mu = x/(1+x)`, so that the record's law's anchor and its band are the same object. Until it exists
   the K-AQUAL anchor here is the analytic point-field value `1.177377` / `1.212591`, and the label's
   anchor-side margin (`+0.148856` canonical / `+0.117337` alt to the law-first edge) is a
   point-field margin, not a band-floor margin. Same step as `QW8_KERNEL_ATTR` §8 step 1. A sibling
   lane (`QW8_BAND_KAQUAL`) is computing a K-AQUAL band concurrently — visible in the shared commit
   history after this lane's criteria commit; **this lane has neither read nor used any of its
   output**, and the numbers above are independent of it.
2. **A K-AQUAL `sigma_sys(b)`** — the 50-seed NSS-off sweep rerun in K-AQUAL would make `(b)` a
   single-kernel object; the lane's §8 ladder is two rungs short of that.
3. **The DR4 kernel decision** — Amendment 8's Route A and form B/A25's Langmuir kernel cannot both be
   "the framework's". Owner decision, unchanged by this lane.
4. **A pipeline RNG-stream repair** — C6's finding (a kernel value reaches a bootstrap draw shape
   through `vt < VTCAP`) means any future kernel comparison with this estimator must use a fixed
   model-error grid or a common random-number scheme. One-line fix, not done here (the record's
   pipeline is read-only).
5. **`q = 0.5` and the finite-separation curve** — untouched; only the deep asymptote and the label are
   in scope.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
