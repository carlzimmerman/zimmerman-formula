# FROZEN_CRITERIA — QW8_DR4_KERNEL

Lane `QW8_DR4_KERNEL`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number, `.out`,
`.json` or failing-twin output exists in this folder. Committed **alone**. Nothing here is revised
after a number is seen; a revision would be a new dated file. **Adopts nothing; changes no gate
word.** `kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings never pooled.

## 1 · The frozen question

`QW8_KERNEL_ATTR` (DEPARTURES **D4**, REPORT §3) found that the DR4 wide-binary machinery runs
**three kernels at once**: the closure inversion `y_newt_from_obs` is the **a0-line's**
`x^2 = y^2 + y` (`y_extN = 1.464688` canonical), the filed full solve's PART A uses **Route A**
(`y = 1.289693`), and the record's closing law (form B) would use **K-AQUAL**
(`y = x^2/(1+x) = 1.244828`). The label's anchor `1.1614 / 1.1917` is an Amendment-10 object
computed in **K-ROUTEA**.

> **Re-derive the DR4 wide-binary label (the registered 7,416-pair sample, `dr4_outcome_map.py`
> rows, k = 3, guard, gate) in ONE kernel — every kernel-dependent input taken from the same
> kernel — and quantify, per footing, how the label and its two quoted distances move across
> **K-ROUTEA**, **K-AQUAL** and the **a0-line**, and whether the record's statements
> "`+0.38 sigma_b` below the Arm A anchor" and "`+2.19 sigma` from Newton" survive.**

## 2 · The label — copied semantics, not reinterpreted

The label is the record's own frozen function of four numbers (`dr4_outcome_map.py`, commit
`2c9f2f2a44`-era content at HEAD, read live). It is re-implemented here **verbatim in semantics**
and never re-derived:

    sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)                       (sigma = sigma_b throughout)
    SUB_NEWTON_NO_VERDICT   if  g <= 1 - k sigma_b
    GUARD_ZONE              if  g >  1.23                              (checked first, after sub-Newton)
    UNDECIDED_GATE           if  sigma_sys(b) >= 0.048 / 0.058
    LAW_FIRST_EXCLUDED      if  (A - g) >= k sigma_b
    SCREENED_EXCLUDED       if  (g - 1) >= k sigma_b
    BOTH_EXCLUDED           if  both
    UNDECIDED               otherwise
    UNDECIDED_ROBUSTNESS     if the (a),(e),(g2) sub-labels disagree (only consulted for a verdict word)
    k = 3, Newton = 1.000, A = the ARM A ANCHOR (canonical 1.1614 / alt 1.1917)

The two quoted distances are `z_N = (g - 1)/sigma_b` (**2.19**) and `z_A = (A - g)/sigma_b`
(**0.38**). `sigma_sys` definitions: (b) `0.04124999999999912` / `0.02999999999999936`,
(a) `0.020`, (e) `0.019237398472766138` / `0.013817913720360397`,
(g2) `0.02216990983204` / `0.021937857868149686`; `sigma_fit` `0.0475` / `0.0487`;
`g` `1.1375` / `1.1575`; `sigma_b` `0.06291114766080752` / `0.05719868879616002`.
Source: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json` and
`sigma_sys_dr4.json`, both committed.

## 3 · The three kernels — frozen definitions

`x = g/a0` (observed), `y = g_N/a0` (Newtonian), `mu = y/x`, `nu = x/y = 1/mu`.

| id | `nu(y)` | `mu(x)` | closure inversion `y(x)` |
|---|---|---|---|
| **K-AQUAL** (the record's closing law, form B) | `(1 + sqrt(1 + 4/y))/2` | `x/(1+x)` | `x^2/(1+x)` |
| **K-ROUTEA** (the DR4 pipeline's in-force kernel, Amendment 8) | `1/(1 - exp(-sqrt y))` | solves `mu = 1 - exp(-sqrt(x mu))` | root of `x(1 - exp(-sqrt y)) = y` |
| **K-A0LINE** (the kernel `y_newt_from_obs` actually inverts; Amendment 8(c) `alpha = 1`) | `sqrt(1 + 1/y)` | `sqrt(y/(1+y))` | `(sqrt(1 + 4 x^2) - 1)/2` |

`y_newt_from_obs(y_obs) = 0.5*(-1 + sqrt(1 + 4 y_obs^2))` is **exactly** K-A0LINE (§7 C5).

**The two kernel-dependent inputs of the label, and the complete list:**

1. **`yE = y_extN(a0)`** — the Newtonian-inverted external field, `yE = y_K(GEXT_PHYS/a0)` with
   `GEXT_PHYS = 1.9*A0_CAN`, `A0_CAN = 9.36e-11`, `A0_ALT = 1.13e-10` (`wide_binary_pipeline.py`,
   the constants that produced the filed numbers). `yE` is the **only** way a kernel enters the
   pipeline's fit: the model's transition shape is
   `gamma(y) = 1 + (gamma_inf - 1) yE/(yE + y)` and `yE` is its only kernel-dependent argument
   (`vtilde_of` / `gamma_of_y`). Nothing else in `make_population`, the cuts, the binning
   (`log10(g_proj/a0)`), the estimator, the kappa anchor or `VTCAP` reads a kernel.
2. **`A`, the law-first anchor** — the value the law predicts. Filed: the Amendment-10 **band
   floor**, a K-ROUTEA object. Kernel-consistent counterpart, frozen here (§4).

## 4 · The anchor — frozen construction, both objects printed

- **A1 (PRIMARY, like-for-like).** `A_K = gamma_v,K` — the record's own derived-weight deep
  asymptote, the same formula `QW8_KERNEL_ATTR` used and the same one Amendment 10's PDE response
  matches: `gamma_v = sqrt((B_par + 2 B_perp)/3)`, `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)`,
  `L0 = dln(mu)/dln(x)` at `x_e`, `w = <cos^2 psi> = 1/3`. This exists in **all three** kernels and
  is the same object in each, so the three anchors are comparable. It is **not** a band: no
  K-AQUAL and no a0-line band exists, and none is invented.
- **A2 (the record's own object, K-ROUTEA only).** `A = 1.1614 / 1.1917`, the Amendment-10 band
  floor (`GAMMA_TARGET` / `GAMMA_TARGET_ALT`). Printed beside A1 and used to reproduce the filed
  `+0.38 / +0.60`.

The difference between A2 and A1 in K-ROUTEA (`1.1614` vs `1.153674` canonical) is itself a record
fact and is printed; the two are never averaged.

## 5 · The protocol (frozen order)

**P1 — the filed label, reproduced.** The §2 code on the §2 inputs must return
`LABEL UNDECIDED`, `sigma_b` `0.06291114766080752` / `0.05719868879616002`,
`z_N` `2.1856221848208297` / `2.753559623740424`, `z_A` `0.3799008743070394` /
`0.5979158040122066`, edges `0.9726665570175774` / `1.1887334429824226` and
`1.0201039336115199` / `1.1715960663884801`, robustness `UNDECIDED/UNDECIDED/UNDECIDED` (canonical)
and `UNDECIDED/SCREENED_EXCLUDED/UNDECIDED` (alt). Bar `1e-9` on every float; exact on every word.

**P2 — the record's fits, reproduced by running the record's own pipeline unmodified.**
`wide_binary_pipeline.py --catalog wide_binaries_dr4.csv` (seed 20261216, master `3_000_000`) must
print `catalog [a0 canonical] gamma_inf = 1.1375 +- 0.0475` and
`catalog [a0 alt footing] gamma_inf = 1.1575 +- 0.0487`, and `y_extN=1.4647 | 1.1513`. Bar
`1e-4` on each number. This establishes that the sample, the estimator and the model MC are
reproducible before any kernel is changed.

**P3 — the refit per kernel.** The same pipeline, the same seed, the same argv, with **only**
`y_extN` replaced by the kernel's `y_K(GEXT_PHYS/a0)`. Because the RNG consumption of the pipeline
is kernel-independent (no kernel value reaches any RNG call — verified by C6), the three runs are
**exactly paired**: same master population, same bootstrap draws, same everything. Each run prints
its own `catalog [a0 canonical]` / `[a0 alt footing]` `gamma_inf +- sigma_fit`. The three kernels'
`(g, sigma_fit)` are then the fit channel.

**P4 — the anchors.** `gamma_v,K` at (i) the pipeline's footings (`x_e = 1.9` and
`1.9*A0_CAN/A0_ALT = 1.573805...`) for the label, and (ii) `QW8_KERNEL_ATTR`'s precise footings
(`1.9`, `1.572185421634484`) as control C3 only.

**P5 — the labels.** For each kernel and footing:
`L_K = Label(g_K, sigma_fit,K, sigma_sys(b)|filed; A_K)` with `sigma_sys(b)` **held at its filed
value** (it is a data-side ladder object; its own kernel dependence is quantified separately in
P7). Primary table: A1 anchors. Beside it: A2 anchor (K-ROUTEA only, = the filed cell), and the
filed mixed-kernel cell.

**P6 — the decomposition (channel attribution).** For each kernel and footing, three cells:
(i) **anchor only** — filed `g, sigma_fit`, kernel anchor `A_K`;
(ii) **fit only** — kernel `g, sigma_fit`, filed anchor;
(iii) **single-kernel** — both kernel. This says which channel moves the label, not merely that
the number moved.

**P7 — the `sigma_sys(b)` channel (INFORMATION, never the word).** The two post-filter ladder rungs
the recipe can rebuild without a new catalogue (`R_chance < 0.001`; `3 <= s < 20 kAU`) are refitted
under each kernel by the same D2/O12 rule (`max(0.020, half the full spread of the rung set)`), with
the NSS-off seed-mean entry held at the filed `Delta_bar` (`+0.0018 / +0.0053`). The resulting
`sigma_sys(b)` and the label it would give are printed. It cannot change the word because the
seed-mean NSS-off entry cannot be recomputed without the 50-seed sweep (named as the missing step).

**P8 — the survival rule for the two quoted statements.** For each kernel-footing cell, the
statement **survives** iff **both** hold:
- **(a) the reading** — `g` is above Newton, the anchor is above or below `g` as in the filed cell's
  *sign*, and neither 3-sigma line is reached (the label word is unchanged), and
- **(b) the printed number** — the value rounded to the record's own 2 decimal places equals the
  filed `+0.38` / `+2.19` (`+0.60` / `+2.75` alt).
Otherwise the statement **does not survive**, and the report prints the value, the shift in
`sigma_b` units, and which of (a)/(b) failed. Both statements are judged separately.

## 6 · The word — exact definitions

Exactly one word, chosen in this order:

- **DATA-MISSING** — emitted only if the pair-level sample or the pipeline is unusable (file absent,
  unreadable, or the fit cannot be run). Then §5 P3-P7 are vacuous, and the lane quantifies the
  anchor channel alone from the transcribed §2 statistics, with every input labelled.
- **LABEL-MOVES** — at least one kernel-footing cell of the **PRIMARY** P5 table returns a label
  word different from the filed `UNDECIDED`.
- **LABEL-STABLE** — every cell of the PRIMARY P5 table returns the filed word `UNDECIDED`, no gate
  or guard trips, and the anchor channel and the fit channel each stay inside the frozen 3-sigma
  edges with the margins printed.

`LABEL-STABLE` is a statement about the **label word only**. It says nothing about the two quoted
distances: a stable label with a failing P8 statement is the expected kind of outcome and must be
reported as such, not smoothed.

## 7 · Controls (each must PASS) and twins (each must FAIL on content)

| id | control | bar |
|---|---|---|
| C1 | filed label reproduced (§5 P1) | `1e-9` floats, exact words |
| C2 | record's own fits reproduced by the unmodified pipeline (§5 P2) | `1e-4` |
| C3 | the three `gamma_v` anchors reproduce `QW8_KERNEL_ATTR` (six committed numbers) at its own footings | `1e-6` |
| C4 | kernel algebra: `mu*nu = 1`, `L0 = dln(mu)/dln(x)` by finite differences, each inversion `x = y/mu(y)` residual | `1e-10` |
| C5 | `y_newt_from_obs` **is** K-A0LINE (same function, `1e-15`) and equals Amendment 8(c)'s `alpha = 1` entry (`nu_e = 1.29733` at `x = 1.89929`, `1e-5`) | as stated |
| C6 | RNG-stream pairing: every printed number **before** the catalog block is identical across the three kernel runs | bit-identical |
| C7 | folded into P1: the robustness sub-labels (§2) | exact |

| twin | assertion that must fail |
|---|---|
| T1 | "the three kernels give the same anchor distance `z_A`" |
| T2 | "`y_newt_from_obs` is law S's inversion, `y = x^2/(1+x)`" |
| T3 | "the Arm A floor `1.1614` equals the K-ROUTEA asymptote `gamma_v`" |
| T4 | "`yE` is the same for K-AQUAL and the a0-line" |
| T5 | "`g` is kernel-independent" |
| T6 | "the a0-line's anchor is above `gamma_hat`" (it is below) |

A twin that passes means the criteria were wrong; that would be stated in `DEPARTURES.md` first.

## 8 · What this lane does NOT do

- It does not recompute the Amendment-10 band (a pipeline rerun in the full nonlinear solve), does
  not invent a K-AQUAL band, and does not pool footings.
- It does not re-grade G15, G2 or any gate word; it supplies the kernel attribution of a number the
  record already prints.
- It does not re-read the D15 sample (none exists) and does not touch the R statistic.
- It does not use the network, at all.

## 9 · Failure and honesty rules

A negative or null result is the deliverable. If the label is stable, the lane says so with the
margins; if it moves, the lane names the cell and the channel. No number is reported without its
script, its `.out` and its input label. Every input is labelled with the file and commit it came
from in `SOURCES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
