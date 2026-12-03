# ISO1 — RESULT: G11a with the model's inputs conditioned on B21's isolation selection

- Criteria: `FROZEN_CRITERIA.md` (committed alone before any script or number). Nothing here is committed by this lane.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
  field component, never a particle. Adopts nothing.

## Word

**G11a with isolation-conditioned inputs: FAILS (canonical) / FAILS (alt).** Every R_3 variant (c, m, p) reads FAILS, so
the word is not fragile.

## 1. B21's isolation criterion

- Source: Brouwer et al. 2021, A&A 650, A113 (arXiv 2106.11677), Section 3.3. The staged README
  (`real_research/data/lensing_rar/brouwer2021_rar_README.txt`) does not state the criterion.
- **The paper's one-line statement, verbatim:** "In short: r_sat(f_M⋆ > 0.1) > 3 h70^-1 Mpc."
- What the surrounding text says, in summary:
  - An isolated lens has no satellite holding more than f_M⋆ = 0.1 of the lens's stellar mass within a spherical
    radius r_sat = 3 h70^-1 Mpc.
  - r_sat is computed from the projected and redshift distances between the galaxies.
  - Lenses are restricted to M⋆ < 10^11 h70^-2 Msun.
  - The isolated sample holds 259,383 galaxies.

## 2. The flag that implements it, and its count

- **The record's implementation.** `lr_lenses.npz` is itself the isolated set. It was built by
  `real_research/reviews/lensing_rar/lr_esd_remeasure.py`, stage lens v4, with the rule
  `no pool galaxy with log M* > log M*_lens - 1 within 3 Mpc transverse and |dchi| < W`:
  - W = 10 Mpc. B21's photo-z sphere is not recoverable, so the June stage logged a GAP and calibrated the
    window to B21's isolated fraction.
  - Lens cuts: r < 20, 0.1 < z < 0.5, unmasked, log M* < 11.
- **`cfg96_isoflags.npz` does not hold B21's rule.** Its f20 and f30 are CFG96's stricter windows (|dchi| < 20 and
  < 30 Mpc), defined on top of the W10 set. Its `c1 = True` and `n[0] = 181,477` record that the W10 recomputation
  reproduces `lr_lenses.npz`.
- **Recomputed here** (`iso1_nb.py`, hostscan's scan over the parent selection of 605,531 lenses):
  - W10 isolates 181,477 lenses (30.0 %).
  - It reproduces `lr_lenses.npz` exactly: count, order, ra, dec, z, logM, Mgal, typ and chi.
  - f20 and f30 are reproduced exactly (93,020 and 57,265).
  - The catalogue index equals SLS1 prep's `cat_idx`.
- **The count check.**
  - Against B21's stated count: 181,477 is not 259,383. The parent samples differ (LePhare masses + 0.15 dex, the
    record's own cuts). By fraction it is close: 30.0 % here, against about 26 % of roughly 1M in B21 (the June
    stage's note).
  - Against the record's earlier use: 181,477 matches CFG96 C1, LTP1 hostscan KA2, SLS1 prep and KRR1's bins.
  - The frozen rule accepts either match, so **the flag check passes. No NO VERDICT.**
- **Consequence for the question.**
  - Input (i), the mass bins over all 181,477 lenses, was already conditioned on the record's version of B21's rule.
    Rebuilding the bins over the isolated lenses only reproduces the old bins exactly (N, z, f_e, median, wgM).
  - Input (ii) was not conditioned on it. SLS1's 40,667 lenses are the host-free subset (no neighbour at least 0.3 dex
    more massive within R_h and |dchi| < 230 Mpc), a different and stricter selection than B21's.
  - So input (ii) is the only input that changes.

## 3. Known answer (SLS1's counting code)

- `iso1_nb.py` holds SLS1's `sls1_nb.py` logic verbatim, with the lens set as its only parameter.
- On the 40,667 host-free lenses it reproduces `sls1_nb.npz` **exactly, key by key**: I, grp, Ng, envh, env, RHO, ME,
  partners, ex230, ka4_230, ex460, ka4_460, Pex230, Pka4_230, Pex460, Pka4_460 (`np.array_equal`). **PASS.**

## 4. The recount around the isolated lenses (W 230, real minus background)

| lens set | n | excess M_b per lens, W 230, s <= R_h | late excess pairs / lens | early excess pairs / lens |
|---|---|---|---|---|
| host-free (old input) | 40,667 | -2.14e11 Msun | -3.28 | -3.11 |
| **isolated W10 (new input)** | **181,477** | **+2.78e10 Msun** | **-0.30** | **-0.01** |
| info: f20 (CFG96, not B21) | 93,020 | -5.42e10 Msun | -1.01 | -2.19 |
| info: f30 (CFG96, not B21) | 57,265 | -1.07e11 Msun | -1.37 | -3.37 |

Per B21 bin, the excess neighbour M_b inside and outside the lens's r_ta, as a fraction of the lens's M_b (CENTRAL
inputs; both footings the same):

| bin | r_ta (Mpc) | old (host-free): inside | new (isolated): inside | new: outside, to R_h |
|---|---|---|---|---|
| 1 | 0.691 | -5.682 | -0.052 | -2.822 |
| 2 | 1.004 | -2.440 | +0.393 | -1.149 |
| 3 | 1.214 | -1.107 | +0.566 | +0.270 |
| 4 | 1.412 | -0.064 | +0.582 | +0.682 |

- A direct summation of the new `ex230` outside the harness agrees with the harness to 0 (all bins, both footings).
- Inside r_ta the counted-once fix of FBR1 A2 still applies: those neighbours carry their baryons only.

## 5. The regrade (copy of `fbr1_g11a_audit.py`; only inputs (i) and (ii) changed)

- **Reproduction.** With the old inputs, the copy reproduces `fbr1_g11a_audit.json`'s R6cX CENTRAL chi^2 exactly:
  319.0076962027 (canonical) and 316.8995892535 (alt), relative difference 0. KRR1's KA1-KA5 pass. **PASS.**
- **(iii) The two-halo term is unchanged.**
  - Tinker bias per bin: 0.764, 0.884, 1.074, 1.508.
  - r_ex: 0.685, 1.011, 1.208, 1.406 Mpc.
  - The FAVOURABLE corner chooses it (c top, a2, cF 0.005) on both footings and in every variant. That corner does not
    use a1, so it is unchanged.

The tables below give group log A = log10(data / model) with sigma in brackets; * marks a failed group. Groups:
0.08-0.13 / 0.15-0.25 / 0.28-0.45 / **0.5-1.1** / **1.3-2.7** Mpc, R6cX.

**Canonical**

| corner | inputs | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 | chi^2 / 48 |
|---|---|---|---|---|---|---|---|
| UNCORRECTED | before | +0.123* | +0.138* | +0.192* | +0.343* | +0.483* | 382.2 |
| UNCORRECTED | after | +0.123* | +0.138* | +0.192* | +0.343 (+11.7)* | +0.483 (+9.7)* | 382.2 |
| CENTRAL | before | +0.036 | +0.028 | +0.052 | **+0.142 (+6.2)*** | **-0.316 (-8.6)*** | 319.0 |
| CENTRAL | after | +0.036 | +0.028 | +0.053 (+2.0)* | **+0.185 (+7.5)*** | **+0.273 (+6.4)*** | 199.1 (p 2.6e-20) |
| FAVOURABLE | before | +0.011 | -0.003 | +0.012 | +0.139 (+5.7)* | +0.140 (+3.7)* | 186.2 |
| FAVOURABLE | after | +0.011 | -0.003 | +0.012 | +0.139 (+5.7)* | +0.140 (+3.7)* | 186.2 (p 3.6e-18) |

**Alt**

| corner | inputs | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 | 1.3-2.7 | chi^2 / 48 |
|---|---|---|---|---|---|---|---|
| UNCORRECTED | before | +0.089* | +0.122* | +0.185* | +0.340* | +0.483* | 367.4 |
| UNCORRECTED | after | +0.089* | +0.122* | +0.185* | +0.340 (+11.6)* | +0.483 (+9.7)* | 367.4 |
| CENTRAL | before | -0.003 | +0.009 | +0.043 | **+0.139 (+6.0)*** | **-0.317 (-8.6)*** | 316.9 |
| CENTRAL | after | -0.003 | +0.008 | +0.045 | **+0.181 (+7.4)*** | **+0.272 (+6.4)*** | 195.8 (p 9.3e-20) |
| FAVOURABLE | before | -0.029 | -0.024 | +0.002 | +0.135 (+5.6)* | +0.140 (+3.7)* | 189.4 |
| FAVOURABLE | after | -0.029 | -0.024 | +0.002 | +0.135 (+5.6)* | +0.140 (+3.7)* | 189.4 (p 1.1e-18) |

**The variants, CENTRAL after (0.5-1.1 / 1.3-2.7 Mpc, chi^2 / 48):**

| footing | m | p |
|---|---|---|
| canonical | +0.182 / +0.273, 200.2 | +0.188 / +0.273, 202.3 |
| alt | +0.179 / +0.272, 198.7 | +0.184 / +0.273, 196.5 |

**Words, by KRR1's logic** (CENTRAL passes -> PASSES; else FAVOURABLE passes -> NOT DECIDED; else FAILS):
- CENTRAL fails and FAVOURABLE fails, on both footings and in all three variants.
- **FAILS / FAILS.**

## 6. Twin: the isolation flag shuffled

- The W10 flag was permuted across the 605,531 parent lenses (seed 20261203). That keeps 181,477 lenses, 30.0 % of
  them overlapping the isolated set.
- Lenses per bin: 85,671 / 38,814 / 31,074 / 25,723, against 50,822 / 41,748 / 43,721 / 45,140 for the isolated set.
- Excess M_b per lens at W 230: +2.31e11 Msun, against +2.78e10 isolated (late / early excess pairs per lens
  +2.71 / +8.82).
- **The counts change. PASS.** The twin was not regraded; the frozen criteria ask for counts only.

## 7. Second route: isolated lenses per mass bin by direct numpy counting

- Direct `np.histogram` of the recomputed flag over B21's edges [8.5, 10.3, 10.6, 10.8, 11.0]:
  50,822 / 41,748 / 43,721 / 45,140.
- This equals `lr_lenses.npz`'s counts and the harness's bin N exactly. **EQUAL.**
- Parent selection: 286,561 / 129,521 / 103,001 / 85,812. Information only:
  - f20: 18,437 / 20,736 / 24,974 / 28,865.
  - f30: 8,856 / 12,205 / 16,179 / 20,021.

## Information only: CFG96's stricter windows (not B21's rule; they change both (i) and (ii))

| window | footing | CENTRAL 0.5-1.1 | CENTRAL 1.3-2.7 | chi^2 / 48 | FAVOURABLE chi^2 | word (c, m, p) |
|---|---|---|---|---|---|---|
| f20 | canonical | +0.183 (+7.5) | +0.128 (+3.0) | 202.8 | 191.9 | FAILS |
| f20 | alt | +0.180 (+7.4) | +0.127 (+3.0) | 203.5 | 195.2 | FAILS |
| f30 | canonical | +0.181 (+7.5) | +0.042 (+1.0) | 212.3 | 198.2 | FAILS |
| f30 | alt | +0.178 (+7.4) | +0.040 (+1.0) | 208.3 | 199.1 | FAILS |

## In plain words

- **The lens bins were already isolated.** The 181,477 lenses behind KRR1's mass bins are the record's version of
  B21's isolated sample (3 Mpc, 10 % of the stellar mass, M* < 10^11). Input (i) does not move.
- **The neighbour counts move.** KRR1 took them from SLS1's host-free subset, which has a strong neighbour deficit
  (about -2.1e11 Msun of excess baryons per lens). Around the full isolated sample the excess is close to zero
  (+2.8e10 Msun per lens).
- **What that does to the grade, at the CENTRAL corner:**
  - 1.3-2.7 Mpc swings from 0.32 dex over the data to 0.27 dex short of it (-8.6 sigma to +6.4 sigma).
  - 0.5-1.1 Mpc goes from 0.14 dex short to 0.18-0.19 dex short (6.0-6.2 sigma to 7.4-7.5 sigma).
  - chi^2 falls from about 317-319 to 196-199 out of 48, still far from p = 0.01.
  - The deficit in the host-free counts had been raising the model beyond 1.3 Mpc.
- **The other corners do not move.** The UNCORRECTED corner has no neighbour term. The FAVOURABLE corner uses the
  two-halo term in place of a1 (chi^2 186-189).
- **G11a stays FAILS on both footings.** It now fails short at both large-radius groups instead of short and over.
- **A caveat on the recount.** The counts use SLS1's |dchi| < 230 Mpc window. B21's rule, as the record implements it,
  removes qualifying neighbours only within |dchi| < 10 Mpc. Photo-z scatter keeps some true companions in the counts;
  B21 states its sample is about 80 % accurate. CFG96's stricter windows (information only) leave the word FAILS.

## Files (all in this folder; nothing committed)

| file | what it is |
|---|---|
| `iso1_nb.py` | flag recompute, known answer, recount, twin, second route |
| `iso1_nb.out` / `iso1_nb.json` / `run_nb.txt` | its outputs |
| `iso1_nb_iso.npz` | the new input (ii) |
| `iso1_nb_f20.npz` / `iso1_nb_f30.npz` | information only |
| `iso1_nb_twin.npz` | the twin's counts |
| `iso1_g11a.py` | the regrade: copy of `fbr1_g11a_audit.py`, with KRR1's lines 148 and 161 patched (each asserted once) |
| `iso1_g11a.out` / `iso1_g11a.json` / `run_main.txt` | its outputs |
| `iso1_g11a_info_f20.*` / `iso1_g11a_info_f30.*` / `run_info_f20.txt` / `run_info_f30.txt` | information only |

Compute: nice 17, at most two processes, BLAS threads 1. Recount 54 s; regrade 227 s; each information run about 155 s.

## AMENDMENT A1 (2026-12-03): the neighbour counts' redshift window

The criteria were committed alone first (8cad028f43). The question: the recount used |dchi| < 230 Mpc, while the
isolation rule clears only |dchi| < 10 Mpc. Does G11a's word depend on the window?

- **Code.** The same counting code, with extra windows (`iso1w_nb.py`, generated by `make_iso1w.py`, diffs
  committed).
- **Reproduction.** The W = 230 and 460 counts equal `iso1_nb_iso.npz` exactly. The W = 230 regrade reproduces
  `iso1_g11a.json`'s CENTRAL chi^2 exactly (199.1118 / 195.8267). The sls1_nb known answer passes.
- **Regrades.** `iso1w_g11a.py` with ISO1_W = W, variant c, FBR1 A2's counted-once fix.

| W (Mpc) | canonical: 0.5-1.1 / 1.3-2.7 Mpc (CENTRAL logA), chi^2 | alt | word |
|---|---|---|---|
| 50 | +0.185 (7.5 s) / +0.266 (6.4 s), 193.4 | +0.181 / +0.265, 189.8 | FAILS / FAILS |
| 100 | +0.184 / +0.264, 194.7 | +0.181 / +0.264, 191.2 | FAILS / FAILS |
| 230 | +0.185 / +0.273, 199.1 | +0.181 / +0.272, 195.8 | FAILS / FAILS |
| 460 | +0.185 / +0.258 (5.9 s), 204.1 | +0.181 / +0.257, 200.8 | FAILS / FAILS |
| 10 (information) | +0.185 / +0.265, 192.6 | +0.182 / +0.265, 189.0 | FAILS / FAILS |

**Word: FAILS, ROBUST TO THE WINDOW, both footings.**
- Between 10 and 460 Mpc the window moves the shortfall by at most 0.015 dex.
- The model stays about 0.18 dex short at 0.5-1.1 Mpc and about 0.26 dex short at 1.3-2.7 Mpc.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
