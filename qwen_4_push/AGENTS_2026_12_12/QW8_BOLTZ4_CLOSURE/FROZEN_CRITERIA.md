# QW8_BOLTZ4_CLOSURE FROZEN CRITERIA — the Boltzmann-engine repair and the full-cosmology grade beyond TT

Committed ALONE, before any script, number or output exists in this folder
(`git log --oneline -1 -- qwen_4_push/AGENTS_2026_12_12/QW8_BOLTZ4_CLOSURE/FROZEN_CRITERIA.md`).
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. **No a0 enters the
Boltzmann step** (GR plus the record's own B2 fit): the TT/TE/EE/phiphi rows are then a stated
identity between the two footings, never a pooled average. The a0-dependent rows (S8, P(k)) are
reported per footing and never pooled. No network.

Pillar 27 of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` =
`QW8_FULL_COSMO_PK_LENSING_BAO`; executed here as the successor of the unlanded
`QW7_BOLTZ4_CLOSURE` (criteria quoted: C1 < 0.1, L3 > 0.98, K3 < 1e-3, K-ISW > 0.95), on the
engine of `QW6_BOLTZ3_RECONCILE` (PARTIAL: C1 40.4271, L3 corr 0.7534, K3 5.582e-03, K-ISW corr
0.7604). A stopped `QW7_BOLTZ4_CLOSURE` folder does not exist in the record (searched
`find . -iname "*BOLTZ4*"`: only prose references), so the bars are taken from the brief and from
that prose; they are reproduced verbatim in section 2.

## 0. The unit convention (frozen, and the one thing the predecessor got wrong)

Every `D_l` in this lane is `l(l+1)C_l/(2 pi)` with `C_l` in **uK^2**, obtained from the code's
dimensionless `C_l` (in `(Delta T/T)^2`) by multiplication by `T_CMB^2` with
**`T_CMB = 2.7255e6 uK`**, i.e. `7.42826e12`. This is stated here because
`QW6_BOLTZ3_RECONCILE/qw6_b3_checks.py` line 244/249 multiplies by `1e12`, which understates every
`D_l` (and every code/CAMB ratio) by `7.42826`; the instrument **C-U** measures that factor and is
a control, not a graded line. CAMB is compared in the same units (`CMB_unit="muK"`, `raw_cl=True`,
TT = column 0, EE = column 1, BB = column 2, TE = column 3 of `lensed_scalar`; `lens_potential`
column 0 for `C_l^phiphi`).

## 1. The frozen question

Two questions, graded separately and never merged:

**(Q-A) The engine.** Does the record's repaired Boltzmann engine deliver the four frozen TT lines
`C1 < 0.1`, `L3 corr > 0.98`, `K3 < 1e-3`, `K-ISW corr > 0.95` against CAMB 1.6.6 at the record's
own B2 fit, after this lane's repairs (the Doppler form and sign, the Weyl line of sight, the P(k)
readout)?

**(Q-B) The cosmology beyond TT.** With that same engine, on both footings separately, are the
polarization (`TE`, `EE`), the lensing potential (`C_l^phiphi`), the matter power spectrum
`P(k,z=0)` with its BAO wiggles, `S8 = sigma8 sqrt(Omega_m/0.3)` and the DESI DR2 BAO distances
delivered at the frozen lines of section 3?

## 2. The inherited TT floor (verbatim, not re-opened, not moved)

From the brief and `QW6_BOLTZ3_RECONCILE/FROZEN_CRITERIA.md` section 5:

- **C1** `max_l |C_l^B - C_l^A| / (C_l^A cv)`, `cv = sqrt(2/(2l+1))`, TT, production vs
  high-accuracy settings (section 4), **< 0.1** over l = 2..500.
- **L3** `ln D_l = c - (l/l_D)^2` fitted over l = 800..2000 on a dedicated `l_max = 2100` run:
  **correlation >= 0.98**, with `l_D > 400` and `|l_D,fit/l_D,analytic - 1| <= 0.30`
  (`k_D^-2 = (16/15) int_0^{eta_rec} d eta / tau'`).
- **K3** the (0-0)-evolved `Phi` against the (0-i) algebraic `Phi'` on the subhorizon columns
  k = 0.05 and 0.1 /Mpc: relative residual **<= 1e-3**.
- **K-ISW** `D_l` over l = 2..15 against CAMB: **correlation >= 0.95** and mean ratio in [0.8, 1.2].

Inherited recombination rows, reported not graded (each on its own inherited line): R1
`|z_rec/1090.0334 - 1| <= 0.02`, R2 `|r_s/144.2050 - 1| <= 0.05`.

## 3. The beyond-TT rows (frozen thresholds)

Each row is one line with one threshold; a row that cannot be evaluated against an in-repo anchor
is graded **NOT EVALUATED** and says so (the anchors are listed in section 6).

- **B1 TE phase.** `corr(D_l^TE, D_l^TE,CAMB)` over l = 20..500 **>= 0.90**, and the first three
  sign changes (extrema) of `D_l^TE` found at l <= 400 in the same order at **within 10 %** in l.
  (The TE zero-crossings are the acoustic phase; the pillar's kill is "a >3 sigma EE-phase
  discrepancy", and this is its TT/TE counterpart.)
- **B2 EE.** `corr(D_l^EE, D_l^EE,CAMB)` over l = 10..400 **>= 0.90**, and the geometric mean of
  `D_l^EE,code/D_l^EE,CAMB` over l = 100..400 **in [0.8, 1.2]**.
- **B3 C_l^phiphi.** `corr(D_l^phiphi, D_l^phiphi,CAMB)` over l = 50..1000 **>= 0.95**, and the
  geometric mean ratio over l = 100..1000 **in [0.8, 1.2]**.
- **B4 P(k) and its BAO wiggles.** Against CAMB's linear `P(k,z=0)` at the same cosmology:
  `|P_code/P_CAMB - 1| <= 0.15` at every k in [0.02, 0.20] /Mpc, and the **BAO wiggle amplitude
  ratio** in [0.8, 1.2], where the wiggle amplitude is the peak-to-trough of
  `ln[P/P_smooth]` over k = 0.04..0.15 /Mpc with `P_smooth` the 4th-order polynomial fit in ln k
  over k = 0.02..0.25, and the **wiggle peak position** (the k of the first maximum of
  `ln[P/P_smooth]`) within **<= 2 %** of CAMB's.
- **B5 S8.** `S8 = sigma8 sqrt(Omega_m/0.3)`, `sigma8` from the code's own `P(k)` with an 8/h Mpc
  top-hat, integral over k in [0.003, 0.22] /Mpc (the k < 0.003 tail is below 1e-4 of the window
  integral and is stated, not silently dropped).
  (a) **GR row (both footings)**: `|S8_code/S8_CAMB - 1| <= 0.05`, and the two footings
  **bit-identical** (stated identity).
  (b) **The record's a0 growth kernel** (L180: `G_eff/G = nu(x)`, `nu = 1/(1-exp(-sqrt(x)))`,
  `x = cH(z)/a0`): `S8_F(canonical)` and `S8_F(alt)` reported separately against the GR value
  with the growth ratio `sigma8_F/sigma8_L` recomputed in-lane and required to reproduce
  `QW6_EARLY_UNIVERSE`'s committed `1.00973 (canonical) / 1.01359 (alt)` to **<= 0.001**
  (control **C-G**; a mismatch makes row (b) NO VERDICT).
  (c) Against the in-repo S8 anchors of section 6: the pull in units of the anchor's own sigma,
  reported, never pooled.
- **B6 DESI DR2 BAO.** `chi^2/dof` over the **12** distance measurements of the 7 DESI DR2 bins
  (5 anisotropic `D_M/r_d` + `D_H/r_d` pairs with the `r_MH` correlations, plus BGS `D_V/r_d`,
  plus Lya `D_M/r_d` + `D_H/r_d`) **<= 1.5**, and the largest single pull **<= 3 sigma**.
  The prediction uses the record's own background `H(z)` (flat, the B2 fit) and the record's own
  `r_d = 146.86505 Mpc` (CAMB's drag-epoch sound horizon at the same parameters, computed in-lane
  by `qw8_cambref.py`; the engine's own `r_s = 144.29545` at `z_rec` is 1.78 % lower and is
  printed beside, not substituted).

## 4. Settings (frozen)

- **Production (A):** N_k = 120 log-spaced k in [3e-5, 0.22] /Mpc, `l_max = 500`,
  `tau_tc_line = 2.0`, `dtmax = 0.2`, `cfl = 0.25`, repair `all`, projection `n_ref = 16`,
  `n_blocks = 4`, Doppler `rec`.
- **High accuracy (B):** N_k = 240, `l_max = 700`, `tau_tc_line = 6.0`, `dtmax = 0.1`, same
  projection and Doppler.
- **L3 dedicated:** N_k = 120, `l_max = 2100`, `tau_tc = 2.0`, `dtmax = 0.2`, `n_ref = 16`.
- **Twin cost line:** N_k = 60, `l_max = 350`, `tau_tc = 2.0`, `dtmax = 0.5`, `n_ref = 8`.
- Every setting uses the same k range and physics; only the named quantity moves.

## 5. The repair this lane makes (frozen before the graded runs, motivated by development runs)

**P1 — the Doppler term, form and sign.** The predecessor's projection folds
`int d eta S1 j_l'(x)` into `int d eta (dS1/deta) j_l(x) / k` **by parts with a minus sign**.
The exact algebra gives `j_l' = -(1/k) d j_l/d eta`, hence
`int S1 j_l' d eta = +(1/k) int (dS1/deta) j_l d eta` (boundary terms vanish: `g -> 0` at both
ends), so the sign is wrong, and the `1/k` factor amplifies the smallest-k columns. P1 replaces
the folding by the exact recurrence `j_l'(x) = [l j_{l-1} - (l+1) j_{l+1}]/(2l+1)` evaluated on the
same `j_l` — no `1/k`, no boundary term. Measured in development (N_k = 40, l_max = 300, saved
line of sight): the low-l `D_l` moves from **5.72x CAMB at l = 2** (the predecessor's form plus the
predecessor's `1e12` unit error read as 0.753) to **1.67x CAMB** at the same l with P1.

**P2 — the Weyl potential on the line of sight.** `W = Phi + Psi` is stored with the four
temperature sources (`qw8_engine.SolverW`), enabling `C_l^phiphi` on the same trajectory:
`Delta_l^phi(k) = -2 int d eta (chi*-chi)/(chi* chi) (Phi+Psi) j_l(k chi)`,
`chi* = eta0 - eta_rec`. The convention factor is calibrated once, in-lane, by instrument **C-PP**
(against CAMB's own `lens_potential_source` at the same cosmology: the ratio must be 1 to 1e-3);
if C-PP fails, the B3 row is NO VERDICT.

**P3 — the P(k) readout.** `delta_c(k, eta0)` is obtained by evolving the record's own matter
sector (`qw5_tc_solve_core.Solver.rhs_matter`, algebraic subhorizon `Phi`) from `eta_late` to
`eta0` for **every** k up to 0.22 (the predecessor's phase 2 freezes k > 0.02), and
`P(k) = (2 pi^2/k^3) Delta_zeta^2(k) delta_c(k,eta0)^2` with `Delta_zeta^2 = A_s (k/0.05)^{ns-1}`.

**No other equation, coefficient, initial condition or setting changes.** The record's published
equations are not edited: the repair lives in this lane's own modules, loaded over the
predecessor's verbatim copies.

## 6. Anchors (in-repo only; no network)

- **CAMB 1.6.6**, local build, at the record's B2 fit (h = 0.6740783101172539, omega_b =
  0.022356930725653812, omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813,
  n_s = 0.9670711462125764, tau = 0.06970882556368713, T_CMB = 2.7255 K, N_eff = 3.046, massless
  neutrinos, flat). Source pin: `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json`.
- **DESI DR2 BAO**: `closure_2026_11_13/NUF1_neutrino_floor_geometry/nuf1_run.py` lines 30-36,
  "DESI DR2 BAO, arXiv:2503.14738 Table tab:alphas": 12 distances + `r_MH` correlations, quoted
  verbatim in `qw8_bao.py`'s data block.
- **S8 anchors**: none transcribed in the record (searched: no `S8 = 0.7xx` value with a source in
  `qwen_4_push/**`, `closure_2026_12_1*/**`, `fable_independent_2026/**`); the row is therefore
  reported as an absolute number plus the GR/anchor-free pull, and graded only on B5(a)/(b).
- **the a0 growth kernel**: `fable_independent_2026/L180_hubble_kernel_growth_prediction.py`
  line 14 (`nu`) and `QW6_EARLY_UNIVERSE/qw6_eu_growth.py` lines 16, 185-190 (the record's
  prescription (B)), with the committed ratios `1.00973 / 1.01359`.
- **footings**: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

## 7. Words (frozen)

- **Q-A**: **PASS** iff all four of C1, L3, K3, K-ISW pass at the thresholds of section 2.
  **FAIL** otherwise, with the failing line named first, its measured value and its threshold
  printed separately and the whole table printed. **OPEN (step)** only if a single named
  non-numerical step blocks the measurement (none is expected: every line is computable).
- **Q-B**: one word per row (B1..B6), never merged into a single word: **PASS / FAIL /
  NOT EVALUATED**, with the measured statistic and the threshold side by side. A row whose
  control fails is **NO VERDICT**.
- The lane's headline word is the pair: `Q-A = <word>; Q-B = <table>`.
- **A twin that passes means the criteria were wrong**: say so in DEPARTURES and grade the row it
  guards NO VERDICT. **A control that fails blocks the row it guards.**
- Numbers are never adjusted to meet a line; a threshold is never moved after a run.

## 8. Twins and controls (frozen predictions, written before the runs)

**Twins** (each must move the frozen statistic it guards; the twin's number is the C1-type shift in
cv units against the repaired production spectrum, unless the row's own statistic is named):

- **T1 — the predecessor's by-parts Doppler restored** (`doppler="ibp"`, `dsign=-1`): predicted
  TT shift > 0.1 cv and the low-l `D_l` ratio back above 5x CAMB at l = 2.
- **T2 — the Doppler sign alone flipped** (`doppler="ibp"`, `dsign=+1`): predicted shift > 0.1 cv;
  the twin that isolates P1's sign from P1's form.
- **T3 — the monopole potential term restored to the published `-Psi'`** (a `mutate="mono_psi"`
  switch in `qw8_correction.py`, both phases): predicted shift > 0.1 cv.
- **T4 — the factor-3 repair reverted in l = 0 only** (the predecessor's published tight-coupling
  monopole `-k Theta_1/3 + Phi'`, inherited mutation `mutate="t1"`): predicted shift > 0.1 cv.
- **T5 — the lensing kernel halved** (`W -> W/2` in the phi-phi integral): predicted B3 ratio
  0.25, i.e. FAIL of B3 by a factor 4 in power.
- **T6 — the P(k) growth scaled by 1.05** (`MUTATE=pk5` in `qw8_pk.py`): predicted B4 `|ratio-1|`
  = 0.10 (pass, by design: the row's line is 0.15) **and** B5(a) `|S8 ratio - 1|` = 0.05+2 %
  (must fail, or B5's line is not load-bearing).

**Controls** (each must pass; "compile" = runs and returns its frozen verdict):

- **C-U (the unit identity).** `7.42826e12 * (predecessor's committed D_2 / 1e12) / CAMB` must
  reproduce the predecessor's printed ratio 0.753 x 7.42826 = 5.59 to 0.5 %; this control states
  the unit error as an arithmetic identity on the committed JSON.
- **C-B (K1 no-op).** The same production settings twice: max relative difference of every
  `C_l` <= 1e-10.
- **C-F (Bessel).** The projection's Bessel evaluator against `scipy.special.spherical_jn` over
  l = 2..2100 and the projection's own x range: max relative error <= 1e-8.
- **C-Q (quadrature).** The same line of sight projected at `n_ref = 16` and `n_ref = 32`: max
  relative difference of `D_l` over l = 2..500 <= 2e-2 (one fifth of the C1 line; the predecessor
  measured 1.83e-2 at this pair, which this line accepts and its own 2e-3 line did not).
- **C-PP (the lensing normalisation).** The phi-phi integral fed CAMB's own `(Phi+Psi)` transfer
  (via `get_time_evolution`, `Weyl`) reproduces CAMB's `C_l^phiphi` to <= 1e-3 in the mean over
  l = 100..1000. If it does not, the convention factor is fixed by this control **before** the
  graded run and printed, not tuned after.
- **C-G (the growth kernel).** The in-lane growth ODE reproduces `1.00973 / 1.01359` to <= 0.001.
- **C-R (the recombination rows).** z_rec and r_s against the inherited R1/R2 lines.
- **C-Z (footing identity).** Every TT/TE/EE/phiphi number is bit-identical on the two footings
  (max relative difference 0.0): the GR step carries no a0.

## 9. Deliverables

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`;
the engine as this lane's own modules over verbatim copies of the predecessor
(`qw5_tc_recomb.py`, `qw5_tc_rhs_core.py`, `qw5_tc_scheme.py`, `qw5_tc_solve_core.py`,
`qw6_b3_correction.py`, `qw6_b3_proj.py`, `qw6_b3_engine.py` read-only imports where possible),
plus `qw8_proj.py`, `qw8_engine.py`, `qw8_correction.py`, `qw8_pk.py`, `qw8_bao.py`,
`qw8_cambref.py`, `qw8_lines.py`; captures `qw8_{prod,high,L3,K1_repeat,twinbase}.json`,
`qw8_lines.out`, `qw8_{prod}.out`, `QW8_BOLTZ4_CLOSURE_results.json`, `twins/*.out`,
`controls/*.out`. Scratch stays in `_scratch/` and is NOT committed. Every file ends with the
termination line. No absolute repo paths in committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
