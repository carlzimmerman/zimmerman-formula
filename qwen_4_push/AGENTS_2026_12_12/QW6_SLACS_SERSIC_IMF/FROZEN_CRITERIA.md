# QW6_SLACS_SERSIC_IMF · FROZEN CRITERIA

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/` (the only place this lane writes).
Shared brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; wave status: `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`;
dispatch: `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` lane 3. Record inputs pinned in
`SOURCES.md`. Information only: this lane adopts nothing, changes no gate word, edits no record file.
kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2, reported separately and never averaged).

Committed ALONE, before any script, number, `.out`, results file or twin exists in the lane folder.

## 1. The frozen question

`QW5_MEMBER_VS_LENS` (`19349cbf6b`) took the first full carrier member to the record's lensing estimator and
found `f_DM(<R_E)` = **1.10%** canonical / **1.14%** alt (Chabrier) against the frozen SLACS datum **60.5%**.
The cause it names is structural, not numerical: the record's charge is a **point-baryon** phantom
`Q = Mph(u) = sqrt(1/4+u^2) - 1/2` whose origin cusp has `q2 = 1` exactly, and `QW5_INNER_MATCH`
(`0ee9ada7cc`) proved that on the point-baryon split **every** `0 < q2 < 1` forces
`c4 = -eta^2 q2/(4(1-|q2|)) < 0` and a **negative carrier density** near the origin, while `q2 > 1` needs
`c2 != 0`. The only admissible central class was `q2 <= 0` — a charge **hole** the record does not supply.

Frozen question: **does an extended (Sersic / Hernquist) baryon profile remove that obstruction and change the
graded number?** A baryon profile with a finite-density core has `M_b(u) ~ beta_3 u^3`, so the charge it
induces through the record's own law has **no `u^2` term**: `q2 = 0` and, by the same origin lemma,
**`c4 = 0` identically**. This lane freezes four things and no more:

1. the extended-baryon **profile family** (section 2) and the charge it induces through the record's law
   (section 3), as a derived quantity with **no free central input**;
2. the **`F[C,Q]` solve** on that charge (section 4): constant-`mu` and the N1 `mu_eff(rho_c)` arm, spherical,
   with an **adiabatic-contraction arm from z_form 2-4 as a separate arm** (never pooled);
3. `f_DM(<R_E)` for the **70 SLACS lenses** per footing, per IMF, per arm (section 5);
4. the **grade** against Salpeter 31.0%, Chabrier 60.5%, and the IMF identity `1-(1-0.310)/1.75 = 60.57%`
   (section 6) — stating which target the clause actually demands — plus the controls (section 8) and the
   frozen verdict (section 9).

## 2. The profile family (frozen; the extended baryon)

Masses in `M_b` (the stellar mass of the lens, **IMF-dependent**, never pooled across IMFs), radii in
`u = r/r_M`, `r_M = sqrt(G M_b/a0)`, `mu_b(u) = M_b(<u)/M_b` (so `mu_b(0) = 0`, `mu_b(inf) = 1`).
The point-baryon idealization is `mu_b == 1`; this lane replaces it and keeps the point case as a control.

- **Sersic family (primary).** The 3-D density is the Prugniel-Simien form

      rho_3D(r) ∝ (r/R_e)^(-p_n) exp[ -b_n (r/R_e)^(1/n) ],     p_n = 1 - 0.60976/n + 0.05537/n^2,

  with `b_n` the exact Sersic half-light constant (the root of `gamma(2n,b_n) = Gamma(2n)/2`) and the radial
  scale fixed so that the **projected** half-light radius is exactly the observed `R_e` (the radial rescale is
  printed; for `n = 4` it is expected to be within a few percent of 1). Primary `n = 4` (de Vaucouleurs —
  SLX1's own convention, `5ae71b2c0d`, which makes the reproduction control A4 possible); family scan
  `n = 2.5, 6`.
- **Hernquist family (exact).** `rho = M a/(2 pi r (r+a)^3)`, `M(<r) = M r^2/(r+a)^2`, `a = R_e/1.8153`
  (the exact projected half-light relation). No approximation, no rescale.
- **Photometric inputs (per lens, from the committed Auger+2009 table):** `R_e` = `Re(V)` (V band, the band
  of `R_E`); the I-band column is the sensitivity row SLX1 already flags ("I-band radii give UNDER").
- **NOT a free parameter:** the stellar mass comes from the table (`logMc` Chabrier / `logMs` Salpeter); the
  profile shape comes from the declared family and `n`; there is **no** fitted concentration, normalization
  or central density. `mu_b` is normalized to the lens's own `M_b` at each step (checked, C3).

## 3. The record's law on an extended baryon, and the induced charge (derived, not fitted)

The record's law is the `nu`-function of `astra_63_push/THEORY.md`/SLX1 in the form `T = nu(y)`,
`nu(y) = 1/2 + sqrt(1/4 + 1/y)`, `y = g_bar/a0`. For a point baryon `y = 1/u^2` and `T = 1 + Mph(u)`
(identity, C2). For an extended baryon `y = mu_b(u)/u^2`, so

    T(u) = mu_b(u)/2 + sqrt( mu_b(u)^2/4 + mu_b(u) u^2 ),        Q(u) = T(u) - mu_b(u).

`T` is the **total** enclosed gravitating mass in units of `M_b` (`g = G M_b T/r^2`) and `Q` is the enclosed
clock charge — the dark component. Three exact consequences, each re-derived as a literal identity (C0):

  (i) **`mu_b == 1`  =>  `T == 1 + Mph(u)` and `Q == Mph(u)`** identically (the point-baryon limit is the
      record's own law, not an approximation of it);
  (ii) **finite-density core  =>  `q2 = 0` and `c4 = 0` identically.** With `mu_b = beta_3 u^3 + O(u^4)`,
      `Q = sqrt(beta_3) u^(5/2) - beta_3 u^3/2 + O(u^(9/2))`: no constant, no linear, **no `u^2` term**;
  (iii) `Q(0) = 0` and `Q > 0` for every `u > 0` at every finite `mu_b` (the dark component is nowhere
      negative). The charge is therefore **derived from the baryon profile** — the record supplies no central
      charge, and this lane supplies none either: the `q2 <= 0` construction choice of `QW5_INNER_MATCH` is
      replaced by a prediction.

**The record's cap is kept** (so the charge is comparable with `QW5_MEMBER_VS_LENS`'s record-side column):
`Q_cap = min(Q, X)` with `X` the committed RGK1 node cap (`59.4861` canonical / `59.5029` alt), truncated at
`u_max = sqrt(X(X+1))`. The cap and truncation are the record's, not this lane's.

## 4. The `F[C,Q]` solve

The record's functional (`THEORY.md`, minimised over `C` at **fixed** `Q`, matching boundary values on a finite
annulus):

    F[C,Q] = Int [ (dC/du)^2/(2 eta^2 u^2) + u^2 W(p) ] du,   W(p) = -|p| - log(1-|p|),  p = (Q-C)/u^2,

    bulk EL:  ( C_u/(eta^2 u^2) )_u = -W'(p) = -p/(1-|p|)   <=>   C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|),

    second variation:  d^2F[k] = Int [ k_u^2/(eta^2 u^2) + W''(p) k^2/u^2 ] du,  W'' = 1/(1-|p|)^2 > 0.

**The class (the record's, frozen):** regular origin `C = c3 u^3 + O(u^4)` (so `rho(0+) = 3 c3/(4 pi)`),
`C(0) = C(3.5 x_ta) = 0`, `|p| < 1` everywhere, and **`rho >= 0` on `(0, x_ta]`** — the record's own
convention, which allows the matched-donor debit `rho < 0` only **outside** turnaround (`QW5_CARRIER_NONHELD`
C7: "the first zero of `C_u` after the maximum satisfies `x_z >= x_ta`", `ONE_SHOT.md`: "the debit starts at
1"). `x_ta` and `eta = mu r_M` are the committed node values (`mu = 198/Mpc`, MKV1); `U = 3.5 x_ta`.

**The solve (frozen method).** Integrate the EL in `t = ln u` (no `1/u` singularity) from a series start at
`u = 1e-8`, with the one free constant `c3`, to `U`; root-find `c3` on the outer condition `C(U) = 0`
(sign-change scan on a log grid of `c3` over 12 decades, then Brent to 1e-14 relative), and report the
solution's `min rho` on `(0, x_ta]`, its location, `max|p|`, and the two boundary slot coefficients. If no
root exists, or the root violates the positivity gate, the solve is **NO SOLUTION** with the exact residual
(the location and depth of the negative excursion, `max|p|`, and the c3 scan).

- **Arm S (spherical, primary):** `eta` = constant `mu r_M` (MKV1 benchmark), one solve per profile, per
  footing, at the median lens and at the QW5 cell mass `log10 M_b = 10.75` (comparability with
  `QW5_MEMBER_VS_LENS`).
- **Arm N1 (`mu_eff(rho_c)`):** the N1 hypothesis `mu_eff^2 ∝ rho_c` (`QW6_EPOCH_BBN_AUDIT`'s `p = 3/2`
  amplitude-weighted stiffness), i.e. `eta_eff^2(u) = eta_0^2 rho_c(u)/rho_ref` with `rho_c = C_u/(4 pi u^2)`
  and `rho_ref` the arm-S solution's value at `u = x_ta` (so the two arms agree there). Solved as a nonlinear
  BVP; if it does not converge, reported **NOT EVALUATED** with the reason. **Exact statement frozen in
  advance: `f_DM` does not depend on `eta` at all** — `Q` is the law's charge and the carrier `C` is a
  separate object (`rho_member = M_b Q_u/(4 pi u^2 r_M^3)`, never `1+C`), so the N1 arm can move the carrier's
  admissibility but **cannot** move any graded `f_DM` number. This is checked to `<= 1e-12` (C5).
- **Arm AC (adiabatic contraction, SEPARATE, never pooled):** the standard Mo-Mao-White contraction
  `r_f M_f(<r_f) = r_i M_i(<r_i)` with `M_dark,f(<r_f) = M_dark,i(<r_i)` (no shell crossing), the initial
  state at `z_form` having the same `M_b` and scale radius `R_e,i = R_e,f (1+z_form)^gamma` with `gamma = 1`
  (the standard size-evolution slope, a NAMED hypothesis), the initial dark charge = the section-3 charge of
  that initial baryon profile at the **same footing's `a0`** (the `a0(z)` evolution is **NOT** applied — a
  named non-claim; a sensitivity row with `a0(z_form)` from `QW5_QCD_DE_JOIN` `0.87` at `z = 2` / `0.74` at
  `z = 3` is printed beside, never pooled). Scan `z_form = 2, 3, 4`; report each and the range. `gamma = 0`
  is the "no contraction" twin (T2), not an arm.

## 5. The estimator (extended baryon) and the data

The record's estimator (`SRH1R`, `d74922437a`), with the baryon's own distribution function replacing the
point-mass `1`:

    Sigma_X(R) = 2 Int_R^inf rho_X r dr/sqrt(r^2-R^2),   X in {bar, dark}
    M_X,cyl(<R) = 2 pi Int_0^R R' Sigma_X(R') dR'        [the aperture/cylinder mass; exact spherical identity]
    f_DM(<R) = M_dark,cyl(<R) / [ M_bar,cyl(<R) + M_dark,cyl(<R) ]
    DeltaSigma(R) = M_tot,cyl(<R)/(pi R^2) - Sigma_tot(R),   kappa = 4 pi G D_eff Sigma_tot/c^2.

This is SLX1's own definition (`f_DM = 1 - M_*,cyl/M_pred`) and `QW5_MEMBER_VS_LENS`'s same object with
`M_bar,cyl -> M_b` in the point limit. Geometry, constants and the same-`Lambda` background are the frozen ones
of `QW5_MEMBER_VS_LENS` (`z_l = 0.3`, `z_s = 1.0`, `D_eff = 0.787842292265392 Gpc`, `L = 3.405702283363153 Gpc`,
`G = 6.674e-11`, `c = 299792458`, `MSUN = 1.989e30`, `KPC = 3.0857e19`, `MPC = 3.0857e22`);
`kappa_bg = -Lambda_nd D_eff L/6` (`-2.3215000734e-02` canonical / `-3.3905328634e-02` alt) subtracted through
`kappa_exc = kappa_lens,tot - kappa_bg`.

**Data (read from the record, never from memory).** The committed Auger+2009 table
`real_research/data/slacs_auger2009_lenses.tsv` (sha256
`d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`, 70 lenses, Auger's cosmology for the
arcsec-to-kpc conversion and `Sigma_crit`). Frozen medians: `f_DM,obs = 1 - F` = **60.5%** Chabrier
(50.0-67.0) / **31.0%** Salpeter (10.0-41.0); the table's own `F_s/F_c` median is the `alpha_IMF` the identity
uses (reported, C4). Per lens the prediction and the datum use the **same** IMF (the IMF-diagonal gate, T3).

## 6. The targets, and which one the clause actually demands

- **Salpeter 31.0%** and **Chabrier 60.5%** — the two frozen data medians, in the two stellar-mass
  normalizations.
- **The IMF identity: `1 - (1-0.310)/1.75 = 0.6057142857`  =>  60.57%.** Derivation, stated with its premise:
  the same lens has one lensing mass `M_E`, so `f_* = M_*(<R_E)/M_E` and `f_DM = 1 - f_*`; the Salpeter mass
  normalization is `alpha_IMF = 1.75` times the Chabrier one, so `f_*,Chabrier = f_*,Salpeter/1.75` and
  `f_DM,Chabrier = 1 - (1 - f_DM,Salpeter)/1.75`. **Premise: `alpha_IMF = 1.75`** (the task's stated value; the
  table's own `F_s/F_c` median is printed beside it as the empirical check).
- **Which target the clause demands.** These are **one target, not three**. The datum 60.5% (Chabrier) and the
  identity value 60.57% agree to **0.07 percentage points** — the identity is the statement that the Chabrier
  and Salpeter data are the same measurement, so a theory that reproduces 31.0% in Salpeter *with the
  `alpha = 1.75` mass rescaling* automatically reproduces 60.57% in Chabrier. The clause (`G10c`, SLACS half)
  demands the **Chabrier 60.5%** reading; the identity target is its Salpeter-side restatement, and the
  physical requirement is a single number, `f_DM(<R_E) ~ 60%` (equivalently `~ 31%` in Salpeter).
  **Grade rule (frozen):** per cell and arm, **MATCH** iff `|f_pred - target| <= 0.05`; **GAP** iff
  `0.05 < |f_pred - target|` and `f_pred >= target/10`; **FAIL** iff `f_pred < target/10`. The identity is
  graded as a **theory-side consistency test**: the theory's own two predictions must satisfy
  `|f_Chabrier - (1 - (1-f_Salpeter)/1.75)| <= 0.05`; the residual is printed in points.

## 7. Arms and tables (frozen; nothing pooled)

Per **footing** (canonical, alt) x **IMF** (Chabrier, Salpeter) x **arm** (S: n = 2.5/4/6, Hernquist;
N1 diagnostic; AC: z_form = 2/3/4; R: record-charge re-read) the lane prints the **70-lens median** and its
16-84 range. `R` (diagnostic, **not a prediction**) = the record's own fitted phantom `Q = Mph(u)` in the
**extended**-baryon denominator (`M_bar,cyl` from the profile) — the estimator-systematic size, labelled as
such. **Also printed and never pooled:** `M_pred/M_E` per lens (SLX1's second column), the median pull, and
the per-lens table for the primary arms.

## 8. Checks: controls (must PASS), thresholds fixed in advance

- **A1 estimator reproduction (the point-mass limit).** The lane's machinery, run on `QW5_MEMBER_VS_LENS`'s
  stored `q2 = 0` member charge with `mu_b == 1`, reproduces its committed medians
  **1.0964%** canonical / **1.1424%** alt (Chabrier) to `<= 1e-6` absolute. This is the control the task names.
- **A2 law limit (the point-mass limit of the law).** With `mu_b == 1` the derived charge equals `Mph` and
  the point-baryon estimator reproduces `QW5_MEMBER_VS_LENS`'s record-side column **10.2733%** canonical /
  **11.7700%** alt (Chabrier) and 6.7058% / 7.7553% (Salpeter) to `<= 1e-6`.
- **A3 profile quality.** Every profile: `mu_b(inf) = 1` to `<= 1e-10`; `rho_3D > 0` on the grid;
  projected half-light radius `= R_e` to `<= 2%` (the Sersic rescale is printed); the Hernquist relation
  `R_e/a = 1.8153` exact to `<= 1e-12`.
- **A4 SLX1 reproduction.** With `n = 4`, `R_e` = `Re(V)`, the record's law and no contraction, the lane's
  independent implementation lands within **1.5 percentage points** of SLX1's registered values
  (**25.2%** canonical / **28.0%** alt Chabrier; **17.7%** / **20.0%** Salpeter). Provenance of the 1.5-pt
  band: two independent implementations of the same law may differ in the deprojection and aperture
  convention; 1.5 pt is 6% of 25.2 and 8% of 17.7, above which they are not the same object.
- **A5 projection.** The lane's `Sigma`/`M_2D` routines reproduce the record's own SRH1R implementation
  (`srh1r_model.dsig_exact`, imported read-only) at `R = 30, 100, 300 kpc` on a `("one1", X)` law-halo
  layout, both footings, `<= 1e-9` relative.
- **A6 data read.** sha256 MATCH; `N = 70`; medians `f_DM,obs` `<= 1e-3` from 0.605 / 0.310; `M_E` geometry
  median offset `<= 0.01` dex, scatter `<= 0.01` dex.
- **A7 `f_DM` is `eta`-independent.** Arm S and arm N1 with the same `Q` give the same per-lens `f_DM` to
  `<= 1e-12` relative (the structural statement of section 4).
- **A8 G10a (SPARC) non-regression.** Two legs. (a) **Exact:** `mu_b == 1` => the extended-baryon law is
  identically the record's law (C0(i)), so every point-mass object's prediction is unchanged bit-for-bit.
  (b) **Bounded:** for a SPARC-like exponential stellar disk at the committed table's median disk scale length
  and median stellar mass, the fractional change in `g` at `2 R_e` and `3 R_e` is printed and must be
  `<= 5%` at `3 R_e`; the inner change is printed and named as the finite-size correction G10a would see.
  The full SPARC rotation-curve refit is **NOT EVALUATED** here (named, not attempted).
- **A9 second variation.** `W'' = 1/(1-|p|)^2 >= 1 > 0` wherever the solution exists (exact); the numerical
  Rayleigh gap is printed as a diagnostic on `[0, x_ta]`.

**Predictions (the result; no gate on their size):** P1 the 70-lens `f_DM(<R_E)` table per cell/arm;
P2 the solve's existence/positivity per profile and footing; P3 the identity residual; P4 the AC range;
P5 `M_pred/M_E` and the pull.

## 9. Words and the frozen verdict

Per-check PASS/FAIL with measured value and threshold **stated separately**. Lane words, exactly:
**PROVED (scope)** / **PROVED MODULO <named step>** / **OPEN (step)** / **REFUTED** / **NOT EVALUATED** /
**STATEMENT FALSE**, and the lane verdict, exactly one of:

- **ESCAPE** — the extended-baryon **Salpeter** `f_DM(<R_E)` is `>= 20%` **on both footings** *and* the
  identity target (60.57% Chabrier = 31.0% Salpeter) is **met** (`|f - 60.57| <= 5` points, and the identity
  residual `<= 5` points). Numbers stated.
- **PARTIAL** — some targets met and some not: name **which** target is met and which is not, with the numbers.
- **NO-GO** — no arm reaches 20% Salpeter on both footings, or the identity target is not met by any arm: state
  the **exact residual** (the shortfall in points and in ratio, per footing, per IMF, per arm, and the physical
  factor that would be needed).

**The verdict is computed on the most favourable member of the declared family** (the maximum over
`n = 2.5/4/6`, Hernquist, per footing and IMF) so that a NO-GO is a statement about the family, not about one
profile choice. The AC arm's verdict is stated **separately** and is never pooled with the spherical arms.

**PROVED (scope)** is available for, and only for, the exact structural statements: (i) the point-mass limit
identity `T == 1 + Mph`; (ii) `q2 = 0` and `c4 = 0` identically for a finite-density core; (iii) `Q(0) = 0`,
`Q > 0` everywhere; (iv) `f_DM` independent of `eta`; (v) `1-(1-0.310)/1.75 = 0.605714...` and its 0.07-point
agreement with the 60.5% datum; (vi) the flux-monotonicity lemma `(C_u/(eta^2 u^2))_u = -W'(p)`, hence
`sign(d/d u) F = -sign(p)`, which is the reason a charge of one sign cannot support a positive carrier over a
whole interval — the lemma that decides P2 when it fires.

## 10. Twins (each MUST FAIL on content) and controls (each MUST PASS / COMPILE)

Twins under `twins/` (exit 1 = caught, the required outcome), each attacks a frozen gate and must fire:

- **T1 point_mass_limit_dropped** — run the "extended" arm with `mu_b == 1`. Must fail the profile gate
  `M_bar,cyl(<R_E)/M_b <= 0.90` (the extended profile must put measurably less than all its stars inside `R_E`),
  and must reproduce the point-limit number to `<= 1e-6`, proving the twin is the point mass it claims not to be.
- **T2 contraction_dropped** — set `z_form = 0` (`gamma = 0`) and claim the AC arm. Must fail the contraction
  gate `M_dark,AC(<R_E)/M_dark,S(<R_E) >= 1 + delta_min` with `delta_min` stated at run time from the arm's own
  `z_form = 2` value (the twin must differ from the arm it claims).
- **T3 IMF_swapped** — compute the Salpeter target with the Chabrier `M_b` (and vice versa). Must fail the
  IMF-diagonal gate `|f_same - f_mixed| <= 1e-9`; the measured difference is printed in `f_DM` points.
- **T4 carrier_for_charge** — use `T = mu_b + C` instead of `mu_b + Q`. Must fail the identity gate
  `|T - (mu_b + Q)| <= 1e-9`; the measured `Q - C` is printed at `x_ta`.
- **T5 cusp_for_core** — put back the point-baryon cusp (`q2 = 1`, `Mph`) and claim `c4 = 0`. Must fail the
  origin-lemma gate `|q2| <= 1e-6` and the density gate `c4 == 0`; the measured `q2` and `c4` are printed.

Controls under `twins/controls/` (exit 0 = pass / compile): **C1** A1 estimator reproduction; **C2** A2 law
limit; **C3** A3 profile quality; **C4** A4 SLX1 reproduction; **C5** A7 `eta`-independence; **C6** A6 data
read; **C7** A5 projection vs SRH1R; **C8** A8 G10a bound. Numeric twins and controls are separate scripts
that exit 0/1 and print the firing quantity; a twin that PASSES means these criteria were wrong —
`DEPARTURES.md` records it and the affected word becomes **NOT EVALUATED**.

## 11. Failure rules

1. Any check below its threshold is reported **FAIL** with the measured value and the threshold, separately.
   No threshold moves after the freeze; no rerun-to-pass; a FAIL is a deliverable.
2. A control that fails means an implementation error, not a physics result: the lane stops, the fault is
   fixed, and the fix is reported in `DEPARTURES.md` with the number changed.
3. Nothing enters `REPORT.md` that is not in `QW6_SLACS_SERSIC_IMF_results.json` and reproducible from the
   committed scripts. Every number is printed with its arm, footing, IMF, radius and the hypothesis set it
   depends on.
4. Footings never pooled; IMFs never pooled; arms never pooled (S / N1 / AC / R each stand alone).
5. No absolute repo path in any committed output; no network; no fabricated number; `_scratch/` untracked and
   not committed; every `.md`/`.out`/`.py` deliverable ends with the termination line.
6. The lane is graded on the numbers it computes; if the extended baryon does not escape, the lane says so and
   prints the residual. An honest NO-GO is a deliverable of equal standing to an ESCAPE.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
