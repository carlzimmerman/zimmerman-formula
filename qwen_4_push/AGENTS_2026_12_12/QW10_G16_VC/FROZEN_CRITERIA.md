# QW10_G16_VC · FROZEN CRITERIA (committed alone, before any script, number, result JSON or output exists in this folder)

Lane QW10_G16_VC, qwen_4_push wave 2026-12-12. Committed alone first. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.360324825027975e-11 m/s^2, alt a0 = 1.1312035414413022e-10 m/s^2, reported separately everywhere.
No network. No fabricated numbers; an honest negative is a deliverable.

## 1. The question

QW9_G16P_SHAPE (`qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/REPORT.md`, `b62b0efe21`; criteria `5498a0cd31`)
found that its closest registered shape — **R3 = C-SPH-LQ**, the round continuation with the LQ law form
`g^2 - g_N^2 = a0 g_N` — misses the frozen comparator row by **exactly one gate**:

> V_c(R0) = **203.2 / 207.4 km/s** against the LFL1 form-B band floors **217.6 / 222.9**, i.e.
> **-14.4 / -15.5 km/s = 2.9x / 3.1x the frozen 5 km/s allowance** (QW9 REPORT §1, §5, §7(ii)).

The other five gates pass on both footings (QW9 `QW9_G16P_SHAPE_results.json`, R3-SPH-LQ: G1 q_rho 1.000000,
G2 K_z +0.723/+1.203 errors, G4 A* -1.83/+0.32 sigma, G5 M(<80) -1.93/-0.87 sigma, G6 chi2/dof
0.2312/0.2376 against 2x the record's 0.25838834/0.21681544).

This lane asks **the one question that gate turns on**, and nothing else:

> **(a)** Is the LFL1 band floor's baryonic normalisation **the record's own M_b** — the McMillan-2017 census
> (`mcm`) that QW6's M1 and QW9's R1/R2/R3 use — **or a different convention**?
> **(b)** Recomputed with **the record's own baryonic model and the LQ form at the frozen grid**, does V_c(R0)
> close the gap (to within the frozen 5 km/s), on both footings? If it does, grade **SHAPE-PASS** on the row
> (all six gates); if it does not, close **VC-MISS** with the exact decomposition.

Not in scope: D16's data; the pulsar rows; any re-grade of G16/PSR1/DPS1/RKZ2/RKZ3; any change to the LFL1
band, to `F[C,Q]`, `THEORY.md`, the sheet or the tally; any gate word; any new shape's six-gate grade.

## 2. The frozen inputs (read-only; every pin is the record's own commit)

**2a. The LFL1 form-B band is a baryon-scale span, not a single number.**
`closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md` (`8085f60556`) §4 prints, at R0,
form B canonical **217.6 to 234.7** and alt **222.9 to 240.0** km/s, over "five s, four masses"
(LFL1 `FROZEN_CRITERIA.md` `a191b4f001` §3: form B is read "with the baryon scale s free inside the sealed
census band, exactly as MWB1 reads them"; `Sealed.band()` in
`closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py` (`661cc41591...`) returns `min/max` of the
sealed `bands[footing][model][quantity]["at_s"]` array).

The five s values are `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json`
(sealed sha256 `f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9`, MWB1 `SEALED_SHA`):

    settings.s_list = [0.8950276243093923, 0.9475138121546961, 1.0, 1.0524861878453038, 1.1049723756906078]
    settings.s_labels = ["s-", "s-/2", "s1", "s+/2", "s+"]
    settings.census_stars = 5.43e10 Msun;  the census's gas is 1.2e10 Msun (MWB1 C7: census_stars + 1.2e10)
    bands[footing].RMv.P2_Vc_R0.at_s = [217.57817235702578, 222.0313714154393, 226.36875577838526,
                                         230.59937224521173, 234.73115786849513]        (canonical)
                                        [222.85805262368876, 227.320428490406, 231.66464974038684,
                                         235.9000070827645, 240.0346483909907]          (alt)
    baryon_variants["B1_s1"].Mb_grid = 6.6417816589125150e10 Msun  (s = 1.0)

So the published **floor 217.6 / 222.9 is the `at_s[0]` value, i.e. the s = 0.8950276 variant**, and the
**central 226.4 / 231.7 is the s = 1.0 variant**. The band is monotone in s. Exact values are used below
(the RESULT.md rounding 217.6/222.9 differs from `at_s[0]` by at most 0.043 km/s; QW9 used the rounded 217.6
and 222.9, DEPARTURES D1 here).

**2b. The LFL1 band's law kernel, stated by the sealed file itself.**
`cfg553_predictions.json` `settings.kernel = "nu_mono 1/(1-exp(-sqrt y))"`, and CFG553's RM-v construction is
`cfg553_predict.py` lines 122-124, 138-142: `Mc(r) = r (r nu_mono(g/a0) g)/G - M_enc(r)` with `g` the
**baryon Newton field in the plane**, and the total field = the baryon disc field + the spherical Newton field
of `Mc`. This is **K-ROUTEA** — the same kernel class QW8_KERNEL_ATTR (`qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/REPORT.md`)
attributed to the record's DR4 analysis pipeline. It is neither of the two forms this lane's row grades.

**2c. The record's own baryonic model.**
PSR1's census `mcm` (`closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py`,
`ee61cf9023`): McMillan 2017 stars (`S0_THIN` etc., lines 61-67) + HI+H2 gas, at `s = M/MCM = 1.0`
(`MCM = 5.43e10`, `census_density("mcm")`). On PSR1's frozen finite-volume grid at level f = 2.0:
`M_b(total) = 6.646114e10 Msun`, `M_b(spherical enclosed, s < 8.122 kpc) = 4.909014e10 Msun`
(QW9 results JSON `grid.Mb`, `grid.Mb_of_8p122`; both recomputed here). This is the baryonic model of QW6's
M1 (`QW6_G16_AXI2D`, `c49108971f7`) and of QW9's R1/R2/R3.

**2d. The frozen grid and the field solver.** PSR1's `(R, z >= 0)` grid, level f = 2.0 (380 x 332 cells,
dR = 0.1 kpc, first dz = 0.005 kpc, box to ~3044 kpc), `PF.solve` (PSR1's own axisymmetric finite-volume
solver), Neumann symmetry at R = 0 and z = 0, Dirichlet outer faces: exactly the grid on which QW6 and QW9
produced their committed numbers.

**2e. The frozen 5 km/s allowance is not altered.** QW9 FROZEN §4: "**G12 fires iff `V_c(R0)` leaves the band
by more than 5 km/s.**" This lane changes no threshold. What it tests is **which value of the band is the
like-for-like comparator** — the floor (the most generous end, at s = 0.895) or the band's value at the
record's own baryonic normalisation.

## 3. The baryon-scale axis: three pre-registered measures of where the record's M_b sits on the sealed s axis

The sealed census is `rho_b1(s) = s * rho_stars + gas` (CFG553 `cfg553_predict.py` line 93), so the axis s
scales the stellar part only. Three measures are computed, each with its own method label:

- **M1 (primary, total mass).** `s_M1 = (M_b,record_total - M_gas) / (Mb_grid[s=1] - M_gas)`, with
  `M_gas = 1.2e10 Msun` (MWB1 C7's census gas), `M_b,record_total` from 2c and `Mb_grid[s=1]` from 2a.
- **M2 (the R0 effective mass).** `M_eff(R0) := R0 * |g_R,Newton(R0, 0)| / G` of the record's own baryons on
  the frozen grid (the quantity that sets V_c(R0) at fixed law), compared with the same quantity of the sealed
  census: `M_eff,sealed(s) := R0 * Vc,s-... ` recovered exactly as LFL1's own `baryon_profile()` recovers it
  (`lfl1_score.py` lines 64-69: subtract the sealed NFW halo from the sealed total Vc and take `R V^2/G`);
  `s_M2` = the linear interpolation of that recovered sequence in s that matches `M_eff(R0)`.
- **M3 (the R0 spherical enclosed mass).** `M_b,sph(<R0)` from 2c against the sealed census's own
  `M_enc` sequence (the same recovery, i.e. the spherical enclosed mass of the sealed baryon models).

**Agreement rule (frozen).** The three measures must agree to a spread `<= 0.02` in s, and `s_M1` (a direct
mass ratio of two committed numbers, no recovery step) is the **primary**; if the spread exceeds 0.02 the row
reads NOT EVALUABLE and no word is issued. `s_rec := s_M1` unless M1 and M2 disagree by more than 0.02, in
which case `s_rec := 0.5 (s_M1 + s_M2)` and the disagreement is printed beside every number.

## 4. The comparator rule (frozen, like-for-like)

- **LIKE-FOR-LIKE reading:** the LFL1 band evaluated at the record's own baryonic normalisation,
  `band(s_rec)` = MWB1's own interpolation (linear in s over the five tabulated values, `Sealed.curve`) of
  `at_s` at `s_rec`. **This is the lane's primary comparator**, because the record's own model does not vary
  s: comparing it against the band's floor would credit it with 10.5 % fewer baryons than it has.
- **QW9's frozen reading, printed beside:** the band floor `at_s[0]` (s = 0.8950276), exactly as QW9 graded
  it. Both readings are printed for every model; the word is decided on the like-for-like reading, and the
  floor reading is reported as the continuity check on QW9's own number.

## 5. The recomputation (frozen; both footings, never pooled)

**5a. The registered shape. R3 is recomputed, not redefined:** `M_c(s) = (nu_LQ(G M_b(s)/s^2) - 1) M_b(s)`,
`rho_c = M_c(s)/(4 pi s^2)`, total field = the exact baryon Newton field of 2c + the Newton field of the
spherical `rho_c`, on the grid of 2d, with `M_b(s)` the census's spherical enclosed mass. This is QW9's
`spherical_round` (`qw9_common.py` lines 159-171) and the record's round reading (QW7D §3 S3 / RKZ2). Its
`V_c(R0)` is compared with QW9's committed 203.15511120987406 / 207.3726 (K1).

**5b. The instrument cross-check (independent of QW9's code path).** The same three constructions are computed
analytically from the grid's own plane Newton field and spherical enclosed mass:
`V_c^2(R) = R g_plane(R) + G M_c(<R)/R`, with `M_c` from the same formula (spherical-argument) or from
CFG553's own recipe (plane-argument, 2b). Six cells per footing: {plane, spherical} x {nu_mono, LC, LQ}.
This table is what attributes the gap to a kernel and to a construction (K2, §6).

**5c. The anchor: S1, the record's exact field.** PSR1's exact AQUAL solve on the same baryons (QW9's S1:
215.31702903601592 / 220.52649219104694 km/s, K1). S1 is the record's own best field at its own baryons; the
decomposition below is anchored on it, so every term is a computed number of the record, not a fitted one.

## 6. The decomposition (frozen, computed for both footings)

**Primary, three terms, exact telescoping identity:**

    frozen gap  := V_R3(R0) - band_floor
                = [V_R3 - V_S1]  +  [V_S1 - band(s_rec)]  +  [band(s_rec) - band_floor]

The identity must hold to `<= 1e-9` km/s (an arithmetic check, K8). The terms are named:
**T_shape** (R3's shortfall against the record's own exact field at the same baryons and grid),
**T_comparator** (the exact field's offset from the LFL1 band at the record's own baryon normalisation),
**T_baryon** (the band's span between the floor and the record's own s).

**Secondary, attribution inside T_shape + T_comparator, from the §5b table (telescoping along one stated
path, R3 -> spherical nu_mono -> plane nu_mono):**

    [V_R3 - V_sph(nu_mono)]   = T_kernel      (LQ vs the band's own K-ROUTEA kernel, same construction)
    [V_sph(nu_mono) - V_plane(nu_mono)] = T_nuarg (spherical-enclosed vs plane-field nu argument)
    [V_plane(nu_mono) - band(s_rec)]    = T_resid  (the reconstruction's own grid residual; must be <= 1 %)

`T_resid` is a control on the reconstruction (K5), not a physical term.

**Information only, never eligible for the lane word:** the four other cells of the §5b table (plane-field
constructions in LC/LQ/nu_mono). They are printed because they show what a *different* round convention would
give, but they are **not R3**, they are not a registered shape of QW9's row, and no like-for-like band exists
for them on the record (§7 of QW8_KERNEL_ATTR: the record has never computed a K-AQUAL or LQ Milky Way band).
A shape that passes on one of them needs its own frozen criteria and its own six-gate grade in a new lane.

## 7. Decision rule and the words (frozen)

- **SHAPE-PASS** iff **both** hold: (i) the recomputed R3's `V_c(R0)` lies within the frozen 5 km/s of
  `band(s_rec)` **on both footings**, and (ii) R3's other five gates pass on both footings (QW9's committed
  gate table, re-read here and checked against QW9's JSON). Then the row's six gates all pass and the word is
  SHAPE-PASS (a comparator-row pass; D16 remains the row's own decider; the provenance statement of QW9 §7(i)
  — every collapse is a READING — is printed beside it unchanged).
- **VC-MISS** otherwise, with the §6 decomposition printed per footing and the exact gate that fires.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
  NOT EVALUATED / STATEMENT FALSE, plus the two lane words SHAPE-PASS / VC-MISS. A negative is a deliverable.

**Pre-registered expectation, stated before any computation of this lane and derived only from committed
numbers** (the sealed `s_list`, `Mb_grid`, `at_s` above and PSR1's census total): the record's M_b total
6.646114e10 sits at `s_M1 = (6.646114 - 1.2)/(6.6417817 - 1.2) = 1.0008` on the sealed axis, i.e. **at the
band's central value, not at its floor**; the floor is 10.5 % below the record's own baryon scale. The lane
therefore expects **(a)** the floor is NOT the record's own normalisation, and **(b)** **VC-MISS**, with the
like-for-like miss LARGER than QW9's 14.4/15.5 km/s and the floor's credit quantified. This expectation is
recorded here so that the word cannot be moved after the numbers appear.

## 8. Controls (all must PASS before any word)

- **K1** the instrument reproduces QW9's committed R3 and S1 numbers: `V_c(R0)` 203.155111 / 207.3726 and
  215.317029 / 220.526492, `K_z(R0,1.1)` 67.990641 / 69.045... and 92.394355 / 96.977028, each within 0.1 %.
- **K2** §5b's analytic construction reproduces the gridded solver for both spherical cells (R2, R3) within
  1 % on both footings.
- **K3** the sealed band table is self-consistent: `at_s[0]`/`at_s[4]` equal the `B1_s-`/`B1_s+` `Vc_R0`
  entries, `lo/hi` equal their min/max, and LFL1 RESULT §4's printed 217.6-234.7 / 222.9-240.0 match `lo/hi`
  within 0.05 km/s.
- **K4** the three s measures of §3 agree to a spread `<= 0.02` (else the row is NOT EVALUABLE).
- **K5** the reconstruction's own residual: the plane-field nu_mono construction from the record's own baryons
  reproduces the sealed band's central value 226.3688 / 231.6646 within 1 % (T_resid). This is the control
  that proves the record's baryon model IS the sealed census at s = 1 (the same object), and that the
  construction of 2b is implemented correctly.
- **K6** footing tags: the canonical and alt runs differ (`|dV_c| > 1e-6`) and both a0 values print separately.
- **K7** R3's own roundness: `q_rho = 1.000000` analytically (both grid points at s = R_sun) and QW9's
  grid-sampled 1.000000 re-read from its JSON.
- **K8** the §6 three-term identity holds to `<= 1e-9` km/s on both footings.
- **K9** grid ladder f = 1.5 vs 2.0: `V_c(R0)` of R3 and `s_M1` change by `<= 2 %` / `<= 0.02`.

## 9. Twins (each must FAIL its frozen check on content; each has a control that runs the same code with the
mutation undone and PASSES)

- **T1 — floor-as-record.** Read the band at the floor (s = 0.8950276) and label it the record's own
  normalisation. Must fail the K4 content check `|s - s_M1| <= 0.02` (0.895 vs 1.0008: 0.106).
- **T2 — swapped footings.** R3's alt `V_c(R0)` labelled canonical. Must fail the K6 a0-tag check (the label
  must carry its own footing's a0; the swapped label leaves `|dV_c| = 0` where a nonzero split is required).
- **T3 — spherical-enclosed-as-effective (the trap).** Compute `s_M2` from the record's SPHERICAL enclosed
  mass 4.909014e10 against the sealed `M_eff` sequence 5.342..6.514e10. Must fail the content check that
  `s_M2` lies within the band's own tabulated range `[0.875, 1.125]` (it gives 0.8125, outside).
- **T4 — kernel-blind.** Label R3's (LQ) `V_c(R0)` as the sealed RM-v (nu_mono) curve. Must fail the K5
  content check `|V_label - band(s_rec)| <= 0.01 band(s_rec)` (203.155 vs 226.369: -10.3 %).

## 10. Scope, non-claims, files

**IN:** the baryon-axis measurement (§3); the like-for-like comparator (§4); the recomputation of R3 and the
2x3 construction table (§5); the three-term and secondary decompositions (§6); the decision (§7); K1-K9; T1-T4;
both footings separately.

**OUT:** D16 data; the pulsar rows; any change to the LFL1 band, the frozen 5 km/s allowance, QW9's row, the
sheet or the tally; any gate word; any claim that R3 is an equation of the record; any claim that a
plane-field construction of §5b is a registered shape or a pass; non-axisymmetric effects; dark-matter
particles; pooled footings.

**Files:** this file; `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`; `scripts/qw10_common.py`,
`scripts/qw10_run.py`, `scripts/qw10_twins.py`, `scripts/qw10_check.py`; `QW10_G16_VC_RUN.out`;
`QW10_G16_VC_results.json`; `QW10_G16_VC_TWINS.out`; `QW10_G16_VC_twins.json`; `QW10_G16_VC_CHECK.out`;
`twins/MUTATE.md`; `twins/controls/README.md`. `_scratch/` untracked, not committed. No absolute repo paths in
committed outputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
