# FN3c_musedark_new_hi: frozen criteria

Committed alone, before any script or number. A third lane on the MUSE-DARK a0(z) door, after FN3 (`../FN3_musedark_law_refit/`, HI free: NOT DECIDABLE) and FN3b (`../FN3b_musedark_fixed_hi/`, HI fixed at 6.0: NOT DECIDABLE). Opened 2026-12-07 after an audit of LCDM assumptions: MUSE-DARK III's a0 bins come from a disc + DC14 halo fit, and the record's dismissal of them leans on a LCDM simulation. The owner wants every raw-data lane open ("we need to open all lanes to see if we can get closure").

The law is the standing one: g^2 / (a0 + g) = g_N, nu = 1/2 + sqrt(1/4 + 1/y) (STANDING.md), as coded in `fn3_common.law_g`. kappa = 1/2 FITTED. Not theory closed. Nothing here says the data favour the framework. No cold component, no particle. Footings: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2 (times the band ratio at each z, as FN3), never pooled. Adopts nothing.

**Not blind.** FN3's K2' and FN3b's K2'' were read first, including FN3b's -0.10 to -0.16 dex bias, its 0.465 recovered rise, its -0.20 flat slope and its -0.46 mutation shift.

## 1. The question this lane asks first
FN3b's K2'' planted Sigma_HI = 6.0 x 10^N(0, 0.15) and fitted at 6.0. The planted HI scatters about the fitted value, so its median is right; the median bias of -0.16 dex is therefore not obviously an HI error. Before looking for a better HI number, FN3c asks whether a **perfect** gas ingredient would decide the test at all.

**Arm O (oracle gas, the gate).** Each galaxy is fitted with Sigma_HI fixed at its own planted value. This is the best any 21-cm, CO or dust measurement could supply: zero error, per galaxy. If Arm O fails the lines of section 3, no gas ingredient can make these cubes decide the question, whatever the literature holds. The lane then writes NOT DECIDABLE and reads no real cube.

**Diagnostic arms (information only, never a gate, never a label):**
- **Arm OS (oracle gas + oracle dispersion):** as Arm O, with sigma_0 also held at its planted value. Stands in for an independent dispersion or pressure-support constraint (a perfect kinematic tracer of sigma_0).
- **Arm O60 (oracle gas, S/N 60):** as Arm O at matched-filter S/N 60. Stands in for a deeper-cube subset.
These name what would decide it. They don't decide anything.

## 2. Synthetics (shared by all arms)
- Templates: FN3's 71 primary galaxies (`fn3_sample.json`, thirds 23 / 24 / 24), FN3's engine (`fn3_cube.py`, A1 conventions), FN3's `setup` and `bounds`, canonical footing a0 x band ratio, exactly as FN3b's K2''.
- Planted Sigma_HI = 6.0 x 10^N(0, 0.15) per galaxy, H2 from Tacconi 2020, as FN3b.
- **Fresh seeds:** noise 60261207 + id; draws 70261207 + id. Starting-point jitter as FN3b.
- Scenarios: flat (Delta = 0) and rising (Delta = 0.6 (z - median z)).
- MUTATE (a0 x 2) on the flat fits, outputs written beside the main fits in separate fields, as FN3b.
- Compute: `nice -n 15`, `OMP_NUM_THREADS=1`, checkpointed per fit, SIGTERM exits 75.

## 3. Lines for Arm O (all must pass)
- (a) abs(median bias) <= 0.07 dex in every third, flat scenario.
- (b) flat-truth Theil-Sen slope within 0 +- 0.10 per unit z.
- (c) planted 0.60 rise recovered within 0.60 +- 0.10 per unit z.
- (d') **corrected mutation line.** FN3b's line (d) copied FN3's -0.30 and was mis-specified. The line here comes from the frozen lever already on disk (`budget_fn3b.json`, canonical, computed before FN3b's K2''): predicted shift per third = L_band x log10(2) = **-0.302 / -0.359 / -0.429** for thirds 0 / 1 / 2. Line: the median of (Delta_mutate - Delta) in each third lies within 0.07 of its prediction. It must bite: a median shift above -0.10 in any third fails it whatever the prediction.
- (e) power: FN3's grader (`fn3_grade.grade`) with FN3b's budget must not label the rising scenario BAND CONSISTENT on either footing.

Lines (a)-(c) are also printed for Arms OS and O60, labelled INFORMATION.

## 4. The ingredient gate (literature, Opus web lookup)
A candidate counts as a new ingredient only if it gives, for galaxies at M* about 1e8 to 1e9.5 Msun and z 0.6 to 1.4 (these galaxies or matched bins), a gas surface density or gas mass tighter than FN3b's assumption (common mode 0.25 dex, per galaxy 0.15 dex), or an independent sigma_0 / pressure-support constraint. Candidates searched: 21-cm stacks newer than FN3b's (MIGHTEE-HI, LADUMA, uGMRT), CO / dust gas masses (ASPECS and others), kinematic tracers past the HI-dominated radius, and higher-S/N subsets.

## 5. Decision
- **Arm O fails any line in section 3:** RESULT = NOT DECIDABLE (no gas ingredient suffices). Name what would decide it from the diagnostic arms. No real cube is read. No cutout is requested.
- **Arm O passes, but no candidate meets section 4:** RESULT = NOT DECIDABLE (the ingredient that would suffice does not exist yet), naming it. No real cube is read.
- **Arm O passes and a candidate meets section 4:** an Arm R (planted Sigma_HI scatter and common mode set to that ingredient's stated errors) is frozen in an amendment, committed alone, and must pass the same lines. Only then is a real-cube read frozen (its own criteria, committed alone), and the cubes are read once: both footings, never pooled; flat vs E(z) vs MUSE-DARK III's law; level as well as slope.

## 6. Certificates
A Lean `decide` certificate of the Arm O line comparisons (scaled integers) and a `_MUTATE` twin with one comparison flipped, which must fail.

## 7. What a verdict here can say
NOT DECIDABLE here says these cubes, at this S/N, can't tell a0(z) flat from a rise under the law, even with gas known. It does not say the survey's rise is wrong, or that the band holds.
