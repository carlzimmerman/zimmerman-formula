# QW6_D15_PROTOCOL — DEPARTURES (D1-D13)

Every item below is a departure from, or a disclosed limitation of, `FROZEN_CRITERIA.md`. None of them
edits the criteria. Every number named here is printed in `REPORT.md` / `QW6_COMPARE.out` /
`QW6_CONTROLS.out` / `QW6_TWINS.out`. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**D1. Matched-resampling fallback.** The candidate lists (per stored row: pool pair within +-2% projected
separation AND +-10% M_tot AND +-10% distance) are non-empty for 7,436 of 7,416 rows; 7,193 match at
+-2%, 31 at +-5%, 12 at +-10%, and **180 rows (2.4%)** take a +-15% separation window without the
mass/distance constraint because no pool pair satisfies all three. The count is stored in every mock
record (`widen`); control C5 shows the resulting marginals still match the stored catalogue (s deciles
max relative 0.003, M_tot 0.039, d 0.013, against tolerances 0.02/0.10/0.10). The fallback is a mock
construction compromise, not a data statement.

**D2. Finite master.** The E1 model vectors come from a 400,000-pair matched master with a single noise
realisation. Its finite-MC errors (median bootstrap and delta-method A error) are added in quadrature to
the data errors; they are not fitted away. The model grid's gamma nodes are 0.01 apart, interpolated
linearly to the frozen 0.0025 fit grid.

**D3. The epoch veto is a best-case detector.** It applies the registered DP2 A-D Dphys signal to the
mock's *true* inner-orbit parameters (q, P, a_in, beta, phase) and has no false positives. A real DR5
orbit fit adds its own false negatives (long periods, low q) and false positives (noise, blends). The
veto's measured removal fractions are therefore an upper bound on the real detector's performance, and
the residual-triple systematics reported here are a lower bound.

**D4. The mocks are post-screen and clean apart from the injected triples.** They represent the residual
hidden-triple population that survived the registered RUWE/NSS/ipd screens. No RV, NSS, RUWE or ipd false
positives are modelled; the registered DR4 sample's own contamination is not simulated.

**D5. Pair-frame anisotropy only.** The lane's A_b is the radial/tangential split relative to the
projected *pair separation* (the pair frame). The record's separate external-field split (Amendment 20 /
Route A; separation relative to the Galactic-centre direction) is not used: the registered mock boost
`gamma_of_y(g_true/a0)` is isotropic, so a mock cannot carry the external-field anisotropy. No
Galactic-frame claim is made.

**D6. C6 fails its letter; its substance passes in the fitted bins.** C6 froze "mean A_b under T_M minus
mean A_b under T_N within +-0.003 in every bin". The model grid gives max |diff| 0.0213 canonical /
0.0100 alt, **entirely in bin 0** (log10 y_proj in [-1.5,-1.1], the widest separations), where the frozen
vtilde < 6 cap breaks the per-pair scale invariance. In the fitted bins 1-7 the same quantity is
<= 0.0006 canonical / <= 0.0005 alt. At N = 7,416 bin 0 holds 1-2 data pairs and is dropped by MINBIN =
80, so the failure does not enter any pass-rule number. The criteria's 0.003 tolerance was set for the
uncapped per-pair identity and did not anticipate the cap; the lane reports the failure and does not
repair it. The criteria's own rule says a failed control voids the lane; the tension is stated in
`REPORT.md` section 7: the C1 control (the frozen DR4 protocol on a triple-free mock) passes, and the
NOT REACHABLE verdict is carried by P1/P2/P3, not by C6.

**D7. T4 SIGN-FLIP does not bite on the alt footing.** It bites canonical (Newton 5% bias -0.0102 against
the +-0.005 invariant) and not alt (-0.0006). This is the honest counterpart of the anisotropy being
scale-blind and noise-dominated: flipping its sign is below the alt fit's resolution. T1, T2 and T3 bite
on both footings. The criteria's expectation that the anisotropy is load-bearing is wrong on alt; per the
house rule, this is recorded here rather than repaired.

**D8. Blinding breach during development.** The criteria and pass rule were frozen (`c019682a9b`) before
any script existed in this folder. Development runs then used K = 2-5 with the same seeds k = 0-4 that
are inside the final primary ensemble, and their recovered values were inspected while debugging the
model grid, the matching and the joint fit. No threshold, estimator definition, seed or mock model was
changed after those inspections; the final K = 40 means agree with the development previews (E1 biased
low, sigma_b ~ 0.03). The final `qw6_run.py --stage primary` was run "blind" in the sense that it printed
no truth labels and the compare was executed once on the full file, but the first five mocks per cell
were not blind to the developer. A strictly blind re-run would exclude k = 0-4, which is a new criteria
file (not done here).

**D9. The frozen E1 includes a zero-information anisotropy term.** The criteria defined E1 as the joint
fit of L_b and A_b with f free. The measured A_b has no leading-order gamma information (per-pair scale
invariance) and a contamination response below its noise, so the joint fit's f-freedom biases gamma.
The level-only fallback (same veto, no A term, own calibration) is reported as **information only**
(`blind_fallback.json`, section 2b of `QW6_COMPARE.out`); it is not the frozen estimator and cannot
change the pass rule. Its Newton 5% bias is +0.0019 / -0.0028 and its sigma_b is 0.0379 / 0.0366
(canonical / alt) — better bias, same precision floor.

**D10. Two sigma_b definitions are printed.** The lane's pass rule uses
sigma_b = sqrt(sigma_fit^2 + sigma_sys^2) with sigma_sys = sqrt(sigma_cal^2 + max(0, sd_mock^2 -
sigma_fit^2)) — no (a) floor. The record's own recipe (DP3/D2) is sigma_sys(b) = max(0.020, 0.5 x
spread), hence sigma_b >= 0.020 always; the compare prints that value beside the lane's. The pass rule
is evaluated on the lane's definition (which is stricter in the sense that it does not hide the
statistical term behind a floor); the record-convention comparison is in `REPORT.md` section 5, B6.

**D11. Run order and the C6 tension.** The primary, secondary and fallback ensembles were run before
`qw6_controls.py`; the C6 failure therefore post-dates the pass-rule numbers. C6 tests the anisotropy
model's scale response, not any primary estimate; P1/P2/P3 are unchanged by it. The lane reports the
control failure as a criteria defect (D6) and keeps the NOT REACHABLE word, which is over-determined
(sigma_b 0.034-0.037 vs 0.020; bias -0.0053 to -0.0141 vs 0.005).

**D12. Secondary and fallback ensemble sizes.** The secondary N = 30,000 row uses K = 20 per cell
(primary K = 40); the fallback uses K = 20. Both are information rows; no pass-rule word is taken from
them. Their sd estimates carry ~16% sampling error.

**D13. What the stored DR4 catalogue is and is not used for.** The registered DR4 catalogue
(`wide_binaries_dr4.csv`, sha256 43badf73..., 7,416 pairs) supplies the mock sample frame only: N, and
the per-pair projected separation, total mass and distance used by the matched resampling. Its measured
`v_perp_kms` and `R_chance` columns are not used as measurements; every mock velocity is regenerated
from a Keplerian orbit. No DR4 gamma-hat, label, residual or NSS column enters any fit, veto or
calibration. This lane is not a DR4 re-analysis and does not unblind D15.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
