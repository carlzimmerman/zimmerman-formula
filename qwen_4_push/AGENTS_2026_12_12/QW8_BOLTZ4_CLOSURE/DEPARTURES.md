# QW8_BOLTZ4_CLOSURE DEPARTURES (D1..D16)

Every departure from the frozen criteria's letter, in the order it occurred. Thresholds were
never moved after a run; where a frozen line is measured to fail, the row is graded on the
measurement and the failure is reported, not repaired.

## D1 — the criteria landed alone first

`FROZEN_CRITERIA.md` was committed alone at `255f94e55d`, before any script, number or output
existed in this folder, with a private `GIT_INDEX_FILE` under `_scratch/` and a pathspec-only
commit; `git diff --cached --name-status` before the commit showed exactly one `A` line.
The result commit is on top. No `index.lock` was deleted at any point.

## D2 — the record's `C_l` floor is mis-scaled by 7.42826 (a REPORT-level correction, no file edited)

`QW6_BOLTZ3_RECONCILE/qw6_b3_checks.py` lines 244/249 write `D * 1e12` when converting the code's
dimensionless `C_l` (in `(Delta T/T)^2`) to uK^2. The correct factor is `T_CMB^2` with
`T_CMB = 2.7255e6 uK`, i.e. `7.42826e12`. Consequence, measured by control C-U on the predecessor's
own committed `qw6_b3_prod.json`: its printed `D_2` is 788.7 where the physical value is
**5858.5**, and its `code/CAMB` ratio at l = 2 is **5.59**, not 0.753. The predecessor's headline
reading ("the low-l level moved 1.302 -> 0.753, i.e. slightly over-shot; the acoustic region is
4-5x low") is therefore inverted at low l (the engine is 5.6x **high**) and its K-ISW mean ratio is
6.25, not 0.841. This lane does **not** edit the predecessor's files: the correction is stated here
and used with the frozen convention of `FROZEN_CRITERIA.md` section 0. The record's owners should
apply the same fix to QW5_BOLTZ2's and QW6_BOLTZ3's printed `D_l` tables.

## D3 — the Doppler term: the by-parts folding had the wrong sign and a `1/k`

The predecessor folds `int d eta S1 j_l'(x)` into `int d eta (dS1/deta) j_l(x) / k` with a minus
sign. The exact algebra (`j_l' = -(1/k) d j_l/d eta`, boundary terms vanish because `g -> 0` at both
ends) gives **plus**; verified numerically on a uniform grid to machine precision (both forms agree
to 4e-15 for a Gaussian visibility source at k = 1e-3, 1e-2, 0.05, 0.1 and l = 2, 100, 200). P1
replaces the folding by the exact recurrence and it is the single largest numerical change in the
lane: `D_2` from 6000.0 (twin T1, the predecessor's form) to **1755.6** (repaired) against CAMB
1047.84, i.e. 5.72x -> 1.673x. Twin T2 (the sign alone) gives 407.3 (0.39x), so both the form and
the sign are load-bearing.

## D4 — C1 regressed against the predecessor (40.4271 -> 94.9679), and this is reported as a regression

The repaired Doppler removes the `1/k` amplification that used to dominate both spectra at the high
l where C1 is decided. What it exposes is the prod/high disagreement itself: TT at l = 300 is
6207.4 (prod) vs 12016.5 (high); at l = 500, 4614.0 vs 23566.2. The residual is the predecessor's
own located step (the `O(1/Gamma^2)` tight-coupling switch seeding and the high-l hierarchy
truncation), which P1 neither touches nor masks. A repair that makes a frozen line worse is
reported as such: C1 FAILS at 94.9679 against 0.1, and the predecessor's 40.4271 was better on a
spectrum that was wrong by 5.7x at low l.

## D5 — `l_peak = 221` at the production settings; the predecessor's 260 was a projection artefact

At N_k = 120, n_ref = 16 the production TT peaks at l = 221 (the CAMB position, `l_peak/l_A` =
0.733 against the inherited L2 window [0.68, 0.78]). At the twin cost line (N_k = 60, n_ref = 8) the
same engine peaks at 260. The inherited L2 row's failure (0.862) therefore depended on the
projection's k-grid, not on the physics. L2 is not re-opened here (it is not one of this lane's
lines); the measurement is recorded so the next wave does not re-diagnose it.

## D6 — the E-mode amplitude: 87x, inherited, located, not repaired

`D_l^EE` at l = 300 is 366.7 against CAMB's 9.005 (40.7x); the geometric ratio over l = 100..400 is
**87.02**. The E sector was explicitly left "exactly as published" by `QW6_BOLTZ3_RECONCILE`
(its declared scope choice) and this lane inherited it unchanged: `E_0'` carries `-dPhi` where the
repaired temperature monopole carries `+dPhi`, and `E_1'` carries `k Psi` where the repaired photon
dipole carries `k Psi/3`. B2 is graded FAIL and the mechanism is named in REPORT section 8 item 1.

## D7 — `C_l^phiphi` at 78x low: the k > 0.02 phase-2 freeze

`SolverRep.integrate` (and this lane's `qw8_engine.integrate`, which keeps the predecessor's
stepping unchanged) freezes every column with k > K_SPLIT = 0.02 after `eta_rec + 100 Mpc`. The TT
ISW is a low-l effect and the freeze is defensible there; the lensing kernel
`W(eta)(Phi+Psi)` is **not**, because it is dominated by k ~ 0.02-0.2 at late times. The measured
consequence is exact: `D_l^phiphi` code 2.170e-11 at l = 100 against CAMB 1.060e-11 (a factor 2 at
l = 100 where the frozen columns still contribute), falling to 7.36e-16 against 4.375e-13 at
l = 300 (594x low) — the l-dependence is the signature. B3 is graded FAIL on amplitude (corr
0.9913 passes). The repair is a re-run with all k evolved (REPORT section 8 item 2), not a
re-derivation.

## D8 — `sigma8`'s k range, stated rather than silently truncated

The engine's k grid ends at 0.22 /Mpc, and the superhorizon branch below k ~ 1e-3 does not grow in
the engine (`delta_c` stays at its initial value), so the `sigma8` integral is taken over
k in [0.003, 0.22]. That range carries **89.60 %** of CAMB's full-range `sigma8^2`. The graded
quantity is the **ratio** on the common range (code 0.821054 / CAMB 0.795652 = 1.03193), and the
absolute `S8` quoted in the report is the record's own full-range value from CAMB at the same
parameters (0.861842), never the range-limited one relabelled.

## D9 — the BAO wiggle amplitude ratio (1.949) is an upper bound, not a clean wiggle measurement

The frozen metric is the peak-to-trough of `ln[P/P_smooth]` over k = 0.04-0.15 with `P_smooth` a
4th-order polynomial in ln k. With the code 16 % high in broad-band power the polynomial cannot
absorb the tilt exactly and the residual is inflated. The **peak position** ratio (0.99249) is
robust and passes; the amplitude ratio is reported as measured and understood as an upper bound.
B4 fails on the 0.16122 broad-band deviation independently of this metric.

## D10 — control C-G misses by 0.0012 / 0.0019, so B5b is NO VERDICT

The frozen C-G line required the in-lane growth ODE to reproduce the record's committed
`sigma8_F/sigma8_L = 1.00973 (canonical) / 1.01359 (alt)` to <= 0.001. This lane measures
**1.010906 / 1.015448**. The kernel itself is not the difference: its z = 0 value
`nu(cH0/a0)` = 1.0763 reproduces the record's 1.07589. The difference is the **background**: the
record's committed ratios are on the `QW5_QCD_DE_JOIN` arm background (`a0(z)` with the join's
`R(z), h(z)`), this lane's on the B2 fit's flat ΛCDM. Per the criteria, a failing control makes the
row it guards NO VERDICT — B5b is graded NO VERDICT with the numbers printed, and B5a (the GR row)
is graded separately and passes.

## D11 — the DESI DR2 vector is a quotation from another lane, not a fresh transcription

`qw8_bao.py` holds the twelve distances and the `r_MH` correlations verbatim from
`closure_2026_11_13/NUF1_neutrino_floor_geometry/nuf1_run.py` lines 30-36 ("DESI DR2 BAO,
arXiv:2503.14738 Table tab:alphas"), the same vector as
`closure_2026_11_12/AZ2_flat_a0_lya_ap/az2_flat_a0.py`. No network was used. The Lya AP variant
(`LX_AP` in NUF1) is **not** used; the Lya row is the tab:alphas value.

## D12 — `r_d` is CAMB's drag-epoch value at the record's parameters, not the engine's `r_s`

BAO needs `r_d` (drag), the engine computes `r_s` (recombination): 146.86505 Mpc vs 144.29545 Mpc,
a 1.78 % offset. Substituting the engine's `r_s` would move every distance by +1.78 % and change
`chi^2` from 34.5319 to a larger number (the D_M direction is already low). The choice is frozen,
printed in `qw8_bao.out`, and the `r_s`-based variant is not quoted as a result.

## D13 — the quadrature line C-Q is 2e-2, not the predecessor's 2e-3

The predecessor's Q1 line (2e-3) failed its own measurement (1.83e-2) and the criteria there
graded the row NO VERDICT. This lane freezes the line at **2e-2**, one fifth of the C1 line, and
justifies it as a ratio-to-the-graded-line bound rather than an absolute accuracy claim. This is a
threshold chosen before the run and not moved after it.

## D14 — both footings are bit-identical on every CMB row (an identity, never a pooled average)

No a0 enters the recombination, the background, the hierarchy or the projection. Control C-Z
measures the max relative difference between the canonical (9.3603e-11) and alt (1.1312e-10) runs
over TT/TE/EE/phiphi as **0.0 exactly**. The only a0-dependent numbers in this lane are the B5b
growth-kernel values, which are printed per footing and never averaged; the B5b row carries
NO VERDICT (D10).

## D15 — the DE-evolving background is named, not solved

The record carries an evolving dark energy (`QW5_QCD_DE_JOIN`, CPL `w0 = -0.752, wa = -0.86`) and a
falling `a0(z)`. This lane's Boltzmann engine solves flat ΛCDM at the B2 fit, because that is the
background the CMB fit was made on. B6's `chi^2/dof = 2.8777` is therefore a statement about the
**B2 fit's flat background**, and the CPL re-grade is named as REPORT section 8 item 6. Nothing in
this lane should be read as a statement about the law's own expansion history.

## D16 — K3's instrument compares two different equations (inherited, unchanged)

K3 compares the carried `Phi` (evolved with the (0-0) equation) against the algebraic (0-i)
substitute `Phi_alg = -1.5 H^2 (dsum + 3H wtheta/k^2)/k^2`. The engine never enforces the (0-i)
constraint, so K3 measures the size of that inconsistency, not a numerical error. The instrument is
reused verbatim from `QW6_BOLTZ3_RECONCILE/qw6_b3_checks.py:k3_constraint` so the number is
comparable with the predecessor's 5.582e-03; the row is graded on the frozen line and the
mechanism stays open (REPORT section 8 item 5).

## D17 — K3 is the predecessor's own instrument; this lane's re-implementation was wrong above eta = 250

`qw8_lines.py` first carried its own copy of `k3_constraint` over this lane's `SolverW`. At
eta = 150 it reproduced the predecessor's residual exactly (4.93e-02 / 4.07e-02 / 5.58e-03 / 2.42e-05
for k = 1e-3, 1e-2, 0.05, 0.1), but at eta = 300 and 600 it returned 2.77e-01 and 1.28e-01 where
the predecessor's instrument returns 7.70e-05 and 4.19e-06 — the re-implementation's state at those
eta is not the predecessor's (the likely cause is the `_seed_switch`/`eta_late` bookkeeping in the
copied `integrate`, not the physics). Rather than grade a number from an instrument that does not
reproduce its own control, the graded K3 is the predecessor's verbatim
`qw6_b3_checks.k3_constraint` on the predecessor's engine: **5.5816e-03**. The re-implementation is
left in `qw8_lines.py` as `_k3_local_unused` with this departure attached. The failed
re-implementation is itself a finding: the K3 instrument is not portable between the two engines
without a state-level comparison, which is REPORT section 8 item 5.

## D18 — two controls fail and two rows are therefore NO VERDICT

**C-Q (quadrature, 5.290e-02 against its frozen 2e-02)** guards C1: the projection's k-quadrature is
not converged at the frozen line, so the C1 statistic inherits that error and C1 is graded
**NO VERDICT**. The measurement of C1 itself is printed beside (94.9679 cv at l = 494) and is
consistent with the quadrature diagnosis: the disagreement between n_ref = 16 and 32 concentrates
at the top of the band, exactly where C1's maximum sits.
**C-PP (lensing normalisation, mean ratio 0.00054 against 1e-3)** guards B3: feeding CAMB's own
Weyl through this lane's phi-phi integral does not reproduce CAMB's `C_l^phiphi`, so the integral's
normalisation is not certified and B3 is graded **NO VERDICT**. The most likely cause is a
double-counted primordial amplitude (CAMB's `get_time_evolution` carries its own `A_s`, while the
integral is weighted by `Delta_zeta^2`), which the next wave must settle before B3 can be read at
all; the *physical* defect (the k > 0.02 freeze, D7) is independent of it and is visible in the
l-dependence of the code's own φφ.
**Q-A stays FAIL** even with C1 unreadable: L3, K3 and K-ISW fail on their own measurements, so the
four-line floor is not delivered on any reading.

## D19 — C-Z first failed at 32.85 and the failure was the control, not the physics

`footing_identity(prod, alt)` compared the production run (l_max = 500) with the alt-footing run
(l_max = 350) and interpolated across two different grids inside multipole regions where the
spectra oscillate — a 32.85 "difference" that says nothing about a0. The control is corrected to
compare the two **same-settings** runs (`qw8_twinbase` canonical vs `qw8_footalt` alt) and it then
returns **0.0 exactly**. The first version's number is recorded here rather than silently replaced,
because a control that measures the wrong thing is a finding about the control.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
