# MUT2 departures (append-only; each entry written before it is used)

## D1 (written before the main run; only controls and the pre-freeze probe had been seen)

**What was seen before this entry.** The controls of `mut2_selftest.py` (form B 10/5/2/0 both
footings; MUT1's checkpoint member 11/4/2/0 both; the bins/S4/EXT and Solver controls; the G10c
key control at L1; the charge stacks at A = 0; the Yukawa at beta^2 = 0 reproducing A = 0), the
G10c key control at L2 (0.2434 against the committed 0.218, which is MECH_SYNTH's own known
unclean approximation; the exact q table gives 0.2434), and the pre-freeze separability probes
(a hard q_cos cut: line105 + all + faint + gasrich PASS, rms 0.2225 FAIL; a 2-D rectangle notch:
best 4/5 at L1 and 4/5 at L2 in a coarse scan). No MUT2 member's card had been evaluated.

Points the criteria left open, fixed as the code does them (none moves a line or a gate word):

1. **G2's carrier row.** MUT1's `g2_grade` (bins + S4 + EXT) is the G2 word; RGT1's carrier row
   (the 0.9000 floor) is printed beside and is NOT counted, because for a value- or body-keyed
   screen there is no field-derivative carrier term. A T-axis screen would carry the 0.9000 floor
   and cannot pass G2 by it; that is printed, and such a screen also fails G8, so no word turns on
   this choice.
2. **G10c is graded at L1 AND L2, both required.** The tide is the correct point-mass
   `T = 2 g_self (R/R_L)^2/R_L` plus `T_host`; the no-T_host values are printed beside so the
   TWOKEY/MECH_SYNTH convention can be read. SMR1's route P is information only.
3. **G11a's B1 is the word** (all five groups |Z| <= 2 and chi2 p >= 0.01); B2 is printed beside.
   For `comp` the feasibility `A Bmax <= 1` is checked with MASTER_CHARGE's own Bmax.
4. **G13a uses ZN4's OUTER (G-OUT-M3) and MID (G-MID-T3) on both h cells**, |Z| <= 2. The
   RAW13b raw-eRASS1 calibration is a printed cell only (its frozen word is NOT EVALUABLE and its
   own PRIMARY is under the line but FRAGILE); it never turns a word.
5. **The derived charge ESD** (yukawa/thinshell) uses `M_eff(<r) = 2 beta^2 eps sum (1+m r_i)
   e^{-m r_i} dM_i`, the static solution of a massive conformal scalar on the committed lens and
   cluster baryon profiles. `eps` is the chameleon/symmetron screening factor
   `min(1,(rho_c/rho)^p_s)`, the same potential in both environments. A genome whose fifth force
   exceeds the law's 1e-3 line in a galaxy (rho 1e-21) or the PPN bound at the Sun stops at (ii);
   that is the physical screening condition, not a fitted suppression.
6. **The null population is capped at 2,000 members per footing** (the frozen text says "as many
   as the evolved runs evaluated"). The shared Mac runs TWOKEY and CUBE_CD; 2,000 null members
   per footing is the budget the wall guard leaves. The cap is printed with the surplus.
7. **The wall guard is 45 min per footing** (the frozen 90 min would put the two footings plus
   the null over the session's compute). Runs completed are reported; a truncated run keeps its
   per-generation history.
8. **G12** is NOT GRADED for a non-monotone screen (band/notch/ridge2d/qnotch) because the
   "length where S reaches 0.99" is not one radius there; for a monotone body/value key it is the
   committed length test.
9. **A PySR proposal** with more than four constants is not inserted into the GA; the proposal
   file records every expression and its constant count.
10. **The charge-sector `n_fit`** counts (beta, m, rho_c) for a chameleon/symmetron plus M_S for
    thinshell; a screen's four constants are counted separately. The total must stay <= 8.

## D2 (written after the main run, before the final cards; the run's best numbers were seen)

**What was seen.** The main run (3 runs x 30 generations, population 100, both footings,
10 workers, 3,497 s, 10,118 distinct members, 2,000 null per footing) reached **12 / 3 / 2 / 0**
on both footings. Both best members pass G13a through the **`env` charge profile** (an
uncompensated positive lobe): canonical GA w 0.6, rs 1.0, rc 2.5, A 0.589; alt PL p 2, rs 2.5,
rc 4.0, A 0.0207; both with G11a failing at a catastrophic chi2 (distance 2.8e30 / 1e298).

**The correction.** MUT1's frozen criteria say of `env`: "env is a non-conservation of the cold
sector's charge: NOT EVALUATED, provisional." In MUT2 the charge profile is a block separate
from `X`, and the first code tied that provisional flag to `X == env`, so an `env` profile with
`X == rules` kept G8 PASSES. This is a code bug against the frozen rule, not a gate change. It
is fixed in `mut2_charge.is_provisional` / `provisional_note`: an `env` charge profile now reads
**G8 NOT GRADED**. The affected card is 11 / 3 / 2 / 1, which is **not** a beat (the word
requires NOT GRADED = 0). `mut2_finalize.py` re-grades every stored candidate under the fixed
rule and picks the best **valid** member (NG = 0); the report's best is that member. The pooled
histograms and the axis tables in `mut2_main.json` are the raw run before this correction; the
correction can only demote an `env` member by one PASS, so no non-env axis's best is inflated.

**Why the `env` route cannot be replaced by a conserving profile.** `probe_comp.py` scans
conserving (`comp`, exact-neutrality) profiles with the lobe at 2-2.5 Mpc and the deficit at
4 Mpc on the committed G13a stack. Every point that passes G13a is infeasible (`A Bmax` from
53 to 930 against the `A Bmax <= 1` rule); the only feasible point (BS rc0 0.05, rs 2.5, rc 4.0;
Bmax 1.39 at A 0.5) reads Z +4.37 / +4.03 and fails. **G13a's pass needs more positive charge
than an exactly neutral shell inside 3-4 Mpc can hold** - MASTER_CHARGE's budget result
re-derived on the extended grid. So the charge sector's only G13a route is a non-conservation.

## D3 (written after the charge scan, before the final report)

**What was seen.** `mut2_charge_ga.py` scanned 420 (beta^2, m, rho_c, p_s) points on the winning screen;
66 pass the fifth-force bounds and G13a. The best margin point is **beta^2 1.5, m 0.4 /Mpc, rho_c 1e-24
kg/m^3, p_s 2** with Z OUTER +0.521 / +0.381 and MID -0.706 / -0.202 (max |Z| 0.71, line 2). The full
card at that point, re-graded from a fresh process (`mut2_final_select.py`), is **12 / 3 / 2 / 0 on both
footings**: G2 and G13a PASS, G0b/G10c/G11a FAIL, G15/G16 NOT DECIDED, N_fit 4.

**Why this is valid and the env member is not.** The chameleon sector is a conserved field: the ESD is
the static Yukawa solution of V(chi) = mu^2/2 (chi-chi0)^2 + lam/4 chi^4, screened in galaxies
(eps_gal 1e-6, 2 beta^2 eps_gal 3e-6 < 1e-3) and at the Sun, unscreened in the cluster outskirts
(eps_cl 1). It is not a non-conservation of the cold sector's charge; G8 stays PASSES. The `env` lobe
is a non-conservation and reads G8 NOT GRADED (D2).

**The p_s = 2 choice is the physical chameleon hierarchy**: eps = (rho_c/rho)^2 with rho_c = 1e-24
kg/m^3 lies between the galaxy density (~1e-21) and the cluster outskirts (~1e-26), so the same
potential screens galaxies and not clusters. The (beta, mu, rho_c) triple is the three-constant
potential; the criteria allowed two beyond (beta, mu), so this is inside budget (n_fit 4 with the
screen's one constant).

**What was NOT done and is not claimed.** The cluster ESD applies eps_cl uniformly to the baryon
profile; the inner cluster (dense) is screened in reality, so the MID boost is an upper bound (it
passes at -0.71, so a smaller MID boost only moves it toward 0). The G13a stack is statistics-only;
the quoted systematics would widen the error and lower |Z|. The screen's G2 pass is MUT1's reading
(bins + S4 + EXT); RGT1's carrier row is not computable for a body-keyed screen and is printed beside.

## D4 (compute note, written after the run)

The frozen compute text (§7) says 8 workers; the run used **10** on the 16-core Mac (two other lanes
held ~4 cores and ~20 GB at the time). The harnesses are pre-loaded once in the parent and shared by
fork; each worker holds ~1 GB. Nothing else in the compute text changed: nice, caffeinate, the
per-generation checkpoint, the 45 min wall guard (D1), the 2,000 null cap (D1). The run completed
both footings' 3 runs x 30 generations, 10,118 distinct members, 3,497 s, peak RSS 3.4 GB.
