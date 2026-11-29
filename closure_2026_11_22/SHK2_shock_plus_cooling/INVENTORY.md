# SHK2 INVENTORY: is "shock plus cooling" already closed? (2026-11-22, written before FROZEN_CRITERIA.md)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (scripts are modified
copies of SHK1's, in this folder). Cold dark energy is a gravitating field component, never a particle; the "fluid" is
the clock's conserved charge with an internal-energy degree of freedom (SHK1's model). kappa = 1/2 FITTED; not theory
closed. A parallel lane (RAD1, `closure_2026_11_22/RAD1_slow_sink_window/`) asks whether a slow field can SUPPLY the
channel; SHK2 asks only whether the channel, if supplied, is SUFFICIENT. SHK2 does not read or touch RAD1.

Read for this inventory: SHK1 (RESULT, FROZEN_CRITERIA, AMENDMENTS A1-A6, INVENTORY, run_commands, shk1_fluid.py,
shk1_grade.py, shk1_diag.py, shk1_kth.py, run_S1_*.sh, shk1_grade_S1.out, shk1_kth_S1.json), STP1 RESULT, DSW1 RESULT,
VSH1 RESULT (head), AKS1 RESULT (Part T and the control run), COOL1 README head, sol61_push/cooling_assembly_2026_10_23
(RESULT and AUDIT heads), THEORY_ASSEMBLED_2026-11-10 (rules 4-6, section 3), RRG1 z 0 rows (masses 9.4 / 10.45 / 11.5).

| lane | what it closed | does it close SHK2? |
|---|---|---|
| SHK1 (this folder's parent idea, 2026-11-22) | heat-paid, entropy-keyed per-element switch, NO cooling: about half the charge pays (a grid checkerboard), the switched half is re-heated by hot neighbours, pressure carries ~70 % of the held weight (T2 fails), layout 0.08-0.26 dex off the law. Its last line: "this model has no channel that removes the re-supplied heat" | No. SHK2 adds exactly that channel. SHK1 is SHK2's no-cooling control C1 and its MUTATE "cooling off" |
| AKS1 Part T (toe_2026_11_10) D-V(o): viscosity with the heat REMOVED | closes on T4 (Gauss: net polarization charge in a free-fall-bounded ball is 0) and T5 (T-DEP: a static dust of action (A) is one function of depth and over-captures 3.6-8.4 x at SPARC radii) | Not as posed. AKS1 works in action (A) kept whole, with no switch and no held phase; the static charge there is (A)'s dust. In SHK2 the static state of switched charge is the held law (rule 4) by construction (SHK1 KA-S), and unswitched cooled charge has no static state but collapse (that is control C0). T5's over-capture is the same kind of failure SHK2's over-concentration check looks for, so it is carried in as a prior |
| AKS1 D-A / F3 ("Theorem 8"): a local sink built from G, c, a0 has rate <= a0/c or (v/c) per period: c/v too slow | exact for any sink whose only speed is c | Bounds the SUPPLY, not the sufficiency. SHK2's cooling rate (sigma/c_psi)^n / T_dyn needs a speed c_psi of order v_f (100-250 km/s), i.e. a new slow speed or field (RAD1's question). With c_psi = c the rate is (v/c)^3 ~ 1e-9 per T_dyn and SHK2 reduces to SHK1. SHK2 states this: every grid point is a hypothetical slow channel |
| STP1 (2026-11-22) positive control: friction (a kinetic-energy sink) with switch at the k-th apocentre | ungraded (its harness fails KA-C): stops 16/16, holds 4/16, over-fills R_k (D_k to 1.86) | No. STP1 removed kinetic energy of cold dust with a count switch. SHK2 removes INTERNAL energy of shocked charge with SHK1's entropy key and heat payment. STP1's over-fill is a prior for SHK2's C0 and over-concentration check |
| DSW1 (2026-11-22) NG-L | a conservative per-element counter cannot count; escape needs "drop E2, keep the memory per element, add an escaping radiation continuum ... at least about 1.3 v_f^2 per unit charge" | No; it names SHK2's route. SHK1 is the per-element memory (entropy) plus the element's own heat; SHK2 adds the escaping continuum as an assumed cooling law. DSW1 proves only that an outlet is needed, not that one suffices |
| VSH1 (2026-11-10/11) | with the law on from the start and heat kept, the charge SETTLES BY SHOCK (post hoc A1; regraded CONFIRMED in SHK1 Part A); amount short in FLD1's supply | No. No switch, no cooling |
| sol61_push/cooling_assembly_2026_10_23 | in an older inherited action, weak periodically breathing clouds radiate in a massive phase channel too slowly (time / age >= 5e3) to shed a binding-energy budget | No. It bears on SUPPLY (can a field radiate fast enough), which is RAD1's question; SHK2 assumes the rate |
| COOL1 (rebuild_2026_10_22), CFG343 / 371 / 581 / 582 / 883 / 934, MF1, X51 | baryon (gas) cooling thresholds and floors for the halo-mass scale T and cool cores | No. Baryon cooling, not cooling of the clock's charge |
| SE1, EN1, QX13 (closure_2026_11_06) | entropy-keyed stiffness / entropy field setting the cold amount / a hot sector as the halo: FAIL | No (as in SHK1's inventory): they set an amount by entropy; SHK2 keys only when an element may switch, and the held layout is the law where it switches |
| THEORY_ASSEMBLED rule 5 (hot branch) | rich clusters: full share, collisionless; above v_vir = 265.8 / 288.1 km/s part of the charge sits in a core; a rule, not a solution | Not a closure. It is the cross-check for SHK2's cluster-like cell: if cooling makes the hottest charge stand on the law, that works against rule 5's hot branch |

**Verdict of the inventory: NOT ALREADY CLOSED.** What is new in SHK2:
1. An explicit sink of the clock fluid's internal energy (an ASSUMED cooling law, the brief's form), booked in an energy
   ledger (kinetic + gravitational + E_W + internal + radiated, conserved), added to SHK1's model unchanged otherwise.
2. The sufficiency question on SHK1's harness: with the re-supplied heat removable, does the heat-paid entropy-keyed
   switch end cold, held and on the law?
3. The cooled-but-unswitched collapse (C0) and the cluster-like cell under the same cooling law.

**Points carried into the criteria.**
- **Cooling fights payment.** The switch is paid from the element's heat. Cooling removes that heat, so a fast channel
  can starve the payment (keyed elements radiate their heat before it reaches their cost) and can keep the entropy
  key from latching at all. A slow channel leaves SHK1. Whether a window exists in between is the question.
- **The checkerboard.** SHK1's f_held ~ 0.5 came from neighbours expanding and cooling adiabatically below their own
  cost (heat / cost 0.38-0.39). An extra sink can only lower that ratio. So the f_held >= 0.794 line is the hardest
  line here, and SHK1's pooled arm (0.74-0.76, over-concentrated) is the prior for what more switching costs.
- **Mass scaling.** t_cool / T_dyn = A (c_psi / sigma)^n with sigma ~ v_f ~ M_b^(1/4). A FIXED physical c_psi cools hot
  (massive) systems faster than cold ones. So any c_psi that cools galaxy charge cools cluster charge faster, unless the
  galaxy window is closed. The grid is in units of each cell's v_f; physical km/s are reported per cell. v_f is about
  75 / 137 / 250 km/s at log M_b 9.4 / 10.45 / 11.5 (canonical); RRG1 has no row above 11.5, so 11.5 is the
  cluster-like cell (it sits at rule 5's v_vir threshold, not at rich-cluster mass) and rich clusters are reached only
  by the scaling.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
