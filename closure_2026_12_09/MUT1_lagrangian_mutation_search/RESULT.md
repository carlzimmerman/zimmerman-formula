# MUT1 RESULT: Lagrangian mutation search past ASG1

## Verdict, in plain words

**Frozen word, both footings: BEATS FORM B (carried).** PASSES EVERY GATE: NO. PASSES EVERY GRADABLE GATE: NO.

The search found members that read **11 PASSES / 4 FAILS / 2 NOT DECIDED / 0 NOT GRADED** against form B's 10 / 5 / 2 / 0,
on each footing separately (canonical 1,895 beating members, alt 1,000). Every one of them is form B with one change:
the screen gets a second, **high-field branch** that switches on where the external field g_e >= 1e-10 m s^-2 and
screens the phantom term inside about **0.058-0.067 pc (12-14 kAU) of each body**. That gains exactly one gate: **G2
(wide binaries) now PASSES**. G0, G10, G11 and G13 still FAIL; G15 and G16 stay NOT DECIDED. The 11th PASS uses G5
carried from V3W's Lstep record, hence "(carried)".

**In substance it is a fit, not a find.** The gained gate is bought with one fitted length placed to land the pooled
wide-binary ratio in the narrow Arm A band (canonical band width 0.020). In the fresh-process regrade, **none of the 100
regraded beating members keeps 11 / 4 / 2 / 0 under a +-10 % change of that length** (0 of 100 at both 0.9 x and 1.1 x;
each such change drops it back to 10 / 5 / 2 / 0 by leaving the S4 or EXT band). The best members carry 2 (canonical)
and 3 (alt) fitted constants beyond form B's. A planted-member control (K1) failed on both footings, so the search's
power to pin a target is weaker than the frozen line asked. Adopts nothing; changes no gate word.

## Best member per footing (exact Lagrangian)

Common to both (form B's carrier, unchanged):

- S = S_EH[g] + S_ae[u; c1 = -c3, c13 = 0, c14 = 0] (khronon frame u) + S_QUMOND[Phi, Phi_N] + S_m[psi; g]
- nu(y) = 1/2 + sqrt(1/4 + 1/y) (mu = x / (1 + x)); matter sign +1; charge X = rules
- a0 = c H0 / 5.79 (canonical 9.3603e-11, alt 1.1312e-10 m s^-2)
- cold dark energy share 5.41 x baryons, rules 5 + 6 imposed (form B). kappa = 1/2 and 5.41 FITTED.
- body key x = r / (L (M/Msun)^gamma): reads matter, not the field Hessian, so no S' term at the Sun

**Canonical** (N_fit extra 2): phantom term multiplied by

    S = { gk[x = r / (0.05832 pc)]            if g_e >= 1e-10 m s^-2
        { step[x = r / (25 pc)]               otherwise

Card: G0 FAILS, G1 PASSES, G2 PASSES, G3-G9 PASS, G10 FAILS, G11 FAILS, G12 PASSES, G13 FAILS, G14 PASSES, G15 NOT
DECIDED, G16 NOT DECIDED. Numbers: G1 0.4248 x Park (RGT1 kernel cross-check 0.4248); ARA6 bins chi2 10.111 (line
14.067); pooled S4 1.1719, EXT 1.1739 (band 1.1614-1.1814); planets worst 0.0043 of line; Pal 4 max S 0.

**Alt** (N_fit extra 3): phantom term multiplied by

    S = { logramp[x = r / (0.05513 pc), w = 2.728]   if g_e >= 1e-10 m s^-2
        { step[x = r / (25 pc)]                       otherwise

Same card. Distances to the lines: G1 0.987 (close to the Park bound), bins 0.644, S4 0.724, EXT 0.106. Other alt
beating members (gk at 0.060-0.067 pc) sit at G1 0.37-0.45 x Park, chi2 11.2-11.3, S4 1.216-1.224 (band 1.1917-1.2267).

Ladder 1x / 1.5x / 2x: 11 / 4 / 2 / 0 both footings. At 3x (diagnostic only) a member reaches 12 / 3 / 2 / 0 (canonical
gk x cedge hi branch with logramp lo branch and comp charge; alt gk with gamma -1/6). No PASS word is taken at 3x.

## Funnel and look-elsewhere

| | canonical evolved | canonical null | alt evolved | alt null |
|---|---|---|---|---|
| members | 18,892 | 18,892 | 18,367 | 18,367 |
| stop (i) law | 3,848 | 15,770 | 3,864 | 15,474 |
| stop (ii) health | 2,883 | 2,100 | 3,097 | 1,970 |
| stop (iii) c_T | 400 | 418 | 323 | 401 |
| stop (iv) CMB / G7 / G14 | 191 | 146 | 176 | 134 |
| reach the card | 11,570 | 458 | 10,907 | 388 |
| 11 / 4 / 2 / 0 | 1,895 | 0 | 1,000 | 0 |
| 10 / 5 / 2 / 0 | 4,991 | 5 | 5,178 | 3 |

Surplus evolved minus null at 11 / 4 / 2 / 0: +1,895 canonical, +1,000 alt. The null (random constants) reaches no
beating member, so the surplus is real as a search result; it says the evolved region is found by fitting, which the
+-10 % test above shows is a narrow window. Rows no evolved member passes: G0, G10, G11, G15, G16.

Beating members by origin: canonical GA run 1 1,241, run 2 576, K1 78; alt run 1 675, run 2 319, K1 6; null 0,
controls 0.

## Controls

- K0 and grader controls (19 ok lines in run_main.log): ASG1 slice, bins (TSS1 A4 8.186896 / 9.116849), pooled S4 and EXT, Solver plain Cassini and x_s,min,
  form B = 10 / 5 / 2 / 0 both footings, ASG1 ties, AQUAL card, G13a and G11a at A = 0. All reproduce.
- **K1 planted member: FAILS both footings.** Hidden member switch(1e-10; hi cbox L 0.1151 pc, x0 0.1675; lo step
  25 pc); recovered to 7.74 % (canonical) and 4.47 % (alt) of every target number, line 2 %. Diagnosis from the
  stored runs: (a) the K1 mutation operator also mutates the low-field branch, and both recovered members moved it
  (canonical: step 189 pc x step 0.0023 pc; alt: step 32.5 pc x erf 0.0048 pc), so effort went off the hidden axis;
  (b) the three target numbers (G1, bins chi2, Pal 4 S) are met by several shapes (gk x gk, pow) at the 5-8 % level,
  so the target is degenerate at that resolution. K1 failing weakens any claim that the search would have found
  something better; it does not weaken the regraded grades of the beating members.
- K-MUTATE (a0 x 10): form B BITES both footings (stops at (i), law deviation 2.16); the best member BITES both
  footings (same stop), `mut1_mutate_best.py` (D6).
- Fresh-process regrade (`mut1_regrade.py`): grader controls re-run ok; all 100 regraded beating members reproduce
  11 / 4 / 2 / 0; G1 matches RGT1's kernel template term for every gamma = 0 member; failed checks none.
- Lean: `MUT1.lean` exit 0; `MUT1_MUTATE.lean` (a member planted at 17 / 0 / 0 / 0) exit 1.

## Limits

- Runs completed: 2 of 4 planned per footing (canonical run 2 stopped at generation 43, alt run 2 at 36); the wall
  guard counted two watchdog stalls (D4, D5).
- Body-key screens read the body's mass, not the field; the force from the matter response of such a key is not
  evaluated (outside NOGO2's A7 classes, as frozen).
- G5 is carried, not regraded. G8 and G14 for env charges are provisional (none of the best members uses one).
- The smoke runs (D1) had already shown an 11 / 4 / 2 / 0 member before the main run; the main run reproduces it.

## Departures

D1 smoke disclosure and implementation points; D2-D5 watchdog and disk lines (nothing graded changes); D6 K-MUTATE on
the stored best member. See DEPARTURES.md.

## Files

FROZEN_CRITERIA.md, DEPARTURES.md, mut1_core.py, mut1_search.py, mut1_regrade.py, mut1_mutate_best.py, mut1_lean.py,
run_mut1.sh, watch_pid.sh, watch_disk.sh, mut1_main.json/.out, mut1_regrade.json/.out, mut1_mutate_best.json,
MUT1.lean, MUT1_MUTATE.lean, MUT1_lean.out, MUT1_MUTATE_lean.out. The run logs (run_*.log, watchdog_main.log) are git-ignored and kept locally; mut1_main.out and mut1_regrade.out hold their results.
