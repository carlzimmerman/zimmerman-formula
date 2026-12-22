# CSW frozen criteria: which side of the switch are the light clusters on, and do the cluster data feel the switch?

2026-12-21. Committed alone, before any script or number of this lane. TEST lane: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L*
FITTED; footings printed side by side, never pooled. Cold dark energy, never a particle.

## Why
Rule 6 (adopted 2026-11-29): a system slower than v*(z) carries the law unscaled inside R_3 and the reference share outside; a faster one carries
the cold reference everywhere. The joint cluster fit (JCF1, 17 rows) uses the cluster rule for every system. v* falls as 1 / H, but light samples
(eFEDS at 5e13, part of XXL) may still sit below it, more so on the alt footing. No lane on record applied the switch to them (search of RESULT files,
this date). The CLD lanes (655e7c6639) cover ten other doors; none is this one, and this lane only reads their joint-fit tool.

**Not blind.** Every row's present value is known (eFEDS +0.27 and +0.39 dex, HSC +0.14 / +0.12, XXL -0.03). CCF1's forest numbers are known in part.

## Rule as run
Speed v200 of each system from the record's own fair-share mass at 200 rho_crit(z), as JNT2; boundary f v*(z). Below it: cold mass inside R_3 = the
law's own, from g^2 / (a0 + g) = g_N with the system's enclosed baryons; outside, the reference's cold profile rescaled so the total at turnaround
is unchanged (XJ1's exact junction). R_3 from XJ1's shell runs. Above it: untouched. The change enters by the one function all graders call for the
cold share (as CFF1 did). Row shifts are taken with the record's gas beyond R500 and put into `cld_joint.py`; gas, stars, errors as JCF1.

## Part 1: rule 6 as adopted (f = 1), graded
Count of systems below the switch per sample. Joint chi-square against JCF1's 22.30 / 20.42.
Words, per footing: **HELPS** (falls by >= 4 at both h) / **HURTS** (rises by >= 4 at either h) / **NO CHANGE**. KiDS rows and X-COP are re-run only if one of
their systems is below the switch; if they cannot be re-run, that is said and the word carries [KIDS ROWS NOT MOVED].
Printed, not graded: the law at every radius with no budget, below the switch.

## Part 2: how high may the switch be?
f = 0.5, 0.75, 1, 1.1848 (CCF1's addendum), 1.5, 2, 3, and CCF1's constant cooling ceilings (lowest, median, highest; law speed).
Words, per footing: **CLUSTERS LIMIT THE SWITCH AT f** (first f where chi-square rises by >= 4 over f = 0 at either h) / **CLUSTERS SET NO LIMIT UP TO 3**.

## Part 3: is there a step at the switch, cluster by cluster?
LoCuSS, CCCP, CLASH, XXL: residual r_i = lg(lensing mass or signal / cluster rule), and template T_i = lg(rule-6 prediction / cluster-rule prediction),
zero above the switch. Fit r_i = c(sample) + A T_i, weights from the sample's own errors plus its own scatter. A = 1: the switch is there. A = 0: it is not.
Words, per footing: **STEP SEEN** (A within 2 sigma of 1 and > 0 at 2 sigma) / **NO STEP** (within 2 sigma of 0 and < 1 at 2 sigma) / **NO POWER**
(sigma_A > 0.5, or both or neither allowed).

## Known answers and twin (a failure: NO VERDICT for that part, unless a bug is found and disclosed)
- KA1: f = 0 returns the stored rows of the graders to 1e-6 dex, and the joint tool 22.30 / 20.42.
- KA2: cold mass inside R_3 against a second solution of the law (bisection) to 1e-6. KA3: cold mass at turnaround unchanged to 1e-6.
- KA4: X-COP's 7 clusters with JNT2 speeds all above the switch.
- Twin: f = 100 (everything on the law's side) with a0 x 10 must raise the joint chi-square by >= 10.

## Expectation, written now
Part 1 NO CHANGE (75 %): the lensing bands lie mostly outside R_3, where the total is fixed. Part 2: no limit below f = 2 (60 %). Part 3: NO POWER (70 %).

## What each outcome means
HELPS: the light-cluster miss was partly a rule not applied; needs a blind re-run before it is used. HURTS: form B as adopted does worse on light clusters
than the joint fit says, and that must be stated. NO CHANGE: the light-cluster miss is not about the switch, and this door is closed. "Solved" is not a
possible word of this lane.
