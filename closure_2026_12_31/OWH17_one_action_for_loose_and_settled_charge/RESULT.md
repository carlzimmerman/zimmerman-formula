# OWH17: one action for loose and settled calm charge, with the even clock

1 January 2027. **Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.**

**In plain words.** In this theory a cold field around each galaxy supplies the extra pull, and the field also pushes on itself. In the rules now used when things move, every galaxy's halo has a push of its own, and field that belongs to no galaxy yet, the loose part, feels the push of every halo. So far that was a recipe for a computer. Here it is one set of equations that fits together with Einstein's gravity. The set holds: no new kind of wave appears, gravity waves keep the speed of light, the early universe is as before, and there is a lowest energy. It has **one fault**. Where the loose field is so dense that its own pull switches the push on, and the pulls of two or more halos reach the same place, loose field and halo field draw apart by themselves.

**Word: IT DOES, AT A COST.** F3 fails, as the [frozen page](FROZEN_CRITERIA.md) expected. One more thing belongs next to the word. The line for gravity waves (claim D) passes as it was meant and is missed under a stricter reading, and this was noticed only after the numbers were there. Whoever takes the strict reading has to say IT DOES NOT ([D2](DEPARTURES.md)).

**The push's part of the action.** i = 0 is loose charge, k = 1..n are halos; D_i = 4 pi G grad(chi_i)/a0:

    Int sqrt(-g) { Sum_(i=0..n) [ D^m chi_i (D_m y_i + y_i a_m) + nu_i y_i + zeta_i^m D_m nu_i ]  -  W }
    W = (a0^2/4 pi G) { U(|D_0|) + Sum_k [ U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|) ] },   k_ij = K_ij - h_ij D_m Lam^m/N

| claim | | canonical / alt |
|---|---|---|
| A1 law, by algebra | pass | lone round halo: g_N = g^2/(a0 + g) - eps g, whatever share is loose; a kind without charge is invisible |
| A2 push = slope of the energy, 12 bits, 3-D grid | pass | worst 0.56 per cent (allowed 2) at 256 cells; 32.7 and 7.55 at 64 and 128 |
| A3 a bit changes kind | pass | worst 4.45 per cent (allowed 5); it is the bit's own mass and shrinks with it |
| B count by hand, any W | pass | [COUNT.md](COUNT.md); exact for 20 random W |
| C1 96 patches at rest | pass | no extra motion; matter as in the slow limit to 7e-8 |
| C2 exact counts, 18 random states, 12 with streams | pass | none extra; OWH12's clock leaves half a motion on the 9 unbalanced ones |
| C3 7 boxes with moving lumps, 4 strengths | pass | one zero each, the clock's pace; the next value keeps its size |
| D waves, early universe | pass as meant | omega^2 off k^2 by at most 1.8e-13 / 1.7e-12 of it, 0.00025 of a flat patch's own error; the same number at every length, so not another speed: short waves run at light's. All charge loose and even: exactly as with no push; H^2 without a factor |
| E one answer: loose charge and ten halos in one place, pushes to 1,500 a0 | pass | 0.27 / 0.39 (allowed 1) in a box of 100 Mpc |
| F1 a lowest energy | pass | F >= -(2.28/eps) M_s (G M_0 a0)^(1/2) - the walls' part, for any number of halos |
| F2 one halo's pull, or loose pull below the threshold | pass | no falling direction outside the walls in a million states |
| **F3 no falling direction anywhere outside the walls** | **fail** | below |
| G the books | pass | energy and momentum kept; helper 3.0e-8 / 3.5e-8 of the pull's depth (allowed 1e-4) |
| H weight of W over the charge's own | pass | 8.32e-5 / 9.15e-5 at 5e14 Msun (allowed 1e-4) |

Known answers and all three sabotages came out; with the even clock the first sabotage shows only where charge streams.

**The cost, F3.**
- **Where.** The loose charge's own pull is above the threshold, 0.074 a0: 5.0e13 / 6.0e13 Msun of it within 1 Mpc. And the **pulls** of two or more halos are there; their charge need not be.
- **How fast**, in the full action, over free fall. Two or five halos: at most 1.3 for loose pulls of 1.01 to 7 thresholds (1.0 without the fault), 18 in the thin skin where the pull just reaches the threshold, 5 at 12 thresholds and 9 at 27. It grows about as the root of the number of halos: with the pulls of ten, 2.6 at 1.01, 55 in the skin, 7 at 12. With a hundred, 80 in the skin; from 1.01 on a middle place is steady and one place in a hundred has up to 3.2. The rate is the same at every length, and F1 sets an end.
- **Below the threshold** a loose medium is no worse than ordinary cold matter.
- **Is the theory there?** In LTF1's cluster the loose pull reaches at most 0.78 (set J) and 0.82 (set P) of the threshold ([CAN1's audit](../CAN1_the_candidate_on_one_page/AUDIT.md), line 53). So no, but not by much.

**Found on the way, no vote: many galaxies add up.** The law counts the push's first step, 0.08 a0, once for every halo whose pull lifts the sum over the threshold. So loose charge a little below the threshold is pushed outward by many halos at once. Mean push on a sphere of 0.6 Mpc, with 100 galaxies of 5e10 to 5e12 Msun at random within 1 Mpc ([owh17_extra.out](owh17_extra.out)):

| loose pull over threshold | 0.6 | 0.8 | 0.9 | 0.95 | 0.99 | 1.01 |
|---|---|---|---|---|---|---|
| push outward, a0, canonical / alt | 0.08 / 0.06 | 0.16 / 0.12 | 0.34 / 0.25 | 0.80 / 0.59 | 3.0 / 2.7 | -0.10 / -0.11 |

For scale: all of a cluster of 5e14 Msun pulls inward with 0.74 / 0.62 a0 at 1 Mpc. This keeps loose charge short of the fault only in part. In a crude round run, no vote, with galaxies that stand still ([owh17_shells.py](owh17_shells.py); [canonical](owh17_shells_canonical.out), [alt](owh17_shells_alt.out)), loose charge that grows sixfold in 10 billion years is held at 0.94 to 0.98 of the threshold at 1.5 and 2 Mpc (2.2 to 3.6 without a push), but at 0.5 Mpc it gets through, to 1.5 to 2.4, and charge that falls in freely is not held at all. **No number in the table above changed through this run.** The effect comes from GRH2's energy, not from this action. [LTF1's rules](../../closure_2026_12_29/LTF1_the_final_check/RULES.md) have two halos, the galaxy's and the cluster's own, so its runs cannot show it.

**Still by hand:** what a touch does; who belongs to which halo; how much calm charge there is; D0, eps, b and the step's shape. (F4, no vote: the energy does not ask a halo to fall into kinds. Whole it has -1.82, as two equal kinds -1.37, in units of M (G M a0)^(1/2). Only the innermost 0.04 per cent of a heavy halo's charge would gain by leaving it.)

**Limits.**
- **Weakest point:** what F3's drawing apart does in the middle of a heavy cluster is not known. The one run in motion here is round and cannot show it.
- In a box as large as the horizon, one answer is proved only for pushes up to 14 / 10 a0 with loose charge and ten halos in one place.
- H is near its line: above about 7e14 / 6e14 Msun of calm charge it would be missed.
- Small ripples, flat patches and boxes. No proof that the full equations always have an answer, no black holes, no quantum corrections. One program, no blind second way.
- No open test of the theory is mended by this. Whether kinds agree with gate G7 is Carl's ruling.

**What would overturn it.** An extra motion on any patch, a second zero in any box, or a state below the floor, with this W. For the cost: a W that is the same below the threshold and has no falling direction above it. The count would hold for it as it stands. None was tried.

**Files:** [frozen page](FROZEN_CRITERIA.md), [departures](DEPARTURES.md), [count](COUNT.md). Programs owh17_law, _algebra, _patch, _box, _slow, _energy, _extra, _shells (.py), outputs (.out) beside them.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
