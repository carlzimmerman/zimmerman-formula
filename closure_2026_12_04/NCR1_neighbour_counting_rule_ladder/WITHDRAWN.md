# NCR1 WITHDRAWN before any script or data number: the premise in section 1 of the criteria is false

The criteria (origin 061ca5e1aa) are withdrawn, and the lane is not run. No script was written. No number was formed
from the data, and no model was built. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
G11a's frozen word (FAILS / FAILS) is unchanged. FBR1 A2 stands. Adopts nothing.

## The false premise

Section 1 of the criteria says:
- that the harness's reference layout carries a cold mass of "X times the lens's baryons alone", with X = 5.41;
- and that A2's fix therefore removes the X M_b,nbr that neighbours inside r_ta brought.

**What the layout actually carries.** The layout's X is not 5.41. In `rgk1_layout.npz` it is 59.486 (canonical) and
59.503 (alt), for every node. `E.M3(p, x_ta)` equals that X exactly (m_nfw(x_ta / x_s) / m_t = 1 to 0.0).

**What that number is.** It is PD1's share as stored in ONE1's `one1.json`
(`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/FROZEN_CRITERIA.md` line 22), the "Lagrangian turnaround dust;
59.5 M_b at z 0" (`closure_2026_11_09/PD1_phantom_is_dust/AMENDMENT_A1.md` line 10).
- It is the cold charge of the galaxy's whole turnaround region, built from the region's Lagrangian volume.
- It is 5.41 times about 11 M_b of the region's baryons, not 5.41 times the galaxy's own baryons.
- So the reference layout already holds the charge of whatever baryons sit in the region, satellites and neighbours
  included. That is A2's premise, and it is right.

## What follows

- **R1 and R2 count neighbours' charge twice.** R1 gives each neighbour inside r_ta its own layout. R2 adds X M_b,nbr
  to the lens's share. Both add charge on top of a share that already holds it. Neither is a charge-conserving reading of
  rule 5, so the ladder test as frozen would not test what it says it tests.
- **The one legitimate variant moves the model too little to matter.** That variant scales the Lagrangian share with
  the measured excess of region baryons. On W10 the excess inside r_ta is -0.05 to +0.58 M_b against about 11 M_b of
  region baryons. That scales the share by at most about 5 %, or about 0.02 dex. The 0.5-1.1 Mpc gap is 0.185 dex. A
  lane on that variant would have no power to decide the gap.

## How it was caught

The script was being designed from the layout code (`rgk1_layout_eval.py`). Reading the layout's stored X, a model
input that involves no lensing data, gave 59.49, not 5.41. The record's own definition of the share was then read in
RGK1's criteria and in PD1.

## What stands

- The KiDS 0.5-1.1 Mpc gap's reading is unchanged: isolation leakage, with two accounts at equal strength (KSY1,
  origin 8499183abb; KSI1; KSI2).
- A2's counted-once convention is unchanged.
