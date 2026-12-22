# FAILS AT the static law, on both footings. The action's own equations give ordinary matter no hold on the scalar, and forbid a halo at rest. The one rescue FAILS AT light, on both footings.

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria `CANDIDATES.md` (committed alone; not blind, disclosed there). The words
cover integrable Weyl geometry with one scalar and one given time direction, as published in arXiv 2510.17704v3 and in the versions listed. UNREVIEWED.

## In plain words

Suppose the unit of length could differ from place to place, set by a field, with all laws written so that nobody notices the choice of unit. A published idea says this field gathers around
galaxies, pulls on stars as observed, and bends light. We took the published recipe for the forces and worked out its equations again from the start. Two things go wrong. First, if
ordinary matter follows the rule that nobody notices the unit, then matter cannot disturb the field, so a galaxy gathers no halo. Second, if a halo were put there by hand, nothing
would hold it up against gravity, and Einstein's equations do not accept that. One change lets matter pull on the field: let matter feel a different unit of length than gravity does. Stars then feel the extra pull, but light does not, and
telescopes see light bent about as much as the stars' motions ask for.

## Words

| version | canonical | alt |
|---|---|---|
| the action (V1 vector index down, V2 index up, V3 vector varied) | FAILS AT the static law | FAILS AT the static law |
| R, the rescue: matter reads exp(2 q sigma) g, any kinetic function | FAILS AT light | FAILS AT light |
| P, the paper's equations taken as given | FAILS AT the static law (Bianchi) | FAILS AT the static law (Bianchi) |

The action's fail holds for any value of a0, which is why the two footings read alike.

## The equations that carry it

1. **No source.** In Einstein gauge matter does not contain sigma. For every treatment of the vector, the scalar's equation is
   d/dr [ e^(a-b) R^2 ( (alpha+4) sigma' + (beta/a1) e^-b sigma'^2 ) ] = 0 (e^2a and e^2b are the time and radial parts of the metric, R the areal radius).
   With alpha = -4 a regular body then has sigma' = 0 (Lean `no_charge_no_pull`). The paper gets a baryon source because it adds the trace of the metric equation, matter included, and leaves out the matching
   change of matter under the scalar. The record had this for a varied vector (WEYL_SOURCE.md section 5); it is now shown for a given vector too.
2. **No halo at rest.** With the scalar's equation met, div T_r = 2 (Box sigma + X) a', where a' is the pull. Einstein's equations need zero, so the halo density, proportional to
   (Box sigma + X), vanishes wherever there is gravity (Lean `no_static_halo`). This does not depend on step 1 or on the matter coupling.
3. **The paper's stress.** Its eq. 79 leaves out the change of the connection inside the second-derivative term. With it, the halo is pressureless, of density +2, -2 or 0 times
   (Box sigma + X)/(8 pi G), depending on whether the vector is given with its index down, up, or varied. The printed stress is not conserved at first order: its divergence is minus the gradient of Box sigma.

## Steps

1. **Count.** The cubic term is put in. phi^4 F(|D phi|/phi^2) respects the scale symmetry for every F (Lean `any_F`). Two free functions (F, the switch h). Numbers: beta/a1 (this is a0), alpha (set to -4 to remove
   the ordinary term), lambda, two edges of the switch, two edges of an outer cut-off: seven. One given vector, with a three-way choice that decides whether the halo has mass +1, -1 or 0.
2. **Static law**: fails as above. Shape, if the source is granted: g = g_N + sqrt(a0 g_N), a neighbour of the law and never equal to it (Lean `not_the_law`). It is up to 0.097 dex high without the switch, and between -0.113 and +0.082 dex with it.
   F can be solved backwards to give the law exactly, which makes it an input.
3. **Light.** If the source and the halo are granted, the paper's metric bends light as an equal ordinary mass does: ratio 1.00. The factor 2 the paper prints and worries about is a choice of coordinates. In the
   rescue, M_lens/M_dyn = g/(a0 + g) = 0.27, 0.16, 0.10 at g_N/a0 = 0.1, 0.03, 0.01, against a line of 0.7 to 1.1.
4. **Planets** (information). Without the switch the extra pull at Mars is 3.5e8 (canonical) or 3.8e8 (alt) times the line. Inside the action the switch does not work: the flux never exceeds 0.35 a0, so there is no
   solution near a star (Lean `switch_no_solution`). The paper says it lays the switch on the solution by hand.
5. **Expansion** (information). The paper turns the scalar off when it changes in time, leaving a constant. Its energy is dark energy only, chosen by lambda; no version gives a part that falls as the cube of the scale
   factor in the radiation era. So it supplies no cold dark energy for the CMB, and the paper says it leaves cosmology as it is.
6. **Clusters** (information). The paper's Coma numbers need a0 = 1.55e-10 m/s^2. With this record's a0 its better case B gives 50.0 (canonical) or 54.0 (alt) of the measured 65.5 +- 7.9 (1e13 Msun), short by 2.0 or 1.5 sigma; its case A
   by 2.9 or 2.5. Case B counts each galaxy's halo as if the gas were absent. The force it uses does not follow from the action.

## Attacks on these words

1. A constant flux that is not zero: singular at the centre of any real body, and not tied to its mass. For alpha below -4 there is also a constant pull a1 |alpha+4|/beta with no source; it knows nothing of the baryons.
2. Giving the vector its own dynamics: with a unit-length condition, the second-derivative term is absorbed by the multiplier, so its stress is V3's (no halo).
3. Letting the vector fall: the identity then says the halo is free-falling pressureless dust with a free starting amount. That is not a halo at rest and not a law tied to baryons.
4. The rescue with the halo kept: step 2(b) holds for any matter coupling, so that halo is still forbidden, and light still sees the baryons only.

## Not done

A matter metric that also contains the vector (a second light cone, TeVeS-like). Halos that change in time. Non-integrable Weyl geometry, Weyl curvature squared, quantum effects. The transition region with the full switch. SPARC. A blind review. The
paper's author has not been asked; points 1 to 3 are this lane's reading of its equations 16 to 21, 66 to 70 and 77 to 85.

## Checks

`nwt24.py` exit 0, 16 checks. `nwt24_MUTATE.out` exit 1: with a baryon charge given by hand and the Bianchi step skipped, the word becomes SURVIVES to step 4. `NWT24.lean` exit 0, 7 theorems, standard axioms; `NWT24_TWIN.lean` exit 1, 7 of 7
fail. `compile.sh` repeats both. DEPARTURES D1: my frozen expectation for the paper's light was wrong and is corrected.
