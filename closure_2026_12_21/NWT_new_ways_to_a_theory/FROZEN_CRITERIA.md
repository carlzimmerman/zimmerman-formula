# NWT: new ways to a complete theory. Frozen criteria (2026-12-21)

Lanes opened on Carl's request of 2026-12-21. Information only. Adopts nothing, moves no gate word, edits no README or
STANDING. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
Cold dark energy is a gravitating field component. This file is committed alone, before any NWT script, proof or number.

## 1. Why these five

Searched first and NOT repeated, because the record already closed them: heat from baryons (CFG643), a dissipative action
(CFG542, the switch stays an input), generalised QUMOND (KT37), cold mass made from the vacuum (VCC1), the metric-only
nonlocal law (NLW1), stiffness keys (JCL1, WID1), stabilisers of model A (HSX2), 24 routes to kappa (SHO SWING_SUMMARY).
A new disc field equation is being searched in another session and is left alone here.

What the record leaves open, and what no lane has asked:

| lane | folder | question |
|---|---|---|
| NWT1 | `NWT1_response_bound/` | A bound that does not name a theory: how dense, and how fast, must ANY stable medium be to carry the law for a body that moves through it? |
| NWT2 | `NWT2_moving_galaxy/` | Does form B's own law survive for a galaxy that moves through its surroundings? (HSX: "the record has no moving-body solution of form B") |
| NWT3 | `NWT3_instant_field/` | The class NWT1 cannot reach: a law carried by a constraint field with no wave of its own. Does it keep the law in motion, and what does it cost? |
| NWT4 | `NWT4_density_band/` | HSX3's one undecided carrier (C-b2, stiff only in a density band), with the switch paid by a small drop in vacuum energy: finish the rows HSX3 left out |
| NWT5 | `NWT5_what_is_left/` | Encode every recorded no-go with its real scope as a logic problem, and let a solver list which kinds of theory are still allowed |

## 2. Hand estimates made before freezing (lead, unverified; a lane must say if they are wrong)

- **NWT1.** For a stable medium that obeys the equivalence principle, the f-sum rule gives
  nu - 1 <= 4 pi G rho_m / omega_min^2. A body moving at w keeps the static response only if omega_min >> w/r. So
  rho_m >~ (nu - 1) w^2 / (4 pi G r^2): at w = v_flat the medium weighs about as much as the halo it stands in for.
  If right, a medium at rest in the cosmic frame cannot carry the law for moving galaxies, whatever its microphysics.
- **NWT2.** R_A = 2GM/w^2 is 2 to 3 kpc for 1e11 Msun at 600 km/s and tens of kpc at 150 km/s. The answer turns on which
  speed counts: relative to the CMB, or to the gas and cold component around the galaxy at turnaround.
- **NWT4.** Rule 6's edge R_3 grows as v_flat x t, so the density there is about the same for all masses at one epoch,
  near 6e-24 kg/m^3 at log M_b 10.75, z 0.3. The switch then costs about 3e-12 J/m^3, below 1 per cent of the dark-energy
  density. At other epochs the edge density goes as t^-2, a vacuum drop does not.

## 3. Words, fixed now

Each lane ends in exactly one word per footing.

- **NWT1:** BOUND HOLDS (derived from stated premises, checked on at least three known media, and it excludes at least one
  named class for bodies at 100 to 600 km/s) / BOUND EMPTY (true but excludes nothing) / BOUND FAILS (a counterexample
  meets every premise). Premises must be listed one by one, and for each the lane names a theory on record that breaks it.
  Known answers: a cold gas with self-gravity (Jeans), an electron plasma (static screening), an ideal gas at rest.
- **NWT2:** LAW KEPT (at 10, 30 and 100 kpc the boost is at least 90 per cent of the static one for at least 84 per cent of
  field galaxies' speeds) / LAW LOST (under 50 per cent of the static boost at 30 kpc for the median speed) / PARTLY
  (between) / NOT EVALUABLE (name the missing step). The speed distribution is taken from a named source or derived from
  linear theory BEFORE any boost is computed, in a file committed alone. The cosmic-frame and local-frame readings are both
  printed; the lane derives which one the action selects and does not choose the kinder one. Known answers: the static
  hedgehog at w = 0; KFR1's linear flow at r >> R_A.
- **NWT3:** SURVIVES (keeps the law for a body at 600 km/s, no extra propagating mode on an inhomogeneous background,
  passes G1, G3, G4, G5, G8, G9, and does not lose G14) / FAILS AT (gate) / NOT EVALUABLE. At least three constructions,
  one of them the infinite-lambda (uniform expansion) limit of the clock. Control: finite lambda must return SHO30's loss
  of G14.
- **NWT4:** CARRIER FOUND (passes own transfer >= 0.95 of dust at k = 10 per Mpc and z = 3, G10a, G11a not worse than form
  B, G13a, G14, and bubbles of the stiff phase do not spread) / FAILS AT (row) / NOT EVALUABLE. At most two fitted numbers;
  each is counted. Control: plain dust must return HSX3's S1 numbers. The vacuum reading is graded at z = 0, 1 and 2.
- **NWT5:** the output is a list. A cell counts as EXCLUDED only when a cited result covers it in the scope that result
  states; "member sense" results exclude members, not classes, and are encoded separately. Every premise carries file and
  line. Two solver runs: theorems only, then theorems plus member-sense results. Control: form B itself must come out as
  allowed-with-its-four-fails, and LCDM as allowed-with-its-own. A blind second reader rechecks 20 premises at random.

## 4. Rules for every lane

- Candidates and any extra choice go in `CANDIDATES.md`, committed alone before the lane's first number. Everything tried is
  counted. Changes after a number go in `DEPARTURES.md` with the reason.
- A MUTATE run must exit 1 and change the word. Lean for the logical core only: exit 0, no sorry, standard axioms, a twin
  whose altered statements fail. Lean certifies that conclusions follow from premises, not the premises.
- A pass is not a result until a reviewer who has not read the lane's code has derived it independently.
- Literature numbers read through a tool are PROVISIONAL.
- If a lane finds a theory on record in trouble (form B included), it says so in its first line.
- The lead reruns every script and recompiles every Lean file before the synthesis.
- Expected outcome, written down now: no complete theory. NWT1 BOUND HOLDS 0.6, NWT2 LAW KEPT 0.35 / PARTLY 0.3, NWT3 FAILS
  0.85, NWT4 FAILS 0.75.

Termination line: NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
