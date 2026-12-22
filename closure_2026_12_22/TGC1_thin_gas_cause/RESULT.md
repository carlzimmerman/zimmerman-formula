# TGC1 result: can "thin gas does not feed the law" have a cause?

2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Criteria committed alone as 9bf43d1721; what changed afterwards is in `DEPARTURES.md` (D1 to D6).

**Short answer.** None of the three causes tried gives the rule cleanly. A key on make-up fails outright. A key on density makes gas unstable, and the gap it leaves nearly collides with gas that is measured. A key on the depth of the extra potential did better than expected under the frozen test; a test added afterwards says it lights gas round galaxies that the isolated lenses do not allow. The rule stays a rule by hand for now.
The sentence fixed beforehand for "all three fail" may not be used: C did not fail its frozen test.

## Words

| cause | canonical | alt | status |
|---|---|---|---|
| A, density key | UNSTABLE | UNSTABLE | frozen |
| A, the gap | nearly shut, NOT DECIDED | nearly shut, NOT DECIDED | the frozen sentence would give FAILS AT the gap; withdrawn as too strong (D4) |
| B, make-up or ionisation key | FAILS | FAILS | frozen |
| C, depth key | UNDECIDED (runs away at e 0.008, holds at 0.016) | HOLDS (only just at e 0.008) | frozen; the split is D5 |
| C, lit halo gas on isolated lenses | SPOILS THE LENSES | SPOILS THE LENSES | post hoc (D6), rule written before its numbers |

e is the web's pull on a galaxy, in units of a0.

## A. Density key

- The web can be kept off: the law may act on all gas until z 5 and growth still meets both lines, so gas thinner than n1 = 5.4e-5 per cm^3 need not count.
- The price: on the way from thin to settled, gas stays put only if the depth is below c^2 ln(n2 / n1) (Lean `depth_bound`, for every key and every path). That is (29 km/s)^2, or (50 km/s)^2 with every choice kind.
- The smallest depth in galaxies of 1e10 Msun or more is (73 to 103 km/s)^2 / (79 to 126 km/s)^2. Smooth gas clumps on the way, at every size.
- Two phases remain possible. Settled gas must then be at least depth / c^2 times denser than the thickest thin gas (Lean `dense_floor`), a factor of 20 to 500. For a galaxy like the Milky Way at 1e4 K no placing of the key leaves both the cool gas round such galaxies thin and the outer HI disc settled; at 2e4 K and e 0.016 a sliver is left (4e-4 to 6.6e-4 / 5.2e-4 per cm^3).
- Measured gas used: cool gas round galaxies like ours, 10^-4.2 (R / R_vir)^-0.8 per cm^3 ([Werk et al. 2014](https://arxiv.org/abs/1403.0947), abstract; model-dependent, and carried in to 0.1 R_vir by its own formula); warm clouds of the Milky Way, 0.34 per cm^3 at mid-plane ([Gaensler et al. 2008](https://arxiv.org/abs/0808.2550), abstract). The papers were not read in full. Turbulence and magnetic support are left out; both would widen the sliver.

## B. Make-up key

The energy of a nucleon at the Sun would shift by 135 / 201 eV, ten times what holds hydrogen together. The line was 1e-6 eV.

## C. Depth key

- Wrong expectation: RUNS AWAY had 0.8. In three of four cells the lit region stops, at 452 kpc (canonical, 0.016), 916 and 407 kpc (alt, 0.008 and 0.016). The one that runs away misses stopping by 3.6 km/s in 77.
- All matter falls alike with this key and the web stays off by itself. That is the good part.
- But a key on depth cannot tell a star from gas at the same place. Gas inside the lit region feeds the law. With a tenth of the cosmic gas share lit out to 450 kpc, 2 / 0 of the six lens set-ups pass; with a quarter none does; with none all six do. HGR1 finds hot gas of about one star mass inside 250 kpc at log star mass 11.1, by my estimate about a fifth of the share.
- Not tested: a deeper switch, which has a second resting place at 20 to 30 kpc. It would leave galaxies below 1e10 Msun, and everything beyond that radius, without the law. Also not tested: redshifts above 0, where the mean gas is denser and the case harder.

## For OVL1

As written there, the extra potential does not vanish in the even universe (D1). At range 1000 a thin and a settled atom at the same place then differ by 83 keV per nucleon today, a line shift of 27 km/s, and 80 km/s at z 2.5. At range 30000 it is 0.9 and 2.7 km/s. Centring the potential, as done here for all words, removes it.

## Checks

- K1 and K2 pass. **K3 fails as worded** (D3): the gas line it named hardly moves; the test bites on total matter instead (8.4 / 11.2 per cent against 2), close to OVL1's own 8.0 / 10.3. MUTATE exits 1.
- A second program, written blind by another agent, agrees within 0.7 km/s in all 108 depths and within 4 kpc in the stopping radii (`blind_repeat/`). It found the gap in the criteria behind D5. It did not repeat the growth, gap or lens tests.
- `tgc1_lit.py` with no halo gas returns OVL1's printed lens numbers exactly.
- Lean: six theorems on the standard axioms; a wrong twin of each fails (`check_lean.out`). They certify that the conclusions follow, not the premises.

**Credit.** SOC1 (state, not charge, and an action gives back what it takes), NWT9 (unequal fall), OVL1 (equations, solver, halos, lens set-ups), HGR1 (hot gas). Shear and Planck are OVL1's to grade.

Termination line: TGC1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
