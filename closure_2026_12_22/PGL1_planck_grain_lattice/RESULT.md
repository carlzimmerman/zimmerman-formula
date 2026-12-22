# PGL1: is a0 the pull of one grain of space on the next? BREAKS. kappa stays FITTED

Criteria `FROZEN_CRITERIA.md` (7a7aa841e3, committed alone before any script). Not blind: the number and the weak points were known by hand before.
Information only; adopts nothing; no gate word moves. Footings are never pooled. Independent check: `audit/AUDIT.md`, CONFIRMED WITH CORRECTIONS, taken over below.

## Verdict

**This does not derive kappa.** Take empty space as a lattice of grains that each pull like a Planck mass, let the lattice's zero-point sound be dark energy, and let a0 be the pull of one grain on the next.
Then **kappa = 0.4775 on both footings, with no number put in**. The usual 8 pi is missing because a pull between two grains carries G alone; that is what the third postulate says, not something it explains.
The picture fails all three rows that had to hold, its number depends on choices, and it does not give the law.

| row | result | word |
|---|---|---|
| T1 number | 0.4775, by closed form and by direct sums over modes; 0.0225 away from 1/2 | NOT EXACT |
| T2 choices | 102 combinations of lattice, springs, branches, distance and pair energy give 0.33 to 7.6. With three branches and no pair energy 0.38 to 0.56, a factor 1.47, just under the 1.5 line | CHOICE |
| T3 weight | the grains weigh 1.8e30 (canonical) and 1.6e30 (alt) times dark energy | **BREAKS** |
| T4 pressure | zero-point sound pushes: pressure is +1/3 of its energy density, dark energy needs -1 | **BREAKS** |
| T5 stability | the lattice falls together. Waves longer than 4.2 / 3.7 times the Earth-Sun distance grow, the longest in 5.6 / 4.9 minutes | **BREAKS** |
| T6 law | in a perfect lattice the neighbours' pulls cancel; random grains give kappa 6.5 and another shape | NOT DERIVED |
| T7 table-top | step 0.128 mm (canonical), 0.116 mm (alt). If the same sound carried gravity, short-range tests would see it: the audit finds the torsion-balance runs worse by 101 / 87 in chi^2 (simplified statistic) | clash only in that reading |

T7: J. G. Lee and others 2020, https://arxiv.org/abs/2002.11761, foils down to 52 micrometres apart; torque runs from the record's lane CUT2.

## The whole class

For grains of any mass M at nearest distance r, volume per grain q r^3, weighing W times as much as dark energy, exactly

kappa^2 = q W G M/(r c^2), which is also the energy of one pair over the energy of one cell.

1. **Weight.** In a lattice at least as dense as the simple cubic one (q <= 1), grains no heavier than dark energy (W <= 1) reach kappa >= 0.354 only if G M/(r c^2) >= 1/8, that is, close to touching black holes. If horizons do not overlap, kappa is at most 1/2.
   Touching black holes are K735's exact 1/2. K744 showed that such lattices have no pressure, so they are not dark energy, and with W <= 1 the holes would sit gigaparsecs apart.
2. **Growth.** If the grains are only carried apart as space expands, a0 grows as (1 + z)^2: 1.56 times by z 0.25, 4 times by z 1.
   A0ZB3's slope, -0.24 (95 per cent range -0.66 to +0.21) dex per unit z, excludes the needed +0.47. That is 3.2 of its errors, 2.1 once A0ZB5's systematic error is added. A0ZB3 itself grades its data NON-DIAGNOSTIC, so this half is weak.

**Word by the frozen rule: CLASS CLOSED UNLESS. It holds for conserved grains in lattices with q <= 1 only.** The way out named in the criteria (weight that does not count, plus new grains made as fast as space grows) is not enough either: the grains would still fall together, so their pull would also have to end within about 0.6 Earth-Sun distances.
**Not closed:** open lattices (diamond, q 1.54), random grains, and grains bound in pairs. Example, canonical: Planck grains that weigh as much as dark energy in total, bound in pairs 0.125 mm apart, give kappa 1/2 without a weight problem and without growth. They have no pressure, and nothing explains the distance, so that is no derivation.

## Tried after the criteria: the idea that gives the law and a number together (no frozen word)

`pgl1_after.py`. A massive body's own field falls off as exp(-m c z/hbar), its quantum tail. In a pull g, being raised by z costs m g z, and at heat T that has the weight exp(-m g z/(k T)).
Averaged over the tail, the weight is **exactly 1/(1 + g/a0) with a0 = c k T/hbar**, for every mass. Read as the share of inertia that is missing, this is form B's law. With the heat of dark energy's horizon, a0 = c H/(2 pi): **kappa = sqrt(2/(3 pi)) = 0.4607**, inside the measured range, no number put in.

It fails on time. The energy at stake is hbar g/c, and telling it apart takes at least c/(2 g): 55 Gyr (canonical) or 46 Gyr (alt) at g = a0. The conjectured speed limit for how fast heat can scramble any system, hbar/(2 pi k T), is 1/H = 17.5 or 14.5 Gyr here (Maldacena, Shenker and Stanford 2016, https://arxiv.org/abs/1503.01409). The universe is 13.8 Gyr old.
That is the wall HBI1 met, and it stands before every idea that uses the horizon's heat. Also by hand: the reading as missing inertia, and the tail rather than its square (0.921). The law's shape also leaves a pull a0 near the planets, which form B cuts by a separate rule.

## What remains

- In form B's own terms, b = sqrt((g + p)^2 + A^2) - A with p = g - b and A = 2 a0, kappa = 1/2 reads A = c sqrt(G rho). That is a relabelling: other ways to write the same law carry 1/2 or 1/4 (K067). It explains nothing.
- **What is missing, in one sentence:** a local reason, quick enough for a galaxy, why empty space should have a pull of its own of about c sqrt(G rho). Everything tied to the horizon is too slow; a pull between grains is either too heavy or has an unexplained distance. HCM1 ended at the same place from another side.
- Measured kappa would weigh the grains: 0.95 +- 0.11 Planck masses (five data sets) and 1.12 +- 0.18 (SHO15) on canonical, 0.79 +- 0.09 and 0.92 +- 0.15 on alt. That agreement is worth little: half of all choices in T2 land between 0.40 and 0.60.

## Checks

- `pgl1.py` exits 0; its altered copy (modes counted in a plane) fails T1 and exits 1, as wanted. `pgl1_after.py` exits 0.
- Lean: 18 theorems (the last three were added after the audit), no unproved step, standard axioms only. Each of 18 altered copies fails to compile and is proved false. `bash compile.sh; python3 check_lean.py`.
  Lean certifies that the conclusions follow from the premises, not the premises. The step from zero-point sound to 4.385 and the wave law behind T5 are not in Lean.
- `DEPARTURES.md` lists what differs from the criteria.

## Count of tries

Hand trials of the two sittings before: section 7 of the criteria. After it: the quantum tail (0.461, 0.921); Frenkel's textbook strength of a crystal with stiffness set equal to dark energy's density by hand (0.564, 0.399, 0.691 for three lattices); Lindemann's melting rule in the same way (0.35 to 0.90).
Register rows K865 to K868. No row derives kappa.
