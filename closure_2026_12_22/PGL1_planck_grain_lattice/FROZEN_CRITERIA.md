# PGL1: is a0 the pull of one grain of space on the next? Frozen criteria

Written and committed alone, before any script or Lean file of this lane. Fourth kappa swing after NXI1, HBI1 and HCM1, on Carl's request (2026-12-22).
Information only; adopts nothing; no gate word moves; **kappa = 1/2 stays FITTED whatever comes out**. a0 = kappa c sqrt(G rho). Footings are never pooled.

## 1. The idea

| | premise | status |
|---|---|---|
| P1 | Empty space is a lattice of grains, n per volume, step d = n^(-1/3). Each grain pulls like a Planck mass: G M^2 = hbar c | **postulate** |
| P2 | Dark energy is the zero-point energy of the lattice's sound: three branches at the speed of light, cut off at the Debye sphere | **postulate** |
| P3 | a0 is the pull of one grain on the next, G M/d^2 | **postulate** |

What follows: the zero-point energy is u = C hbar c/d^4 with C = 3 (6 pi^2)^(4/3)/(16 pi^2) = 4.385, so kappa^2 = 1/C = 8/(9 (6 pi^2)^(1/3)) and **kappa = 0.4775**, the same on both footings.
More generally, for grains of any mass M and energy E per cell: **kappa^2 = (G M^2/d)/E, the energy of one pair over the energy of one cell.** Exactly 1/2 needs a cell worth four pairs.

Why it was worth a look: a pull between two grains carries G alone, so it gives a physical reason for the missing 8 pi (premise A), and hbar cancels.

**Declarations.** Inputs: G, c, hbar, rho. Not used: any measured a0 or kappa, H0, any fitted constant. hbar enters through P1 and P2 and cancels. Parity of pi: kappa^2 goes as pi^(-2/3), from counting modes in a sphere, so the lane is outside the two parity classes on record. No knob is scanned.

## 2. This is not blind

- 0.4775 was known by hand before this file, and so were the weak points in section 3. I expect the word BREAKS.
- Measured values known beforehand: five-set mean 0.456 +- 0.053 canonical, 0.377 +- 0.044 alt; SHO15 0.533 +- 0.087 and 0.441 +- 0.072.
- Nearest entries on record: K735 (lattice of touching horizons, exactly 1/2 for a simple cubic lattice, 0.439 and 0.420 for the denser ones), K744 to K746 (such lattices have no pressure, so they are not dark energy), K843 and K854 (no reason for premise A).
- Other values tried by hand in the same two sittings, none taken further, are listed in section 7.

## 3. Rows and lines

| row | question | line |
|---|---|---|
| T1 number | kappa from P1 to P3, by the closed form and by a direct sum over modes | the two agree within 1 per cent; EXACT only if within 0.001 of 1/2 |
| T2 choice | the same for 1, 2 and 3 branches; simple, body-centred and face-centred cubic; Debye sphere or real springs; step taken as n^(-1/3) or as the nearest distance; with and without the pair energy, both signs | CHOICE if largest over smallest is above 1.5 |
| T3 weight | mass of the grains per volume over the dark energy's | BREAKS if above 1 |
| T4 pressure | pressure over energy density of the zero-point energy when the grains are carried along by expansion | BREAKS if above -0.9; the way out (grains made as fast as space grows) is a further postulate and is printed as such |
| T5 stability | growth time of the longest waves of the grain lattice under its own pull, sound at the speed of light included | BREAKS if shorter than the age of the universe |
| T6 law | does the picture give the law's shape p = g a0/(g + a0)? | NOT DERIVED unless shown; random grains are worked as a side row |
| T7 table-top | the step d against the shortest distance at which the inverse-square law has been checked | printed; a clash counts only if the sound is taken to carry gravity itself |

**The whole class.** For grains of any mass at nearest distance r, volume per grain q r^3, mass share W = (mass of the grains)/(dark energy):
kappa^2 = q W G M/(r c^2). Two consequences are to be certified in Lean:
1. if the grains weigh no more than dark energy (W <= 1) and q <= 1, then kappa >= 0.354 needs G M/(r c^2) >= 1/8, that is, grains within a factor of two of touching black holes; and with horizons that do not overlap kappa is at most 1/2;
2. if the grains are conserved while space expands, a0 grows as (1 + z)^2. This is compared with the slope on record (A0ZB3, -0.24, 95 per cent range -0.66 to +0.21 dex per unit z).

**Words.** DERIVED: T1 EXACT, T3, T4 and T5 pass, T2 is not CHOICE, T6 is shown. CANDIDATE: T3, T4 and T5 pass. **BREAKS**: any of T3, T4, T5 fails.
CLASS CLOSED UNLESS (with the needed further postulates spelled out) if both consequences are certified and the comparison in 2 excludes (1 + z)^2.

## 4. Second prediction

With a0 taken as measured, each grain would weigh kappa/0.4775 Planck masses, and space would have a step of about 0.13 mm (canonical) or 0.12 mm (alt). That can be tested on a table top.

## 5. Form B in its natural unit (information, to be certified)

Form B, g^2 = b (g + a0), can be written b = sqrt((g + p)^2 + A^2) - A with p = g - b and A = 2 a0. So kappa = 1/2 is the statement A = c sqrt(G rho) with coefficient **one**. K067 has the same picture for the older law. It also reads b = average of (g - s) over the pulls s below g, with thresholds s spread as 2 a0^2/(a0 + s)^3 and mean a0. Neither is a derivation.

## 6. Controls

The altered run counts modes in two dimensions instead of three (Debye exponent changed) and must fail T1. In Lean every main theorem gets an altered copy that must fail.

## 7. Hand trials of the same two sittings (kappa), none taken further

Same picture: one branch 0.827, two 0.585, with the lattice's own pull energy 0.414 (three branches) and 0.479 (two), pull energy alone 0.832, halves of these with HCM1's "half the weakest holding pull" 0.414, 0.292, 0.239; one pair energy per cell 1/2 with the pull taken at half strength, three pairs 0.289; random grains 6.49.
Horizon pulls: cH/2 pi 0.461 and 0.921, cH/6 0.482, 3cH/16 0.543 (other readings 0.724, 1.447, 2.17), (ln 2/4) cH 0.502.
Pure numbers: 1/sqrt(pi) 0.564, 1/sqrt 3 0.577, sqrt(4 pi)/6 0.591, 1/sqrt(3 pi) 0.326, 0.651, sqrt(8 pi/N) for counts of particle kinds 0.443 to 0.504, sqrt(8 pi/137) 0.428, 2 ln(M_P/M_DE) 0.421, one loop 0.328, conformal scalar noise 0.133, slope of an exponential potential 0.244.
Matter and halos: half of Omega_m c H0 0.551 and 0.456; the constant pull of a cold halo's heart 0.296, 0.458, 0.713 for 1e11, 1e12, 1e13 solar masses (it climbs with mass, so it is no constant; compare K135).
Dark energy that moves: kappa^2 = 1 + w (0.5 at w = -0.75; K602 has it as the kinetic portal), 4 pi (1 + w), (4 pi/9)(1 + w).
Strength of materials: yield of real solids 0.2 to 1.1, universal binding curve in tension 1.304, foams 0.3 to 0.9, brane tension 1.023.
Compactness: a ball of light at the edge of collapse 1.016, its half 0.508 (0.713 with redshift); 1/4 0.512, 1/3 0.591, 1/6 0.418.
Zero energy where gravity is Newton's, for other laws: 3.54, 0.984, 0.42.
About half of these land between 0.40 and 0.60. **So landing near 1/2 is no evidence for any of them, this lane's included.**
