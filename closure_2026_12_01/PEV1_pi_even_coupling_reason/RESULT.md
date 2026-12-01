# PEV1 RESULT: is there a non-geometric reason the a0 sector's coupling is pi-even?

**Q2 word: NO PI-EVEN REASON.** Pi-even mass measures exist, and three of them give exactly kappa = 1/2: the sc lattice
under surface gravity, the cube of side l (premise A itself), and the hemisphere of a closed 3-sphere under rate / 2 pi.
None passes the admissibility tests frozen before the run. Lattices are dust (K744), the closed 3-sphere needs
|Omega_k| = 0.082 (measured 0.0007 +- 0.0019), the Euclidean 4-measures need a posited time length, and the cube has no
principle behind it beyond premise A.
**Q1 word: ISOTROPY FORCES PI-ODD.** Every rotation-invariant measure about a point in flat space gives an odd pi-degree.
A pi-even coupling therefore needs broken isotropy, spatial curvature, or a posit.
**Q0: CONVENTION.** Relabelling G -> 4 pi G or 8 pi G shifts every row's pi-degree by exactly -1. Pi-parity of one value
depends on the unit for G; the relative parity of two values does not. So a unit convention cannot be the reason, and
ELM1's binary premise is convention-invariant: 1/2 is in the force-law class, and every isotropic or field-equation
construction is in the other.

Criteria: CRITERIA.md, frozen and committed alone (ce81166451) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script pev1.py; output pev1.out / .json, exit 0. MUTATE run pev1_MUTATE.out / .json exits 1 as required.
Lean PEV1.lean compiles (compile.txt, exit 0); PEV1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## The rows

Setup: s^2 = mu G rho, where mu rho l^3 is the mass the sector assigns to a region of size l; kappa = f sqrt(mu), with
reading f in {1 (rate), 1/2 (surface gravity), 2 pi, 1/(2 pi)}. 11 measures x 4 readings = 44 rows (pev1.out).

The pi-even rows (families B-E) that fall in the canonical 2 sigma window [0.227, 0.607]:

| kappa | measure, reading | j | test failed |
|---|---|---|---|
| 0.3536 = 1/(2 sqrt2) | Euclidean 4-ball per l/c, rate / 2 pi | 0 | T3: 4-volume needs a posited time length |
| 0.4204 = 2^(3/4)/4 | fcc / hcp lattice, surface gravity | 0 | T1: static lattice is dust (K744) |
| 0.4387 = 3^(1/4)/3 | bcc lattice, surface gravity | 0 | T1 |
| 0.4502 = sqrt2/pi | cube of side 2l, rate / 2 pi | -2 | T4: no principle |
| **0.5000** | sc lattice, surface gravity | 0 | T1 |
| **0.5000** | cube of side l, surface gravity (premise A) | 0 | T4 |
| **0.5000** | hemisphere of closed 3-sphere, radius l, rate / 2 pi | 0 | T2: |Omega_k| = 0.0818, about 43 sigma from Planck + BAO |

All of these are in the alt window too. The isotropic rows (family A) inside the window are 0.326 (ball radius l, rate /
2 pi, the c3.V5 value) and 0.362 (ball diameter l, surface gravity); both are pi-odd.

## What this means

- **The pi-even branch is not one value, it is a menu.** Before the admissibility tests, the window holds five pi-even
  values: 0.354, 0.420, 0.439, 0.450 and 1/2. ELM1's "premise A leaves 1/2 alone" holds only because premise A fixes
  the measure to the cube of side l. Once the measure is allowed to vary among pi-even shapes, 1/2 has neighbours
  within 0.15.
- **Isotropy is the obstacle, not general relativity.** A homogeneous, isotropic rho around any point assigns mass
  (4 pi / 3) rho l^3, and that carries pi into kappa^2 to an odd power under every reading. The only ways to avoid it
  are a preferred lattice (excluded: dust), a closed universe at the premise length (excluded: curvature), a 4D measure
  (a posit), or a bare cube (premise A, no principle).
- **One near-miss worth naming.** If space were closed with curvature radius c / sqrt(G rho_DE), the hemisphere row
  would make 1/2 the only passing value in the window (TW2). The data rule that out by a wide margin: it would need
  Omega_k = 0.082.
- **So premise A stays a bare premise.** Neither a unit convention, nor a lattice, nor closed or Euclidean geometry
  supplies it. The path to 1/2 is still the one ELM1 named: a measurement of a0 to about 2.8 %.

## Checks

- Known answers KA1-KA5 pass:
  - ball mu = 4 pi / 3, j = 1;
  - lattices reproduce K735 (sc 1/2, bcc 0.4387, fcc 0.4204);
  - cube under surface gravity = ELM1's c7.V2 = 1/2;
  - T2's |Omega_k| = (3 / 8 pi) x 0.685 = 0.0818;
  - Q0 on one pair: ball V1 goes from j = 1 to 0 and cube V2 from 0 to -1 under G -> 4 pi G.
- Twins bite:
  - TW1 (drop T1): the lattices pass and the word becomes PI-EVEN REASON, MENU.
  - TW2 (|Omega_k| <= 1): the closed rows pass and the word becomes PI-EVEN REASON FOUND (hemisphere 1/2 alone in the
    window).
  - TW3 (planted principled cube, surface gravity only): PI-EVEN REASON FOUND.
- Lean: the hemisphere identity sqrt(pi^2)/(2 pi) = 1/2, the ball rows never equal 1/4 for a rational multiple
  (irrational_pi), the two Q0 relabellings, and the T2 inequality. One tactic fix (`try ring` after field_simp closed the
  goal) before the final compile.

## Limits

- The measures are a list, not a theorem over all measures. The isotropy statement is general for flat space (the ball
  is the only rotation-invariant region about a point); the pi-even catalogue is not.
- T4 is a judgement: "no principle" means none in the record (section 0 of CRITERIA) and none proposed here. A future
  principle that selects the cube of side l would turn premise A into a derivation and should be tested as its own lane.
- The readings are KPE1's four coupling-independent conversions; the Gauss-ball and escape conversions are not used.

## Register

Row K854 (family PS, class menu with the five pi-even window values, half 0) is appended to
kappa_attempts_register.csv in a separate commit.
