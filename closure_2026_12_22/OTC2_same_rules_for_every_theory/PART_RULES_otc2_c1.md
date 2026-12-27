# OTC2 part C1: rules added before any program was run

2026-12-22. Committed alone. The lane's `FROZEN_CRITERIA.md` (78616e2900), section 3, fixes the question, the lines H1 to H3 and the words. This page adds only what it leaves open.
Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No a0 enters standard cosmology, so its word is the same on both footings; it is printed for each and never pooled.

## 1. How this gate was applied to our own theories (quoted, and applied here unchanged)

- **Text.** `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md:59-61`. H1: "PASSES iff no kinetic term has the wrong sign", on flat and on expanding space. H2: "elliptic / has positive gradient energy", there and on the static background. H3: causality.
- **Zero gradient energy.** `closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md:35-36`: form B on flat space has "zero gradient energy, not positive", and the word reads the text as "never negative". Same here, and printed.
- **Growth by gravity.** Carl's decision of 2026-12-04 (G8 package, D2, line 41): "Not graded in G8: H2's wording as frozen covers gradient instabilities." What separates the two is `REVIEW.md:79-80`: "the growth rate is at most sqrt(K rho_max), independent of wavenumber".
- **Causality.** Same decision, D1, lines 37-38: form B is graded by one global time; the light cone reads FAILS for it and is printed beside. `STANDING.md:192-194`: that rule dates from 26 September 2026. Standard cosmology is graded here by the stricter line of the frozen page, the light cone. Both lines are printed.
- **Counts already done** (`closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md:13,16`): general relativity alone 2 modes, omega^2 = k^2; with the lapse a function of time only 3 modes, the third with omega = 0. That third case is general relativity with cold matter in the matter's own time.
- **TTG1's lines** (`closure_2026_12_22/TTG1_three_theory_gates/FROZEN_CRITERIA.md:37-42`): count, kinetic terms, one answer on the expanding universe, static second variation, growth, wells, lapse. The ones that have a meaning here are run too.

## 2. The sign of a kinetic term (H1)

- The lapse and the shift are solved for first. In the raw action of general relativity the volume of space carries the wrong sign. It is no wave: the program must show that the constraints remove it.
- What is left is read in the two shear amplitudes of the metric and in the displacement of each kind of matter, the variable in which the energy of motion is half the density times the speed squared. Positive means the sign of ordinary matter's energy of motion.
- MET if the matrix in front of the squared speeds is positive, by formula and at every point scanned.
- With a velocity potential in place of the displacement, motion and pull change places in the formulas. The second route uses it, so there the energy of the flow is read, with the density contrast as its partner. If the two routes give different signs the word is NOT EVALUATED.

## 3. A gradient fault against ordinary growth (H2)

- Gradient fault: the squared growth rate rises without limit as waves get shorter. FAILS.
- Ordinary growth: the rate stays below the square root of (4 pi G x density + the tide of the lump) at every wavelength. Not graded, printed.
- Zero gradient energy: met, printed as zero.

## 4. "Round a static lump", for matter that falls

The lump is a ball of ordinary matter at rest with a weak field. Cold matter near it cannot stand still: it falls, turns and crosses itself. So it is taken as any number of streams through one place, each with its own density and its own speed below that of light. Two parts, both must be met:
- **Short waves, full relativity.** The signs of the highest derivatives depend on the fields at one point only. In the clock and rods of the observer at rest there, space is flat and the streams pass through. What is dropped is smaller by 1/(k L), L the size over which the lump changes, and by 4 pi G rho/(k c)^2; the program shows that the dropped part shrinks with the wavelength.
- **All waves, Newton's order.** The second variation of the streams' action in the lump's pull, for any shape, with the bound of section 3.

## 5. Characteristics (H3)

The highest-order part of the full equations, ten metric parts and the matter together, in harmonic gauge. MET if every factor is the light cone or the flow lines of a stream slower than light. Potentials look instantaneous in other gauges, so one more check: the curvature made by any moving source must have no instantaneous part. The one-global-time line is printed too.

## 6. Two routes

1. Lagrangian. Cold matter as elements of fixed rest mass with a displacement (action: minus rest mass times own time); it can also turn. Slices of flat space.
2. Hamiltonian. Cold matter as a velocity potential with a constraint, S = -(1/2) Int sqrt(-g) rho (g^{mn} d_m f d_n f + 1), the kind of field TTG1's cold part is. Slices at rest in the matter.

Radiation is added as a perfect fluid with squared sound speed 1/3. The routes agree if the count, the signs and the equation of the density contrast are the same, the last with difference exactly zero.
Flat space with matter in it is not a solution. "Flat" means: empty flat space exactly, and a patch much smaller than the horizon with matter in it.

## 7. Known answers, twins, numbers

- Must come back first: two tensor waves with speed exactly 1 and positive energy; the growth equation d'' + 2 H d' = 4 pi G rho d, residual exactly zero, and its known integral to 1e-6. Also: Friedmann's equations from the first-order part, and four gauge directions that cost nothing.
- Twins, each must end with exit code 1: (1) negative dust density; (2) the wrong sign of the Einstein term; (3) cold matter with a squared sound speed of -1e-6, for H2; (4) a stream at 1.2 times the speed of light, for H3.
- If a known answer is missing or a twin gets through, the word is NOT EVALUATED.
- Numbers of the record (`closure_2026_12_21/SYN_joins_and_outside_equations/SYN11A_join/syn11a_linear.py:16`): matter 0.315, h 0.674, radiation 9.1e-5. Scan as in TTG1: z 0 to 1100, k from 1e-3 of the horizon scale to 1/kAU.

## 8. Not blind, and what I expect

While reading I worked out by hand that the dust wave on expanding space reduces to a perfect square with a positive factor. No program was run. Expected: PASS 0.97, H1 and H3 met, H2 met with zero.
Readings that would turn the word, printed whatever comes out: zero counted as a miss, and growth by gravity counted as a fault. Both would hit every theory with cold matter, form B and TTG1 included.

Termination line: OTC2 part C1 rules; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
