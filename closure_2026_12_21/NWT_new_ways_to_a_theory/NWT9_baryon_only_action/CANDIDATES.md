# NWT9 CANDIDATES (committed alone, before any script or number of this lane)

Spec: `../FROZEN_CRITERIA_NWT8_17.md` (row NWT9, sections 2 and 3), `../AMENDMENT_NWT8_17_A1.md`. Information only; adopts nothing; moves no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. No network.

## 0. Record check: is there already an action behind the baryon-only reading?

**No written action found.** Nearest:

| lane | what it has | why it is not this |
|---|---|---|
| DCS1 (2026-12-10) | the baryon-only reading graded on galaxies | profiles only, no action |
| FMC1 to FMC6 | a law-clock beside a separate cold field, with a keep-out coupling | one metric, so the law's field sees total mass |
| SHO30 (2026-12-21) | healthy linear theory of SHO25's model A with a separate cold field S1 | law reads baryons + cold. Its row M1 only notes that "law on baryons only" leaves 3.2 / 3.5 times extra pull in the web |
| R541A, SOC1 | clock coupled to rho_b f(Q); boost sourced by stars, not gas | first keeps the law on total mass; second is a grading rule without an action |
| ARA3 family F | two-field split (AeST / TeVeS limit) | matter is one species |
| DEC1 | light on a second light cone | 3.5e7 s behind gravitational waves: closes one of the forms below |

SHO30's M1 number was read before writing this file, so the growth outcome below is expected, not blind.

## 1. Statement to prove first (any action)

**P0, reciprocity.** Let W[rho_b, rho_c] be the static interaction energy left after every field is eliminated. The potentials felt are
U_b = dW/drho_b and U_c = dW/drho_c, so dU_b/drho_c is the transpose of dU_c/drho_b. If the law reads baryons only,
U_b = N(rho_b + rho_c) + P(rho_b), then U_c = N rho_b + h(rho_c). **The cold component cannot feel the law's pull.** If instead cold and
baryons fall alike (U_c = U_b), then P' = 0: no law. So one metric for everything, with a law that reads baryons only, has no action. The
cold component must sit on another metric. To check in finite dimensions (Lean) and on the equations of each candidate.

## 2. Candidates

Notation: g is the metric of baryons and light; T the clock, n its unit normal, N its lapse, A = D ln N, K its trace of extrinsic
curvature; eta the law's extra potential; phi an auxiliary; W_Q the function of SHO25's model A; F its filter.

- **C1, baryon current.** S = S_EH[g] + S_law[eta] + S_m[g] - Int m_N |J_b| eta. The law's field talks to baryon number. Everything on g.
- **C2, cancelled source (main candidate).**
  S = (1/16 pi G) Int sqrt(-g) { R - 2 Lambda - lambda K^2 + 4 A.D eta - 2|D eta|^2 - 4 D eta.D phi + 2 W_Q(|D F phi|) } + S[baryons, light,
  neutrinos; g] + S_cold[g_c], with g_c = g + (1 - exp(-2 eta)) n n, that is, lapse N exp(-eta) and the same space.
  Claim to check: with no cold component, eliminating eta gives SHO30's action exactly.
- **C3, two metrics, gravity's own term on the cold side.** S_EH[g_c] + law terms + cold[g_c] + baryons and light on g(g_c, eta, n).
- **C4, BIMOND type.** Two Einstein terms and a function of the difference of the two potentials, cold on the second metric.
- **C2x, one rescue** of C2 if it fails at one gate, within the class, at most three variants, each reported.

## 3. Gates

| gate | asks | line |
|---|---|---|
| S | static: cold drops out of the law's source, still pulls baryons, itself and light | exact |
| H1 | no ghost at linear order (uniform external field, baryons + cold, every k above the Jeans scale of the clock) | kinetic form positive |
| H2 | no growth faster than clumping with G(1 + W) | exact or numerical scan |
| H3 | light and matter on one metric, lensing mass = dynamical mass | Psi = Phi |
| H4 | planets | SHO25's stored rows if C2's no-cold limit equals SHO30's action exactly; else computed |
| H5 | gravitational-wave speed equal to light's | 1.7 s for GW170817 |
| H6 | preferred frame | alpha1 1e-4, alpha2 4e-7 (as SHO30) |
| H7 | the expanding universe solves the equations with cold present | exact |
| H8 | unequal fall: laboratory (MICROSCOPE 7.0e-15), streams (extra pull of stars over cold above 0.1 of gravity is flagged, PROVISIONAL line), growth of structure (2 per cent at z = 2 and today, k = 0.05 and 0.2 per Mpc, G14's line), and the size of the law's pull at the CMB | as listed |

H1 to H6 are the frozen list. H7 and H8 are added here because the brief asks for unequal fall and an action without a universe is not
healthy. **Word:** ACTION FOUND needs S and H1 to H8 on that footing. Otherwise FAILS AT the first gate failed by the candidate that gets
furthest, and the result says separately how it stands on the frozen six. Galaxies, lensing stacks and clusters are not graded (NWT7).

Growth recipe: two fluids after recombination, baryons starting unclumped; the law's response at a typical web field from SHO30's own recipe,
times the baryon share; clock at rest (needed for the law on moving galaxies). Control: law off gives the standard growth.

## 4. What ends each one, guessed by hand

- C1: light carries no baryon number, so the law's pull bends no light: FAILS H3.
- C3: gravitational waves and light on different cones: FAILS H5 (DEC1).
- C4: the law reads the difference of the two contents, not baryons: FAILS S.
- C2: H3 and H5 by construction; H7 in doubt, since a uniform eta multiplies the cold density and nothing else; H8 expected to fail in the web.

Controls: (a) cold put back on g must bring back the total-mass source; (b) W = 0 must give plain gravity. MUTATE: cold put back on g; the
S check must fail, the word must change, exit 1. Lean: P0, the cancelled source, C2's reduction to model A, the health inequality, the H7
obstruction; a twin whose altered statements fail.

Expected: FAILS AT H8 0.65, FAILS AT an earlier gate 0.2, ACTION FOUND 0.15.
Termination line: NWT9; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
