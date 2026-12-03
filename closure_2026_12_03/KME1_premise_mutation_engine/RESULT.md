# KME1 RESULT: a mutation engine on premise A

## Words, as frozen

- Engine: **ONLY RESTATEMENTS.** Every consistent mutant that gives exactly kappa = 1/2 is premise A relabelled, and
  none has surplus.
- Lean: **INDEPENDENCE CERTIFIED.** A library of standard physical relations holds for every kappa > 0, with the same
  value of every library quantity. No relation in it, alone or combined with the others, fixes kappa.

kappa = 1/2 stays FITTED. Nothing is adopted. Nothing here is derived. "Closure" here means only the two certified
statements above.

Criteria: `FROZEN_CRITERIA.md`, committed alone before any script (3a9276f18d). Engine, outputs and Lean: ee43d80708.
The run used `kme1.py` and produced `kme1.out`, `kme1.json` and `kme1_mutants.csv` (the 538 consistent mutants plus
every 1/2 landing; the script regenerates the full 151,200-row table); it took 27 s and exited 0. The twin run
`kme1.py --mutate` exits 1, as required. Lean: `KME1.lean` compiles (exit 0) and `KME1_MUTATE.lean` fails (exit 1),
as required (`lean_run.txt`). No data, no network.

## In plain words

The owner asked whether a mutation engine on premise A could close the kappa question. Premise A says the vacuum's
pull, counted over one steradian, equals c^2 / L at some length L, and that a0 is the acceleration that takes a body
from rest to c over that L. The engine changes each part of that sentence in turn: what the vacuum's "mass" is, how
much of the sky is counted, which constant multiplies G, how the length is defined, what shape the region has, how an
acceleration is read off a length, and how many space dimensions there are. It builds every combination (151,200 of
them) and computes each one's kappa exactly. A rule written down in advance removes the combinations that mix
incompatible pictures, such as a sphere's mass counted over a cone's angle. That leaves 538 coherent combinations.

Exactly 5 of the 538 give 1/2. All 5 are premise A itself, said in slightly different words: the same cone and the
same single steradian, read as a field, a potential or an escape speed, or in one or two dimensions instead of three.
Lean proves that each one is logically the same statement as premise A. None of them fixes anything else. It does
not give the cold share 5.41, the caustic index 3, the blend scale, the dark-energy fraction, or any new number that
could be tested. So the engine found no deeper "parent" premise. It found premise A five times.

How often would a grammar like this hit 1/2 by luck? When the engine's numbers are shuffled at random between the
axes, it lands on 1/2 about 5.3 times on average, and here it landed 5 times. So 1/2 is not special in this grammar.
It also ranks only third among simple decoy values; 1 and 2 are hit more often. The second result is a theorem.
Friedmann's equation, Lambda, the de Sitter radius and surface gravity, a uniform ball's field, its Schwarzschild
radius and free-fall time, the acceleration equation, and the Unruh and Gibbons-Hawking temperatures are all
satisfied for every value of kappa. Only premise A, or something equivalent to it, picks out 1/2.

## The engine's numbers

| | count |
|---|---|
| mutants per footing | 151,200 |
| consistent | 538 |
| inconsistent (first failed clause listed in `kme1.out`) | 150,662 |
| exact 1/2, canonical footing, all mutants | 342 |
| exact 1/2, consistent | **5** |
| of which TRIVIAL-A (premise A's equation, X = 1, f = 1/2) | 5 |
| of which TRIVIAL-K (another (X, f) with f^2 X = 1/4) | 0 |
| of which non-trivial | 0 |
| with surplus (kind-matched target reproduced) | 0 |
| exact 1/2 for every Omega_L, alt footing, consistent | 5 (the same five; S1 reads rho_total the same way) |
| inconsistent mutants landing on 1/2 (listed, never graded) | 337 |

The five: S1.C1.O1.H1.L1.F1 at D = 1, 2, 3 (field of a cone per unit count: one direction, one radian, one steradian),
S1.C1.O1.H1.L2b.F1.D3 (apex potential = c^2 / 2) and S1.C1.O1.H1.L3.F1.D3 (escape speed from the apex = c, which is
L2b relabelled, KA6).

The 337 inconsistent 1/2 landings show where 1/2 is easy to reach by mixing pictures. 174 count a closed region's mass
over one steradian (the forbidden mix). 10 pair the one-steradian cone with a Schwarzschild horizon's surface gravity:
this is KVR1's two-statement posit, and the rule excludes it because a cone is not a horizon. 48 use the signed active
mass in a field condition. The rest drop the angular count or use a condition outside its shape or dimension.

## Surplus (FROZEN section 5), for each of the five

| target | value | result |
|---|---|---|
| T1 cold share | 5.41 +- 0.10 | NOT REACHABLE: no axis holds baryons or the cold component |
| T2 caustic index | k = 3 | NOT REACHABLE: no axis counts caustics (D = 3 is a different kind: numerology) |
| T3 blend scale | b / rho_DE = 1 | NOT SURPLUS: rho_DE goes in as the footing; it does not come out |
| T4 Omega_L | 0.6847 +- 0.0073 | the premise gives the same a0 on both footings only at Omega_L = 1 (pure vacuum): MISS by 43 sigma |
| T5 a0(z) | follows sqrt(rho_DE) | the law's own design, no new number |
| T6 Lambda | 32 pi a0^2 / c^4 | identity of kappa = 1/2 (KFP1 E2), never counts |
| T7 second footing | kappa_alt 0.465 +- 0.076 | one premise cannot give 1/2 on both footings for one a0; read on rho_DE it implies kappa_alt = sqrt(Omega_L) / 2 = 0.4137, which is the law, not surplus |

Mechanical numbers of each hit: X = 1, 1/X = 1, f = 1/2 and L H_L / c = sqrt(8 pi / 3) = 2.894. X = 1 lands on the
window "b / rho_DE = 1", but that is NUMEROLOGY: the kinds differ. No kind-matched landing exists.

## Chance

- Shuffle null: 20,000 draws, seed 20261203. Slot values are pooled as their contributions to kappa^2 and permuted
  across the axes, with the consistency structure kept. Exact hits observed: 5; null mean 5.28; P(>= 5) = 0.42.
  Mechanical joint landings (all numerology): observed 5, null mean 4.30, P = 0.34. Kind-matched joint landings: 0.
  The frozen level is P <= 0.0027, so nothing reaches it. 74 % of null draws produce at least one exact 1/2, and the
  largest draw produced 70.
- Decoy ranks among consistent canonical mutants: 1 (15), 2 (10), **1/2 (5)**, and 0 for 1/4, 1/3, 2/3, 3/4 and 3/2.
  1/2 ranks 3rd of 8.
- Away from exact values: 6 of the 52 distinct consistent canonical values lie within 2 sigma of 0.551 +- 0.043
  (0.467, 0.500, 0.527, 0.540, 0.564, 0.586). They are information only. The campaign rules say not to quote 0.551 or
  0.465; they are graded here because the task asks for them, and the CFG493 values (0.417 +- 0.095, 0.345 +- 0.078)
  appear beside them in `kme1.out`.

## Duplicates of the record

- The five exact hits duplicate these register rows by mechanism: K079 (premise A: G, not 8 pi G), K810 (radial
  per-steradian mass gap), K278 (d-dimensional J = G rho r^2 / c^2 = 1, which covers the D = 1, 2 variants), K804
  (|Phi_H| = c^2 / 2 over L = c / sqrt(G rho), which covers the L2b / L3 variants), and K848 (KPE1's minimal premise
  c0.V2, xi = 1). The register's kappa column holds no 0.5 entries, because 1/2 rows carry the flag in `half`.
- Value duplicates among the 52 distinct consistent canonical values: 8 match a register determinate kappa (for
  example sqrt(2 pi / 3) = 1.447: K133, K392, K456, K729; sqrt(8 pi / 3) = 2.894: K023, K146, K184, K327, K455, K666),
  and 5 match KVR1 rules (R01/R17, R02 1/sqrt2, R02 2, R06/R09, R19).
- Relation to KPE1 (K848): KPE1 mutated the coupling and the dimension inside the D-dimensional Einstein equation. KME1
  also mutates the source, the angular count, the length condition, the shape and the acceleration reading, under an
  explicit consistency rule. The conclusion is the same: the only 1/2 is premise A.

## Lean (`KME1.lean`; axioms of every theorem: propext, Classical.choice, Quot.sound; no sorry)

- M1_kappa_of_mutant: any mutant X G rho L^2 = c^2, a0 = f c^2 / L gives kappa = f sqrt X.
- M2_trivialA_iff: the mutant with X = 1, f = 1/2 is equivalent to `VacuumSourcedPerSteradian` (KFP1's definitions are
  restated word for word). M3_trivialK: any f sqrt X = 1/2 mutant implies kappa = 1/2.
- cone_integrand_D (the per-count cone integrand is G rho in every D), H_L1_iff (the D = 1, 2, 3 cone mutants are
  premise A), apex_potential (the integral of G rho r^2 / r over [0, L] is G rho L^2 / 2), H_L2b_iff and H_L3_iff (the
  apex potential and apex escape mutants are equivalent to premise A), H_all_give_half and H_half_gives_premise (each
  gives 1/2, and 1/2 gives each).
- I1_library_any_kappa: for every kappa > 0 and every c, G, rho, hbar, k_B > 0, the whole library holds: Friedmann
  H^2 = 8 pi G rho / 3, Lambda = 8 pi G rho / c^2, de Sitter radius c / H and surface gravity c H, the uniform ball's
  mass and Poisson field at R, its Schwarzschild radius, free fall t^2 = 3 pi / (32 G rho), the w = -1 acceleration
  at R, the Unruh temperature of a0, the Gibbons-Hawking temperature and the light-crossing time.
  I2_same_library_two_kappas: two different kappas give the same value of every library quantity.
  I3_library_fixes_no_kappa: no k0 is forced. I4_library_plus_premiseA: adding premise A forces kappa = 1/2.
- Twin `KME1_MUTATE.lean`: M2 with a count of 4 pi instead of 1, and premise A claimed for every kappa. Both fail (5
  errors, exit 1).

## Limits

- Every word holds only inside this grammar and its frozen consistency rule. A premise built some other way, for
  example a non-geometric principle or a quantity with hbar, is not excluded. The library in (b) is finite. The
  theorem says these relations do not fix kappa. It does not say that no relation could.
- The consistency rule is a judgement fixed in advance. Loosening it admits the 337 mixed-picture landings, and every
  one of them is still a single equation in a0, so it would still be a restatement (M3). The word would not change.
- The Planck values behind T1 and T4 are quoted from memory and are PROVISIONAL. Changing them cannot change a word,
  because no target is reached by a quantity of its kind.
- Clarification D1: the null pools the slot values as their contributions to kappa^2 (f enters squared), so that
  permuted values stay exact pi-rational numbers. This is the "numeric option values" of FROZEN section 6, written in
  the form the engine multiplies.

## Register

`PROPOSED_REGISTER_ROWS.csv` holds two rows in the register's layout: K849 (engine) and K850 (Lean independence).
The register and the campaign files are not edited.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
