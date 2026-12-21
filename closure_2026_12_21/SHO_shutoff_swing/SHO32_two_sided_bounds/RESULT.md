**NO BAND from true requirements: 0 < kappa < infinity on both footings. With observations that use no rotation curve: 0 < kappa < 1.4 to 2.1 (canonical), 0 < kappa < 1.2 to 1.7 (alt). No lower bound on either.**

Information only; adopts nothing, moves no gate word. kappa = 1/2 stays FITTED. Footings never pooled. Not blind: SHO15's ranges and the register were known.

## 1. The answer

| set of requirements | canonical | alt | width |
|---|---|---|---|
| the adopted action breaks otherwise | 0 to infinity | 0 to infinity | no band |
| plus a quantum premise that is not in the action (B11, B12) | 3e-61 to 3e61 | 2e-61 to 2e61 | 122 powers of ten |
| plus observations without rotation curves (cluster ceiling B18) | 0 to 1.4-2.1 | 0 to 1.2-1.7 | one-sided |
| measured (SHO15, 95 %) | 0.386 to 0.735 | 0.320 to 0.608 | factor 1.9 |

The cluster ceiling is the only useful bound: the law acting on a cluster's baryons may not pull harder than the cluster is seen to pull. It lies about a factor 2
above the measured range. It is not independent of the law: it is a one-sided reading of a0 in a cluster, with the law's shape assumed.

**Why there is no band** (Lean). The slow, weak-field part of the action, vacuum push included, has a scaling: lengths, velocities, a0 and L* by s, masses by s^3, times
and densities fixed. Changing kappa at fixed dark energy is the same as changing the masses at fixed kappa. A requirement that respects the scaling and is asked of every solution is therefore met
at every kappa or at none. K515 found the scaling for the cold component's equations; new here is that the push H^2 r shares it, and the all-or-none statement.

## 2. The requirements

B1, B2, B15 and B19 rest partly on earlier lanes, as named. The rest is computed in `sho32.py`.

| id | requirement | kind | outcome |
|---|---|---|---|
| B1 | no ghost or gradient instability on de Sitter | true | a0 first enters at third order (KAV1): kappa-blind |
| B2 | short waves on a static field | true | 0 < A < 2 at every field (SHO18): kappa-blind |
| B3 | slow clock mode where the push matters, beta + lambda = 0 | true | see below: kappa-blind |
| B4 | a balance radius for every mass | true | always one: kappa-blind |
| B5 | energy density with the vacuum | true | field part >= 0 at every field: kappa-blind |
| B6, B7, B8, B16 | halo inside the horizon; field energy below the dark energy; infall below c; energy-area limit | estimate, **mass** | one condition, G M a0 < c^4. Heaviest hole de Sitter allows: 15.0 / 12.4. All matter in the horizon today: 12.6 / 10.4 (also **epoch**). Heaviest clusters: about 1e8 |
| B9 | drift of the cold component below c | added law, **epoch** | proportional to 1/alpha and to the root of the local density: no bound |
| B10 | CONE1's subluminal window | true if those terms are added; needs L*, beta | kappa < 2e7 to 2e8 for beta 1e-3 to 0.1 at the smallest allowed L* |
| B11 | the law is a classical field somewhere inside the horizon | hbar premise | > 2.8e-61 / 2.3e-61 |
| B12 | c^2/a0 longer than the cut-off length | hbar premise | < 3.0e61 / 2.5e61 (Planck); < 3.0e31 / 2.5e31 (16 micrometres, CUT2) |
| B13 | mean field energy against the expansion | observation, **epoch**, static law on the web | < 121 to 805 / 100 to 666 |
| B14 | bodies form before the vacuum takes over | observation, **mass, epoch**, baryons only | > 8e-6 to 0.49 / 7e-6 to 0.40, depending on mass, redshift and which rate is used. Void with a cold component, which the theory has |
| B15 | growth and lensing of the microwave background | observation, **epoch** | static law on the web (floors from SV5): kappa < 0.0016 / 0.0013, far below the measured value. Action's own linear theory (GRW1): no bound |
| B17 | Solar System | observation | screened, L* follows a0: no bound |
| B18 | cluster ceiling at R500, 12 clusters (LCR1) | observation, **mass** | central values 1.20 to 2.45 / 0.99 to 2.02. Lowest 2-sigma ceiling 1.41 / 1.17; with masses 20 % higher 2.09 / 1.73 |
| B19 | homogeneous expansion, element formation | observation | a0 absent |
| B20 | K007's own a0-horizon, kappa >= 1.447 | extra premise, partly withdrawn on record | not a requirement; it would exclude the measured value |

**B15 is a conflict, not a tight band.** If the static law acted on the large-scale web, no kappa in the measured range could stand. That is the known failure of SV5. The action's own linear theory does not
do this; it falls short of growth for other reasons (GRW1), and a different kappa does not repair it.

**B3 in detail: does the push enter the clock's modes?** Yes, at the balance radius, at the Hubble rate, and without kappa.
- Clock at rest in the expanding frame: omega^2 > 0 inside the balance radius for all masses tried (18 powers of ten).
- Clock at rest with the body, so that mu acts on pull minus push: the density that sources the extra pull turns negative from 0.74 to 0.99 of (GM/H^2)^(1/3), depending on mass. The mode grows there,
  with omega^2 down to -3 H^2, at every mass and every kappa. The growth time is about 0.6/H, so it is slow, and this is not the adopted clock frame.

## 3. Does anything saturate? No.

| round | premise changed | id | kappa canonical | alt | outcome |
|---|---|---|---|---|---|
| 1 | bound read as equality, heaviest hole | S1 | 15.04 | 12.44 | MISS |
| 1 | same, matter in the horizon today | S1b | 12.57 | 10.40 | MISS, epoch |
| 2 | full law for the deep form | S2a | 12.15 | 10.05 | MISS |
| 2 | mean field energy equals the dark energy (600, 300 km/s flows) | S2b | 4025, 8048 | 3330, 6659 | MISS, epoch |
| 2 | marginal stability, A = 0 or 2 | S2c | none | none | only at zero or infinite field |
| 2 | marginal drift | S2d | not rerun | not rerun | K596: 2.894 to 10.948, all miss |
| 3 | halo counted in the horizon condition; largest mass or depth as an extremum | S3a, S3b | none | none | both run steadily with kappa, no extremum (estimate) |
| 3 | middle of the quantum band | S3c | 2.894 | 2.395 | MISS, repeat of a0 = c H |
| 4 | does evolution move towards equality? | S4a, S4b | - | - | it moves away |

Round 4: G M a0/c^4 is 5e-9 / 6e-9 for the heaviest clusters, and linear growth still to come is a factor 1.4. The web's pull falls at all times (to 0.0035 of today's at a = 20), so its field
energy only falls against the dark energy. I found no process that drives any of these bounds to equality.

**Trials: 6 fixed values, one of them a repeat (S3c).** None lies in the measured range on either footing.

## 4. Lean

`SHO32.lean`, exit 0, axioms propext, Classical.choice, Quot.sound only. Any finite-dimensional space, time dependence included, any law function w and stiffness function F.

| theorem | statement |
|---|---|
| `solves_scale`, `scaling_iff` | fields solve the equations at (a0, L) exactly when the scaled fields solve them at (s a0, s L), with the push 3H^2 unchanged |
| `no_bound` | a requirement that respects the scaling, met at one (kappa, L), is met at every kappa' > 0 with L moved along |
| `allowed_all_or_none` | without screening the allowed set of kappa is empty or all of (0, infinity) |
| `phantom_respects`, `solution_exists` | the class contains B3's condition; the equations have a solution |
| `every_mass_fails` | G M a0 < c^4 asked for every mass fails at every kappa |
| `mass_sets_bound`, `heaviest_hole` | asked up to a mass M0 it is exactly kappa < c^4/(G M0 U); for the heaviest hole sqrt27 sqrt(8 pi/3) |

**Premises, all visible:** the four equations in `Solves` (Poisson with the push, the law with stiffness, mass conservation, Euler without pressure); a0 = kappa U; the requirement respects the scaling and is asked of every
solution; for part 2, v^4 = G M a0 and v < c. The equations hold in the sense of Lean's derivative, which is zero where a field has none. Lean certifies that conclusions follow from premises, not the premises.

`SHO32_MUTATE.lean`, exit 1: nine altered copies, each with an error of its own; the originals in the same file compile.

## 5. Limits

- The no-bound theorem covers slow, weak fields. For fields with potentials near c^2 there is no such proof; there I only have that no requirement tried gives a bound without a mass, L* or hbar.
- L* must move with a0 in `no_bound`. It is free in the action. If something fixed L*, bounds on a0/(H^2 L*) could exist.
- The clock's own dust term (mu_K) is not in the certified equations; mu_K would scale as 1/s.
- The list is not a proof that no other requirement exists.
- B6 to B8 and round 3 use weak-field formulas where fields are strong. Order-one factors: B7 1; B8 about 0.005 for infall to 1/1000 of the balance radius, which turns 15 into 0.08. That shows how little an estimate of
  this kind can say, and why it is not combined into the band.
- B18 uses X-COP masses from gas in balance; five of twelve have imputed stars (LCR1).

## 6. Files

`CANDIDATES.md`, `CANDIDATES_R2.md`, `sho32.py`, `sho32.out` (20 of 20, exit 0), `sho32_MUTATE.out` (a0 scaled by s^2: 2 checks fail, exit 1), `SHO32.lean`, `SHO32_MUTATE.lean`, `compile.txt`,
`compile_MUTATE.txt`, `DEPARTURES.md`. The script reads `../../LCR1_looks_like_a_cluster/lcr1.json`.
