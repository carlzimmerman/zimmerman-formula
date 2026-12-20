# DIP1 result: dipole radiation and the strong equivalence principle in the CONE1 khronon window

**Word: DIP1-PULSARS-PASS** (D0a, D0b(i), D0b(ii), D2, D3, D4 all pass; premise P-K holds as read; both candidates,
both footings).

Criteria: `FROZEN_CRITERIA.md` (7a2ecce01b) and `CHARTER_ADDENDUM_A1.md` (d9e39c8526), each committed alone before
any script or number. Script `dip1_dipole.py` (38f8e50fc2, committed before its first run in the repository). Graded
output `dip1_dipole.out`, `dip1_results.json` (exit 0, one run, no repair). Frozen v3s κ = 1/2 FITTED. The law, a0 and
κ are untouched; no gate word moves; canonical and alt footings are computed separately and never pooled.

## What was asked

PFT1 passed the preferred frame of the khronon + P realisation against the Solar System, BBN, the gravitational-wave
speed and weak-field pulsar radiation, and left dipole radiation NOT EVALUABLE because it needs the sensitivities of
compact bodies. DIP1 computes those sensitivities at leading order, the dipole radiation they source, and the
strong-equivalence violation, for CONE1's subluminal candidate (η = 1.25 γ_L) and SPC1's superluminal causal one
(η = 0.99 γ_L); β = 1e-3, γ_F = γ_L, μ_K = 0, L★ = 24 pc in both.

## Result in one paragraph

A neutron star's sensitivity from the P sector is at most 1.6e-18 (canonical) and 2.4e-18 (alt); a white dwarf's is
about 500 times smaller. The khronon sector adds nothing (premise P-K). The dipole radiation these source is 8.6e-33 to
2.3e-32 of the GR orbital decay in PSR J1738+0333 (bound 0.198) and 5.3e-34 to 1.4e-33 in the double pulsar (bound
8.9e-5). The strong-equivalence violation is at most 2.4e-18 (triple-system bound 1.3e-6). All of this still passes
with every sensitivity multiplied by 1e6.

## Checks

| Check | Result | Number | Threshold |
|---|---|---|---|
| D0a kernel calibration (P-free khronometric, three (α, λ') pairs) | PASS | κ = −(α1 − ⅔ α2)/2 for all three; worst relative error 1.4e-5 | 10 max(α, λ'), one sign for all pairs |
| D0b(i) quadrupole path | PASS | tensor power/ω⁵ = 0.5 at ω L★ = 1e5, 1e6, 1e7; relative error 5e-151 | GR quadrupole formula to 1e-6 |
| D0b(ii) dipole path | PASS | P_dip/Ω = (3/2)𝒞 with relative error 1.0e-6, 1.0e-5, 1.0e-4 (it equals α in each pair) | published khronometric formula, 10 max(α, λ') |
| D2 dipole radiation | PASS | see the table below | PSR J1738+0333 ≤ 0.198; double pulsar ≤ 8.9e-5 |
| D3 strong equivalence | PASS | abs(Δ) ≤ 1.61e-18, 1.59e-18 (canonical); 2.36e-18, 2.33e-18 (alt) | < 1.3e-6 |
| D4 margin (every s_max × 1e6) | PASS | D2 at most 2.3e-20; D3 at most 2.4e-12 | the same bounds |

D1 and D2 by candidate and footing (dipole power as a fraction of the GR quadrupole power):

| Footing | Candidate | s_max neutron star | s_max white dwarf | PSR J1738+0333 | Double pulsar |
|---|---|---|---|---|---|
| canonical | subluminal | 1.611e-18 | 3.234e-21 | 8.594e-33 | 5.415e-34 |
| canonical | superluminal causal | 1.590e-18 | 3.181e-21 | 8.240e-33 | 5.273e-34 |
| alt | subluminal | 2.353e-18 | 4.718e-21 | 2.300e-32 | 1.397e-33 |
| alt | superluminal causal | 2.323e-18 | 4.645e-21 | 2.185e-32 | 1.360e-33 |

D5 (information): at η/γ_L = 0.9, 0.5, 0.25, 0.1 the neutron-star s_max is 1.6e-18 to 1.9e-18 (canonical) and 2.4e-18
to 2.8e-18 (alt); the dipole fractions stay between 5.5e-34 and 3.0e-32. Every root solve succeeded.

## How the numbers arise (information, not graded)

- **The kernel does not grow with the body.** The largest κ on the grid is about 2.7 (a0 L★/c²)², and it is the same
  for a neutron star and for a white dwarf to 0.4 %, although the two differ by a factor of 1000 in size. Their s_max
  differ only through the caps on binding energy. Between footings it scales as a0²: the alt/canonical ratio is
  1.4606 against (a0_alt/a0_can)² = 1.4605. CHER1's emission strength has the same form, (8/3)(a0 L★/c²)². Only the
  largest κ is stored, so its variation across the grid is not reported.
- **How far each test is from biting.** Per unit Δσ² the dipole fraction is 3.2e3 to 4.1e3 for PSR J1738+0333 and
  52 to 63 for the double pulsar. Those two tests would need abs(Δσ) above about 7e-3 and 1.2e-3. The triple system
  needs a sensitivity above 1.3e-6, so it is the binding test, and the leading-order value sits 12 orders below it.
- **A ceiling from energy.** All the energy stored in the P polarisation around a 1.4 M_sun body, out to its MOND
  radius, is √(G M a0)/c² ≈ 1.5e-12 of its rest energy. A sensitivity of that size would still be 6 orders below
  the triple-system bound. This is an estimate added after the run; by coincidence the registered 1e6 margin reaches
  the same size.
- **Which mode radiates.** Only one mode takes the dipole, with k/ω between 2e-6 and 6e-5 on the worst background, so
  its phase speed at orbital frequencies is far above c. The tensor modes and the two-fold P modes at the front speed take none (below 1e-600). DIP1
  does not grade that speed. It comes from the stiffness the binary's own field induces on the saturated background;
  front speeds on such backgrounds are SPC1's S2 question.

## Mutations (each writes `_MUTATE_` outputs, exit 1)

| Mutation | Registered bite | Outcome |
|---|---|---|
| M1 add α a_i a^i, α = 1e-2 (P kept) | D2 fraction for PSR J1738+0333 above 1 | BITES: 2.9e5 (double pulsar 3.8e5); s_max 0.035, so D3 fails too; word DIP1-CANDIDATE-EXCLUDED |
| M2 drop the reference subtraction in κ | D0a relative error above 1 | BITES: 3.6e5; word NOT EVALUABLE |
| M3 evaluate the dipole at 2Ω | D0b(ii) relative error above 0.1 | BITES: 1.0; word capped at DIP1-PASS-LEADING-ORDER |

The mutation runs skip D5, as the script says.

## Lean

`DipoleBound.lean` has 12 theorems: the bound on a sensitivity difference; the dipole fraction vanishes at equal
sensitivities, is monotone, and scales as the square of a common factor; the pass inequality and what the margin buys;
the GR quadrupole formula and the dipole-to-quadrupole ratio in the action's normalisation; the match to the published
coefficient; the two conditional statements with P-K and the leading-order transfer as explicit premises; and three
instances with the run's numbers rounded up and the 1e6 margin applied. Build exit 0, standard axioms only
(`DipoleBound_axioms.out`). The false twin `DipoleBound_MUTATE.lean` fails on exactly its three false claims (four
error lines, because the first claim fails on both sides of its interval), exit 1.

## What this does and does not say

- The one preferred-frame test PFT1 could not evaluate is now evaluated at leading order, and it passes for both
  candidates on both footings, with at least 12 orders of room in the binding test.
- Part K is a literature premise with the sources' own conditions: leading post-Newtonian order, first order in
  velocity, asymptotically flat, matter coupled to the metric only. The 1PN quantity σ′ is not computed anywhere.
- Part P is a weak-field transfer on homogeneous backgrounds, linear in GM and to order v², as PFT1. No neutron star
  was solved in the full nonlinear theory. The 1e6 margin and the energy ceiling are the allowance for that.
- The sensitivities found are consistent with PFT1 having transferred the strong-field α̂1, α̂2 bounds at zero
  sensitivity.
- Gravitational Cherenkov radiation (CHER1, CUT1, SPC1), graviton decay on the superluminal branch (GDK1), the UV
  scale and SPC1's S2 reading are not addressed.
- Nothing here is for or against string theory.

## Disclosures

1. One pre-commit smoke test, from a scratch runner that executes the script only up to its D1 banner (the P-free
   system): D0a, D0b(i) and D0b(ii) passed. No candidate number was computed before the script commit.
2. The graded run was the first and only run (805 s); the mutation runs took about 310 s each.
3. The three numerical instances in the Lean file were added after the run, since they use its numbers. The other nine
   theorems and the false twin were written while the run was in progress, before any D1–D3 number was read into them.
4. The charter left the sign in D0a open and A1 fixed the rule (one sign for all pairs). The sign found is minus.
5. A1 chose the stricter side of each measured interval. The other Yagi et al. systems (PSR J1141−6545,
   PSR J0348+0432) are not used, because their measured numbers were not read at source.
6. The double pulsar's eccentricity (0.088) is ignored, as A1 says.

## References (read in full text)

Barausse, arXiv:1907.05958 (PRD 100, 084053); Ramos & Barausse, arXiv:1811.07786 (PRD 99, 024034); Franchini,
Herrero-Valea & Barausse, arXiv:2103.00929 (PRD 103, 084012); Yagi, Blas, Barausse & Yunes, arXiv:1311.7144
(PRD 89, 084067), Eqs. 48–49, 118, 124, 184, 192–193; Freire et al., arXiv:1205.1450; Kramer et al.,
arXiv:2112.06795; Archibald et al., arXiv:1807.02059; Voisin et al., arXiv:2005.01388; Blas, Pujolàs & Sibiryakov,
arXiv:1007.3503.
