# TGC1 frozen criteria: can "thin gas does not feed the law" have a cause?

2026-12-22. Committed alone, before any script or number of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a field component, never a particle.

## 1. Question

OVL1's fourth version (`../OVL1_count_once/FROZEN_CRITERIA_LIGHT.md` section 11) lets the law and a full cold halo share a galaxy if stars and cold gas feed the law and the thin gas between galaxies does not. That rule is put in by hand. Here: is there any cause for it inside an action?

**Credit.** SOC1 (`closure_2026_12_09/SOC1_stars_only_coupling/RESULT.md` section 4): no microscopic charge separates a hydrogen atom in a star from one in a cloud, so such a coupling depends on state, and in an action what feeds a field also feels it.
NWT9: unequal fall is the price of a law that reads ordinary matter alone. OVL1: the equations, solver, halos and lines used here. This lane writes nothing in OVL1's folder and grades neither shear nor any row.

## 2. Setting, by hand

eta (below zero near galaxies, zero far away because of the range term) is the extra potential that settled matter and light have beyond the cold part; its pull is u. Matter whose energy per unit volume is C(rho) eta feeds the law with C and feels it with

    force per unit mass = - C'(rho) grad eta - eta C''(rho) grad rho.

Thin gas: C' = 0. Settled: C' = 1. The second term exists for every key that depends on state. It is a pressure (rho C' - C) eta, and it is below zero. So the depth |eta|, not only the pull, is felt.

**Claim K (to be proved in Lean, with twins that must fail).** Gas with squared thermal speed at most c^2 along its path from density n1 (C' = 0) to n2 (C' = 1) is stable against clumping everywhere on the way only if |eta| <= c^2 ln(n2 / n1). This holds whatever the shape of C.

## 3. Three causes

**A. A state key** (density as its representative; temperature alone cannot do it, since forest gas and warm HI are both near 1e4 K).
- A1, the web: gas denser than n_t feeds the law, so all gas does before the redshift z_t at which the mean gas density was n_t. Growth with OVL1's solver, the law on for gas before z_t and off after it, gas lagging after recombination; z_t = 5, 7, 10, 15, 20, 30. Lines T4: total matter 2 per cent (k 0.05, 0.2 per Mpc; z 2 and today), gas 5 per cent (k 3, z 3). The smallest z_t that meets both gives n1.
  Clumps are left out, which is kind to the key.
- A2, the discs: gas in the outer HI disc must count. n2 = 0.02 per cm^3 (1 Msun/pc^2 of HI in a layer about 1 kpc thick, by hand); kind value 0.3 (only the inner half of the HI counts).
- A3, the depth: |eta| at 5 and 20 kpc of galaxies with 1e9, 3e9, 1e10, 3e10, 6e10, 1e11 Msun of stars and cold gas, counted halos, z 0, range term n 2, xi 1000, OVL1's class `Round`. Because the web pulls too, also with the law ending where law(b) = e, e = 0.008 and 0.016 a0. The smallest of these depths is used, which is kind.
- Limit: c^2 ln(n2 / n1), with c^2 = kT / (0.6 m_p). Main: T = 1e4 K, n2 = 0.02, n1 from A1. Kind: T = 2e4 K, n2 = 0.3, n1 = the mean gas density at z 4.2 (where OVL1's own growth tables begin).
- **Word:** STABLE if the depth is below the main limit at every mass; UNSTABLE if it is above the kind limit at 1e10 Msun or more (any of the masses, all three depths); else NARROW.
- UNSTABLE does not end the idea by itself, because a substance may split into two phases. It means that no gas near 1e4 K can sit between n1 and n2 in such a galaxy. If warm gas is measured there (Milky Way's ionised layer; cool gas round galaxies like it; sources to be named, read before use), the word becomes **FAILS AT the gap**. If none is: GAP, NOT TESTED.

**B. A key on what the matter is made of or whether it is ionised.** The energy per nucleon changes by m_p |eta|. Laboratory hydrogen is ionised at 13.598 eV as computed from first principles. Line: a change above 1e-6 eV at the Sun FAILS. The Sun's depth is A3's for 6e10 Msun at 8 kpc, smallest of the three.

**C. A key on the depth itself:** matter's potential is G(eta), flat near zero and of slope 1 beyond a depth D. All matter then falls alike. The web stays off by itself, galaxies switch on. Test: a galaxy with its counted halo, the halo's share of gas (cosmic share, following the cold part) and the mean gas outside; gas inside the edge R of the lit region counts, nothing outside; edge depth E(R) = Int_R u dr
with the law ending where law(b) = e (e = 0.008, 0.016). The edge moves out while E(R) > D.
- D must be below the depth of the smallest galaxy that needs the law; taken as 1e9 Msun at 5 kpc (kind: 1e10).
- **Word:** RUNS AWAY if for that D the edge of a 1e10 Msun galaxy reaches the radius from which it never stops; HOLDS if it stops inside 1 Mpc; else UNDECIDED.

On record and not repeated: a key on the expansion of the gas (CFG944: ghost, no cure), a charge left behind by settling (MBF: lost in free fall), a key on the local pulls (OVL1's fork).

## 4. Checks

- K1: A3's code returns OVL1's printed end radii of the law (484 and 1531 kpc on canonical at e = 0.008 for 1e10 and 1e11 Msun) within 2 per cent. K2: the depth of a bare point mass in the deep law, between two radii, is sqrt(G M a0) ln(r2 / r1) within 5 per cent. K3: with the law off everywhere growth is standard within 1e-3; with z_t = 0 the gas of k 3, z 3 grows much too fast.
- MUTATE: a0 x 1e-4; the depths must fall below the main limit at every mass, exit 1.
- A second program, written by an agent who sees this file and OVL1's criteria but none of this lane's code or numbers, repeats A3 and C. Words are given after comparison.

## 5. What may be said

- All three fail: "the thin-gas rule has no cause among a state key, a make-up key and a depth key; it stays a rule by hand." Not: "there is no cause".
- A STABLE: "a density key can carry the rule", and the key's numbers are named. It would still be chosen by hand.

**Expected, written now:** A UNSTABLE 0.6, NARROW 0.3, STABLE 0.1 (by hand about (50 km/s)^2 at 1e10 Msun against (20 to 45 km/s)^2). FAILS AT the gap 0.5. B FAILS 0.97. C RUNS AWAY 0.8.

Termination line: TGC1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
