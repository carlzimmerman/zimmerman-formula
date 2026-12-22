# NWT7 CANDIDATES (committed alone, before any number of this lane)

Spec: `../FROZEN_CRITERIA_NWT7.md` (e872a47e92). Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings canonical / alt never pooled.

## 0. Record check: was the exact combination already computed?

**No.** Searched the tracked lanes for a cap / wall / core on the cold component together with a law that reads baryons only, and read:

| lane | law reads | cold component | rows run | same? |
|---|---|---|---|---|
| DCS1 "L-bar", DB (2026-12-10) | baryons | uncapped NFW; also spread evenly to turnaround ("U", G10a and KiDS only) | G10a, G11a, G13a | no cap. U is a near neighbour of `ball` at a very low wall |
| NWT4 (d4e7ce1db7) | baryons + cold | core / ball at the same seven walls | G10a, G11a, G13a | cap, but read twice |
| WM1 (2026-11-09) | baryons | 189 eV relic, share cut by halo mass, no wall density | KiDS, SPARC, groups, X-COP, forest, Bullet | nearest cousin: a "baryons only" law with galaxies emptied. No G11a, no G13a |
| HC1 rule BAR (2026-11-06) | baryons (reported only) | 11 eV fermion under a phase-space cap | SPARC, X-COP, groups, KiDS split | a cap that goes as sigma^3. No G11a, no G13a, no scan |
| HY1, CK1, PJ1, CE2, FMC6 | mixed | captured point mass, kicked, Jeans-smoothed, heated, cold outside R_3 | other rows | no fixed wall |

So step 1 is new; parts of step 2 are not, and stored results are reused there.

## 1. Step 1 arms (as frozen)

M_dyn(r) = M_law(M_b; r) + M_cold(r), M_law = M_b/2 + sqrt(M_b^2/4 + M_b a0 r^2/G), nothing of the cold part inside the root.
S(r) = (4 pi/3) rho_w r^3, rho_crit0 at h 0.674 (NWT4's units).

- `core<rho_w>`: M_cold = min(M_dust(r), S(r)), M_dust = the uncapped profile of DB in each harness.
- `ball<rho_w>`: M_cold = min(total share, S(r)).
- Controls: DB (rho_w infinite), LAW (cold x 0).
- As in NWT4, G13a's uncapped profile is LFX1's halo (its mass comes from the gas through a fitted scaling, not from 5.41 M_b), run
  out to 2 R200. This is kept for the word. The 5.41 M_b version is run beside as information.
- `core` as written does not conserve the share: mass above the wall is dropped, not moved outward. `ball` conserves it. Both are graded,
  as frozen; a pass by `core` alone will say so.

Grid 3, 10, 30, 100, 300, 665, 2000 rho_crit0: 14 arms x 2 footings x 3 rows. Finer scan afterwards between two neighbours, FITTED, not
in the word.

Reported beside: raw D7 for every arm; the other G13a keys; f* 0.0615; X-COP, groups and the Bullet through the exact ceiling
M_cold(<r) <= S(r), against stored law-alone readings.

**Attempts to break a pass (chosen now):** (i) halo concentration x 0.67 and x 1.5 in `core`, (ii) f* 0.0615, (iii) raw D7, (iv) width of the
window in rho_w on a finer grid, (v) the 5.41 M_b amount in G13a, (vi) `ball` against `core`.

## 2. Step 2 causes (at most three; only if step 1 is SPEC FOUND or PARTLY)

- **C1, a fixed-density liquid.** The wall is a constant of nature. Own transfer, G14, spreading reused from NWT4 (they do not depend on what
  the law reads). Forest: own transfer at k 10 at z 2.2 to 3, and the redshift at which the cosmic mean crosses the wall.
- **C2, a phase-space limit** (degeneracy or Tremaine-Gunn). rho_w = Q (2 pi)^(3/2) sigma^3 with one constant Q for all systems;
  sigma^2 = V^2/2, V the system's own circular speed at R200 of its share. Q is fitted. Tested on G10a, G11a and G13a at once with the
  system-dependent wall, then the matching particle-free number (a mass-equivalent, for HC1 and WM1's stored transfer) is read.
- **C3, a late kick.** (a) A kick of the smooth component leaves the same kind of Q (C2's profile rows apply) but may come after the forest:
  the speed today is s0 = sigma (rho_mean0/rho_w)^(1/3), checked against own transfer, G14 and the forest for any kick redshift.
  (b) A kick inside halos: CK1, CK2, CK4's stored results.

Word of step 2 as frozen. A cause fails at the first row it cannot meet at the wall step 1 needs.

## 3. Step 3

Statement only: form C at coupling zero (FMC1, DCS1) and R541A, with costs; NWT1's bound.

## 4. Expected

As in the frozen criteria (PARTLY 0.6). Added guess for C2: fails, because sigma^3 makes the cluster wall some hundred times the galaxy wall.
Termination line: NWT7; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
