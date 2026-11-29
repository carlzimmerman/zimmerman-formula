# SKA1 RESULT: no local held-energy term passes all gates (2026-11-22)

Scratch lane, untracked (commit freeze); nothing committed or pushed. Criteria sha256
03a7b2624edcad34b8b513d2625530dfaa6329eef649b4e4c5cc707ed5ef2ec1 (frozen 2026-11-23T01:29:10Z UTC). One amendment (A1, before
the search: G3 positive semidefinite, because the adopted action itself has a flat dust direction). Units a0 = 1, so the
word is the same on both footings. Cold dark energy is a gravitating field component, never a particle.

## Word: NO TERM PASSES (Stage A). Stage B not reached.

| root | candidates | G4 | G2 | G3 health | G1 law on baryons | G1 and G3 | all |
|---|---|---|---|---|---|---|---|
| R0 = w(s_h) (adopted) + corrections | 49,969 | 49,969 | 37,687 | 437 | 16 | **0** | **0** |
| R1 = w(s_h+s_d) - w(s_d) + corrections | 49,969 | 49,969 | 37,687 | 30 | 313 | **0** | **0** |

- The adopted action: health met (flat), law on baryons FAILS by 0.355 dex once dust sits inside the galaxy (the SKE1 wall).
- R1: law on baryons EXACT (max 4.7e-6 dex), health FAILS (min eigenvalue -1.26). Best G1-passers keep eigenvalues <= -1.04;
  best G3-passers miss the law by >= 0.343 dex. The two sets never meet.

## Why (ska1_derive.out, sympy)

1. R1 gives the law on the baryons alone exactly, for any amount of dust (residual 0).
2. Uniqueness: with no baryon dependence, G4 + G2 + the exact law force e = R1.
3. Its Hessian: det = -1/((1-s_d)^2 (1-s_h-s_d)^2) < 0 everywhere; along a relative held/dust displacement at fixed total
   the stiffness is -1/(1-s_d)^2 (gravity, which sees only the total, does not resist it): a segregation instability.
4. Edge lemma (any smooth local e(s_h, s_d, y)): "dust free where nothing is held" (G2) makes e_dd = 0 at the held edge,
   so det = -e_hd^2 there. The law on baryons needs the held push to feel the dust (e_hd != 0). So law + cold dust +
   health cannot all hold for any local energy in these variables; the search confirms it on 99,938 terms.

## What this means

The missing piece cannot be a local energy term in the enclosed fields. A term that passes all gates must break one
assumption of this class, each with a price:
- non-local or gradient terms (the held response sees dust over a region, not at a point);
- velocity dependence (in-transit dust moves at ~v_c, held charge is at rest; a response to the dust's state, not its
  position);
- dust stiffness inside baryonic regions only (relax G2 by y): det > 0 then needs e_dd >= e_hd^2/e_hh ~ 4 at the edge,
  i.e. in-galaxy dust pushed outward ~4x its own pull, a large change to how cold charge falls into galaxies;
- or no dust inside galaxies at all (supply), which RTN1 found leaves the amount short.

Limits: Newtonian order, spherical, local in (s_h, s_d, y); a covariant theory could have terms outside this grammar.

Files: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, ska1_derive.py/.out, ska1_search.py/.out/.json,
ska1_search_all.json. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
