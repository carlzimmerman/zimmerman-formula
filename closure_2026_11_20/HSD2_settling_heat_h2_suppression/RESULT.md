kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

# HSD2 RESULT: settling heat as a native H2 suppressor for heavy seeds (H-SETTLEHEAT), both footings (2026-11-20)

Criteria FROZEN_CRITERIA.md + lit.json, sha256 9c105b37...2e526 / 0b54498c...0a2ea2, sealed 2026-11-20T19:47:51Z
(SEAL.md) before any script existed. No amendment. KA1-KA6 PASS; MUTATE PASS. Untracked; nothing committed.

## Verdict (same on both footings)
**canonical / alt: ALLOWED ONLY IF the whole halo's deep-well settling energy lands only on the central 1e6 Msun of
gas, timed to its collapse (NOT ADOPTED). vs LCDM: SAME heavy seeds (frozen point; see below).**
- **Every physical deposition fails at K3.** With the heat released over the halo's settling time and shared by its
  gas (RATE, primary) the window opens only in 8 massive, early cells (10^8.5-10^9 Msun at z 15-25, 10^8 at z 25):
  eps_h 0.28-1. Timed exactly to the central collapse (ENERGY), 9 cells, eps_h >= 0.31. Today's clusters allow at most
  eps_h <= 0.0126 (Iqbal+17 r500-r200 non-gravitational energy 0.05 +- 0.18 keV, 2 sigma, kT 4 keV). That is 22 times
  too little (14-36 across the chemistry brackets).
- **It survives only under the most generous accounting I could write down.** The halo's whole infall energy, counted
  as a fall to the centre of an NFW c 4 well (6.6 x E1), must go into the central 1e6 Msun of gas exactly while it
  collapses. Then eps_h 3.2e-4 to 0.020 passes every test (K3b < r500: eps_h <= 0.0206). FAV1e5 allows 3.2e-5 to 7.9e-3
  and FAV1e4 3.2e-6 to 7.9e-4, both capped above by K1. No mechanism on record does this deposition. The record puts
  the clock's settling at the fold (THEORY_ASSEMBLED joint item 1), near r_vir, and the standing state does not fall
  to the centre. Contact couplings are dead (MEDIUM_DESIGN section 3). So the condition is a bound, not a design.
- **The settling energy is too small for the job; it is not too large.** Holding the central gas at >= 8000 K to
  1e4 cm^-3 costs E_need 19-60 eV per H. That is 17-53 times the gas's thermal energy, because H2 re-forms and radiates
  during the whole collapse. The cold component's E1 energy is only 8-193 eV per H (5.41 x (3/2) sigma^2). Unbinding is
  never the limit: radiation below T_vir gives eps_unbind 23-1400 (0.86 in the smallest z 10 cell). The no-radiation
  value is 0.184.
- **If only the excess over the law's standing state is released** (E2 = (3/2)(sigma^2 - sigma_law^2), reported), 7
  (canonical) / 10 (alt) of the 25 atomic cells release nothing, because sigma_law >= sigma_vir. The best RATE eps_min
  then becomes 0.47 / 0.50.

## Stage W numbers (both footings agree to < 0.2 %; `hsd2_stageW.out`, `.json`)
- A_min (constant heat per H that prevents the H2 runaway to 1e4 cm^-3) = 8.3e-26 erg/s in 24 of 25 cells, and 1.2e-25
  at z 25, 10^9. It hardly depends on M or z because the deciding stretch is near the no-return density, where the
  history is forgotten. The 6000 K floor gives the same eps in all cells but one, so the failure is a true runaway.
- eps_min RATE: 16.7 (z 10, 10^7.5) down to 0.278 (z 25, 10^9). ENERGY: 2.9 down to 0.31. FAV1e6: 0.20 down to 3.0e-4.
- Window [eps_min, min(1, eps_unbind)]. RATE is open in (z, log M): (15, 9), (17.5, 8.5), (17.5, 9), (20, 8.5),
  (20, 9), (25, 8), (25, 8.5), (25, 9). ENERGY adds (10, 9) and (12.5, 9) and drops (25, 8). FAV is open in all 25.

## Outcome inside a window (reported; `hsd2_stageO.out`)
- Inflow c_s^3/G at 8000 K = 0.095 Msun/yr, above the 0.04 direct-collapse line (IVH20 0.01-0.1; Hosokawa 0.1 is
  borderline). Halo-driven f_b V^3/G: 0.07-7.5 Msun/yr (V_vir) and 0.14-2.2 Msun/yr (V_flat).
- g_N/a0 at the 8000 K Jeans radius is 0.02-0.09 at the virial density (deep law regime) and 9-11 at 1e4 cm^-3
  (Newtonian). So the central collapse is Newtonian, and the law acts only on the outer, low-density gas.
- Growth (eps 0.1; QSG2's t_E 50.05 Myr): from z 10, 1e5 Msun reaches 10^7.45 at duty 1 and 10^6.22 at duty 0.5.
  - At duty 0.5, 1e5 reaches 7.3 only from z >= 17.5 (7.33), and 7.7 only from z 25.
  - 1e6 reaches 7.7 from z >= 12.5 (7.76).
  - 1e4 never reaches 6.9 at duty 0.5 (6.70 from z 25).
  - Every grid cell is in G_Q.
- Abundance in the surviving FAV1e6 range runs from 1.5e-6 cMpc^-3 (eps 3.2e-4: only 10^9 halos at z 25) to 5.9
  (eps 0.020: every halo >= 1e8 at z 10-25). The LRD density 5.1-7.5e-5 (QSG1) falls between two grid steps
  (1.5e-6 -> 1.5e-2), so the eps that matches it is not resolved.

## Kill tests (`hsd2_results.json`)
| test | RATE / ENERGY | FAV1e6 (the surviving level) |
|---|---|---|
| K1 overproduction | does not fire (seeds only in massive, early halos) | does not fire; rho_seed(1e4) <= 5.9e4 < 6.5e5; F(z 10) <= 0.44 < 0.5 |
| K2a IGM by z 10 | q_max = 2.90 / 2.96 x eps eV per H < 18.8 at any eps <= 1: cannot fire | same |
| K2b forest folds (reported) | ceiling 0.030 (v_f 30, f 0.76) to 0.89 | surviving eps <= 0.020 is below both: no condition |
| K3 clusters | **FIRES**: needs eps >= 0.28 against a 0.0126 ceiling (K3a) | K3b ceiling 0.0206 sets the top |
| K4 Bullet / CMB | does not fire: f_coll(z 1100) = 0 (sigma 0.017 at 1e3 Msun) | same; the condition below is part of the hypothesis |
| K5 one eps_h | intersection empty (partial) | intersection [0.20, 0.86] non-empty, but all of it is excluded by K3b |

- K4 condition: the heat is released only at the first falling-to-standing transition, it is drawn from the
  component's infall relative to its own standing frame (no momentum to the gas), and it is never re-released when
  standing halos merge. No record row measures heat at settling. B.R1, B.R25 and A.R32 require the component to stay
  decoupled and collisionless, and this keeps it so.
- K1 caveat (not graded): at the top of the FAV1e6 range, 44 % of atomic halos at z 10 (all halos >= 1e8) seed
  >= 1e4 Msun. A Milky-Way or M33 main progenitor of that mass would then host one. M33 < 1500 (Gebhardt+01, no CL
  stated) holds only if the seed was ejected or wanders. The frozen 0.5 line was not crossed.

## vs LCDM (frozen tolerance x 10)
- r_h (atomic halos at z 10, form B / LCDM) = 1.107 / 1.116. LCDM's LW route gives 1e-10 to 1e-4 cMpc^-3 (lit.json).
- At the smallest surviving eps, n_settle = 1.5e-6, so the ratio is 1.12 / 1.13 at LCDM's upper end: **SAME**.
- Reported, not the label: above eps ~ 5e-4 in the FAV1e6 range, n_settle is 1.5e-2 to 5.9, i.e. **MORE** by up to
  6e4. The label depends on where eps_h sits, and nothing fixes it.

## Known answers and mutation
- KA1 c_s^3/G(8000 K) = 0.0947 Msun/yr (IVH20 0.0905). PASS. KA2 t_E = 50.0545 Myr. PASS.
- KA3 GP98 H2 cooling at 1000 K = 5.77e-25 erg cm^3/s, 1.18 x WF07. H2 cooling time at n 100, 1000 K, x_H2 1e-3 =
  0.126 Myr. PASS.
- KA4 no heat, no LW: T falls to 145 K at n 1e3 with x_H2 1.9e-3 (the textbook runaway). PASS.
- KA5 J_crit = 144 J21. This is in the frozen range [30, 1e5], so PASS, but it is low against one-zone 1e3-1.4e3 and
  T5 1e4-1e5 (no shielding, no H- detachment here). If this chemistry under-produces H2, E_need is underestimated, which
  is lenient to H-SETTLEHEAT. At 10 x E_need, FAV1e6's smallest eps would be 3e-3, still under K3b.
- KA6 M(1e4 K, z 10) = 2.833e7 Msun. PASS.
- MUTATE (P_1 x 1e-4 planted, `hsd2_stageO_MUTATE.out`, `hsd2_results_MUTATE.json`): the RATE window empties in every
  cell, and the label flips to "FAILS AT W; FAV1e5: K3; FAV1e4: K3" on both footings. With eps_h = 0, vs LCDM reads SAME.
  PASS.

## Limits and disclosures
- One-zone, free-fall imposed (pressure never halts the collapse), so very large heating "succeeds" trivially. Only
  the minimum heating is used.
- Constant cold core; no LW, X-ray or cosmic-ray background; no shielding; GP98 H2 fit used to 1e4 K.
- The rates marked FROM MEMORY in lit.json (Abel97 / Cen92 fits, HM79 LTE) were not page-read.
- The n_end 1e6 bracket is dominated by Lyman-alpha holding T just below 8000 K on the atomic track (x_H2 ~ 1e-9), not
  by H2, so it overstates the need (eps up to 3e5). It is reported only.
- Deposition is an assumption bracketed by the five levels. K3 uses literature per-particle budgets
  (PROVISIONAL; kT 4 keV taken low, which helps the hypothesis; 6 keV makes the ceilings 0.0084 / 0.0137).
- Two code fixes were made before any graded number: the H2 + H dissociation rate is now computed in logs (an
  exp-underflow crash in stage W), and np.trapezoid became np.trapz (numpy 1.26). Neither changed a criterion.
- Not blind (see criteria). No Lean certificate was written; it was not requested and this is not a deposit.

## Compute (all stage logs)
KA 0.9 s x 2; stage W 1.4 s (crashed) + 207 s; stage O 0.7 s (crashed) + 1.0 s; MUTATE 1.1 s; brackets 0.6 s;
n_end diagnostic ~3 s. **Total about 3.6 min.** Peak RAM 0.37 GB; nice 15; one thread; no downloads (web pages only,
via two Opus look-ups).

## Files (this folder)
FROZEN_CRITERIA.md, lit.json, SEAL.md, hsd2_lib.py, hsd2_ka.py / .out / .json, hsd2_stageW.py / .out / .json,
hsd2_stageO.py / .out, hsd2_results.json, hsd2_stageO_MUTATE.out, hsd2_results_MUTATE.json, hsd2_brackets.py / .out /
.json, *.err (wall times). (parts/ is created empty by hsd2_lib on import.)
