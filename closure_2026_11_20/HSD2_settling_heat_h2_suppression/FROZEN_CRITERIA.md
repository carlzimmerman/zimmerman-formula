# HSD2_settling_heat_h2_suppression: FROZEN CRITERIA (written before any script exists or prints a number)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. TEST lane under form B (owner 11-09):
the a0 law plus cold dark energy (a gravitating field component, never a particle) counted once. Same rules of
engagement both sides; nothing here says the data favour the framework. Footings canonical / alt graded separately,
never pooled. Untracked; no git action.

**Not blind.** Known before this file: QSG1 numbers; QSG2 (form B ties LCDM on QSO1 timing; heavy seed needed at duty
0.5; latest seed z 11.9 / 9.75 for 1e4 / 1e5 to 7.3); GCR1; census rows A.R35 / B.R26 / B.R25 / B.R1; MEDIUM_DESIGN
section 3; GAS1 and AMW1 headlines; the literature in `lit.json` (read before this file). Order-of-magnitude hand
estimates (not graded) suggested the settling energy may be short of the H2 cooling budget; no script was run.

## Hypothesis H-SETTLEHEAT (NOT ADOPTED, new)
A fraction eps_h of the cold component's infall energy, released only at settling (where and when the clock comes to
stand), heats the central baryons of settling halos, holds them at >= 8000 K against H2 cooling, and lets
atomic-cooling halos collapse directly to heavy seeds without a Lyman-Werner (LW) background. eps_h <= 1 by definition.

## Inputs (none fitted here)
- Cosmology per footing: `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_<foot>_cold.json` via QSG2's library
  (read only; its cached CAMB spectra). R_c = oc/ob from the same file (5.4096 / 5.4123). LCDM = QSG2's Planck 2018.
- a0: a0kit.footings() (used for the law's sigma_law^2 = (1/2) sqrt(G M_b a0), V_flat, and g/a0 of the inflow; reported).
- X = 0.7547, n_He/n_H = 0.0813 (Y_p 0.2453, FROM MEMORY). mu = 1.22 neutral (as QSG2), 0.6 ionised (clusters).
- Literature: `lit.json` (PROVISIONAL / SNIPPET / FROM MEMORY flags as there).

## 1. Energy budget and the window (stage W)
Grid: M_h in {1e7, 10^7.5, 1e8, 10^8.5, 1e9} Msun x z in {10, 12.5, 15, 17.5, 20, 25}. A cell is atomic iff
T_vir >= 1e4 K (QSG2's T_vir, Bryan-Norman Delta_c, form B's own background per footing). Only atomic cells are graded.
- sigma^2 = k T_vir / (1.22 m_p) (= V_vir^2 / 2). Settling energy per unit cold mass, primary E1: e = (3/2) sigma^2.
  Reported: E2 = (3/2) max(sigma^2 - sigma_law^2, 0) (only the excess over the law's standing state); deep well
  e_deep = V_vir^2 c / [ln(1+c) - c/(1+c)], c = 4 (= 9.884 sigma^2; the most energy any infall can give).
- t_set = halo free-fall time at the virial mean density, sqrt(3 pi / (32 G Delta_c rho_crit(z))).
- Heating per H nucleus at eps_h = 1, primary deposit (shared per unit gas mass by all of the halo's gas, constant over
  t_set): P_1 = R_c e (m_H / X) / t_set.
- One-zone collapse of the central gas: n_H0 = X f_b Delta_c rho_crit(z) / m_H, T0 = T_vir, x_e0 = 2e-4, x_H2,0 = 2e-6
  (FROM MEMORY residuals); dn/dt = n / t_ff(rho_gas + rho_cold,vir) with rho_cold,vir = (1 - f_b) Delta_c rho_crit(z)
  held fixed; energy equation with compression (gamma 5/3), heating A per H, cooling: Lyman alpha, collisional
  ionisation, recombination, bremsstrahlung (Cen 1992), Compton off the CMB at z, H2 (GP98 low-density fit combined
  with HM79 LTE as Lambda = Lambda_LTE / (1 + Lambda_LTE / Lambda_low)), H2 collisional-dissociation cooling (4.48 eV).
  Chemistry: H, H+, e, H-, H2, H2+ (H- and H2+ in equilibrium); rates as listed in lit.json "chemistry" (GA08 H2 + H
  dissociation with its n_cr; k(H- + H -> H2) = 1.3e-9, bounds 0.65e-9 / 5e-9 reported as CHEM-LO / CHEM-HI). No
  three-body formation (n_end <= 1e6). No LW radiation except in KA5.
- **eps_min,rate (primary):** A_min / P_1, A_min = smallest constant A (log bisection to 1 %) with T >= 8000 K at every
  step until n_H = n_end = 1e4 cm^-3 (the no-return density, IO12 / IVH20, PROVISIONAL).
- **E_need (time-optimal):** free evolution until T first reaches 8000 K, then T held at exactly 8000 K; E_need =
  integral of the heat per H needed to hold it (compression credited), to n_end. eps_min,energy = E_need / (P_1 t_set)
  (whole halo's E1 energy, spread over all gas, timed optimally).
- **FAV (most generous accounting):** the whole halo's deep-well energy lands only on the central M_dep of gas, timed
  optimally: eps_min,FAV(M_dep) = E_need / [P_1 t_set x 6.589 x max(1, f_b M_h / M_dep)], M_dep in {1e6, 1e5, 1e4} Msun.
- **eps_max = min(1, eps_unbind)**, eps_unbind = [Lambda_at,max / n_H + e_bind / t_set] / P_1: Lambda_at,max = max over
  T in [8000 K, T_vir] of the atomic + Compton cooling at n_H0 with collisional-ionisation-equilibrium x_e (the most
  the gas can radiate while bound and below T_vir; H2 excluded); e_bind = (3/2) k T_vir x 1.0813 per H. Heating above
  this cannot be radiated below T_vir and puts more than the binding energy into the gas within t_set. Reported: the
  no-radiation value e_bind / (P_1 t_set) (= 1.0813 x 1.22 X / R_c).
- **Window** of a cell at accounting level L: [eps_min,L, eps_max], open iff eps_min,L <= eps_max.
- Reported brackets (never graded): T_floor 6000 K; n_end 1e6; GAS-ONLY collapse (rho_cold off); CHEM-LO / CHEM-HI;
  x_e0 = 1e-2; E2 energy.

## 2. Outcome inside a window (stage O; reported unless used by a K test)
- Inflow: Mdot = c_s^3 / G at 8000 K (isothermal c_s, mu 1.22); halo-driven f_b V^3 / G with V = V_vir and V = V_flat =
  (G f_b M_h a0)^(1/4); g_N / a0 at the Jeans radius of 8000 K gas at n_H0 and at 1e4 cm^-3; DC condition Mdot >=
  0.04 Msun/yr (IVH20 0.01-0.1, Hosokawa 0.1: both reported).
- Growth: QSG2's log_M_reached (eps 0.1, t_E from QSG2's library; duty 1 and 0.5) for seeds 1e4 / 1e5 / 1e6 from each
  grid z to z 7.0451, against 6.9 / 7.3 / 7.7. **G_Q** = cells where a 1e6 seed at duty 1 reaches 6.9 (the most
  lenient: the cells that could make QSO1 at all).
- Abundance: Sheth-Tormen top-hat on QSG2's cached spectra (QSG2's own functions); a grid cell carries the halos in
  its 0.5-dex mass bin (the 1e9 cell carries all M >= 10^8.75). n_seed(eps) = max over grid z of the summed n of cells
  whose window contains eps. Compared with the LRD density 5.1e-5 - 7.5e-5 cMpc^-3 (QSG1).

## 3. Kill tests (frozen before the numbers). eps grid: 10^-6 to 1 in 0.05 dex.
E_allow,L = eps values inside at least one open window of a G_Q cell at accounting level L. A test excludes eps values;
it FIRES at level L if it excludes all of E_allow,L. JOINT fires if every eps of E_allow,L is excluded by some test.
- **K1 overproduction.** Excludes eps if (a) rho_seed = 1e4 Msun x n_seed(eps) > 6.5e5 Msun cMpc^-3 (Marconi+04 upper,
  the largest of lit.json) or (b) generic seeding: F(eps) = n_in-window(eps, z 10) / n_atomic(z 10) >= 0.5, so the
  main progenitor of an M33-like galaxy seeds >= 1e4 Msun at its centre, against M33 < 1500 (Gebhardt+01) / < 3000
  (Merritt+01). Caveat reported: recoil ejection / wandering is not modelled.
- **K2 IGM.** K2a (graded): IGM heat by z = 10 from settling, per H. Upper bound q_max = eps R_c sum over halos with
  T_vir >= 2e3 K of f_coll,bin (3/2) sigma^2 (m_H / X) (every joule escapes); if q_max >= 18.8 eV per H (heat all IGM
  to 2e4 K and ionise it: tau would exceed Planck's 0.054 +- 0.007), refine with only the gas of cells where eps >
  eps_unbind escaping with its net heat; K2a excludes eps only if the refined value also exceeds 18.8 eV. HERA gives
  lower limits only (lit.json) and cannot exclude heat. K2b (reported; a condition, not a kill): if the clock also
  stands in the forest's folded filaments at z = 3, heat per baryon mass eps R_c (1/2) v_f^2 x f_fold with v_f 10-30
  km/s, f_fold 0.23-0.76, against 2 sigma of T0 (Gaikwad z 3: 2 x 1322 K -> 0.578 eV per m_p for ionised gas).
- **K3 today's clusters.** Settling continues today; the same eps heats the gas where the cold component settles.
  K3a (primary and ENERGY levels; deposit where the component settles): per ICM particle in r500-r200 heat = eps R_c
  (3/2) kT, kT = 4 keV; excludes eps if > 0.41 keV (Iqbal+17: 0.05 +- 0.18, 2 sigma upper). K3b (FAV levels; deposit
  central, deep well): within r500, eps R_c 9.884 kT per particle > 4.4 keV (Chaudhuri+13 SPH 2.8 +- 0.8, 2 sigma
  upper; the most lenient on record). Reported: kT 6 keV.
- **K4 Bullet / CMB.** Condition stated with the hypothesis: heat only at the first falling-to-standing transition,
  drawn from the component's infall relative to its own standing frame (no momentum to the gas), never re-released
  when standing halos merge. FIRES if the collapsed fraction at z = 1100 (smallest QSG2 mass, 1e3 Msun, sigma grown
  back from z 80 by the linear growth ratio) exceeds 1e-6. Record rows that bear on it: B.R1, B.R25, A.R32 (reported).
- **K5 one eps_h.** Intersection over all atomic G_Q cells of the windows at level L. Empty: no single eps_h makes every
  atomic halo a seed. K5 fires only if the intersection is empty AND E_allow,L is empty; if only the intersection is
  empty, the condition "seeds form only in the cells whose window contains eps_h" is added.

## 4. Labels per footing (always NOT ADOPTED)
Levels in order: RATE (primary), ENERGY (heat timed to the central collapse), FAV 1e6, FAV 1e5, FAV 1e4.
- **H-SETTLEHEAT SURVIVES:** RATE has E_allow non-empty, no test fires, JOINT does not fire, no condition needed.
- **ALLOWED ONLY IF <conditions>:** the first level that passes all tests jointly; conditions = that level's assumption,
  plus K2b if it fires for every surviving eps, plus the K5 partial condition if it applies.
- **FAILS AT <K>:** no level passes. "W" if RATE's E_allow is empty; then the tests that close each non-empty level.
- **NO VERDICT (<missing input>):** a deciding test lacks an input.
- **vs LCDM (tolerance x 10):** n_HS,L in [1e-10, 1e-4] cMpc^-3 (lit.json). n_HS,B = r_h n_HS,L + n_settle, r_h =
  form B / LCDM atomic-halo abundance at z 10 (same pipeline); n_settle = n_seed at the smallest surviving eps if the
  label is SURVIVES / ALLOWED, else 0 (no surviving eps). MORE if n_HS,B / n_HS,L > 10 at the upper LCDM end; FEWER if
  < 0.1 at the lower end; SAME otherwise.

## 5. Known answers (before any graded number; a failure stops the lane for an amendment)
- KA1 c_s^3 / G at 8000 K (mu 1.22, isothermal) in [0.08, 0.11] Msun/yr (IVH20 Eq 4 gives 0.0905).
- KA2 QSG2's t_E = 50.054 Myr reproduced to 0.01 Myr.
- KA3 H2 low-density cooling at 1000 K: GP98 as coded within x 1.5 of WF07 (GA08 Table 8) 4.9e-25 erg cm^3/s; and the
  H2 cooling time at n_H 100, T 1000 K, x_H2 1e-3 is printed (textbook point).
- KA4 no heat, no LW, M 1e8, z 15, both footings: T falls below 1000 K before n_end (the textbook H2 runaway).
- KA5 LW only (k_LW = 1.38e-12 J21 s^-1, no H- detachment, no shielding): J_crit (smallest J21 keeping T >= 6000 K
  to n_end) in [30, 1e5] (lit.json range).
- KA6 QSG2's M(1e4 K, z 10) = 2.83e7 Msun reproduced to 1 % (canonical).

## 6. MUTATE (separate outputs `*_MUTATE.*`)
Plant P_1 x 1e4 if RATE's W fires in the primary run (else P_1 x 1e-4). The RATE window state must flip in G_Q (open
<-> empty) and the label must change. Also eps_h = 0: n_settle = 0 and the LCDM label must read SAME.

## Limits stated now
One-zone, not 3-D; constant cold core; no LW, X-ray or cosmic-ray background; no shielding; deposition is an
assumption (three levels bracket it); clusters by literature per-particle budgets, not simulated.
