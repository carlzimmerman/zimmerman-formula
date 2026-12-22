# MBF4 DEPARTURES (from `CANDIDATES.md`, beace98307, and the addendum's H2-H5)

Each item says whether it was decided before or after the numbers were seen. No departure moves a word between KEPT and
STRIPPED, except where D2 says so.

- **D1. Two held edges, both reported (before the numbers).**
  - The brief allowed r_t = sqrt(G M_b/g_ext) "or a law-field version", so both are printed and the words are given per
    edge.
  - r_t is the record's edge (U1 T3): Newtonian, point mass.
  - r_t,law is where the body's own isolated law field, with the L* screen where adopted and a Plummer profile
    (a = r_h/1.305) for clusters and dwarfs, equals g_ext. It is the self-consistent marginal edge (CF4, CF6).
  - For extended bodies whose screened field nowhere reaches g_ext (every cluster and Draco with the screen as adopted),
    r_t,law = 0 while r_t is 11-14 pc. For point masses with the bare law, r_t,law exceeds r_t.
  - So neither edge is a bracket in one direction for all systems. With the screen as adopted, the MS lane word changes
    with the edge in three cells (canonical from both starts, alt from S-ISO; RESULT lead table and 4d). Both are printed.
- **D2. Wide binaries without the screen: the graded gamma is the record's static band times the hosted share (after the
  numbers).**
  - My monopole static gamma (1.22-1.33 at 10-30 kAU) is above the record's full-field static law: K-AQUAL asymptote
    1.1774 / 1.2128 (RHOC2 `G2/RESULT.md` line 26); Arm A band [1.1614, 1.1814] / [1.1917, 1.2267] (lines 76, 78).
  - The graded prediction is therefore gamma_pred = 1 + f_EFE (band - 1), with f_EFE from my model at 10-30 kAU.
  - This was decided after seeing the monopole numbers. It moves MS S-EFE from TENSION / EXCLUDED (raw) to CONSISTENT
    (band-scaled), and the raw values are printed beside.
  - S-ISO reads EXCLUDED either way.
  - The scaling is not applied at 2-5 kAU, where the static boost itself is 1.04-1.25.
- **D3. The D10 screen check missed by more than 10 per cent (rule stated in CANDIDATES section 3, before the numbers).**
  - Pal 4, canonical, E_mid:
    - (sigma/sigma_N)^2 unscreened 3.273 against D10's 4.959;
    - at L* 24 pc 1.434 against 1.741 (D10 README line 29).
  - The extra pull is low by 41-43 per cent. The screened / unscreened ratio of the extra (0.191 against 0.187) agrees.
  - Per the rule, the screened column is reported as an approximation with this miss.
  - The shares f_EFE and f_iso are ratios within one model, so the miss largely cancels in them. It does not cancel in
    absolute sigma or gamma.
- **D4. Dwarfs (before the dwarf numbers; the record row was located first).**
  - RB2's form B reference has no host field, so S-EFE and S-ISO coincide.
  - The record's class median was recomputed from KSD1's per-system Delta_g: RESULT lines 101-102 for canonical and
    `ksd1.out` for alt. As |Delta_g|/2 that is 0.120 / 0.100 dex.
  - KSD1's printed +0.281 / +0.241 dex in g (line 96) is a posterior median of the signed Delta_g, a different
    statistic.
  - The stripping field is taken at the midpoint of KSD1's p16 / p84 pericentre.
- **D5. Orbits (before the numbers).**
  - E and L come from (R_GC, w_rel, pericentre) in the law potential of PAL1's Milky Way. The rule falls back to the
    record's (peri, apo) when the present speed cannot reach the stated pericentre with L/R_GC <= w_rel.
  - That rule switched Pyxis (both footings; R_GC 38.6 kpc sits at its 38.7 kpc pericentre) and Crater on alt.
  - The resulting apocentres differ from H3's Newtonian-halo values, for example Pal 3 127.1 against 112.7 kpc. The
    shares depend on the pericentre, which is the record's value in every case.
  - Law-orbit pericentres are used for Pal 4 (65 / 61 kpc) and Pal 14 (0.64 kpc) as H3 directs.
- **D6. Word tally (written after the per-system numbers were printed, applied mechanically).**
  - KEPT and STRIPPED are both tested at every graded radius whose static extra exceeds 10 per cent of Newton. That is
    the frozen text for KEPT and the stricter reading of "the graded radius" for STRIPPED. For STRIPPED it changes no
    word against using r_h alone. For KEPT, Pal 4 (moved screen, S-ISO r_t: 1.22 at r_h, 0.75 at 2 r_h) reads WEAKENED,
    not KEPT.
  - Sun-place systems are graded at 1.778e-10, with 2.32e-10 printed as a sensitivity.
  - The optional Fornax is reported separately.
- **D7. The solar-mass star and the word tally were added to `mbf4_estimates.py` after commit be88126340.**
  - The main and MUTATE runs were repeated, and both appear in the RESULT commit.
  - Every earlier line of `mbf4_estimates.out` is unchanged; only 32 lines were added (git diff).
- **D8. mu_K = 0.1 per Mpc was not run separately (before the numbers).**
  - The hold equation's -mu_K^2 Xi term is (mu_K r)^2 <= 1e-8 of the gradient term at <= 10 kpc.
  - The uniform Bernoulli charge mu_K^2 w^2/(4 pi G) is 7e-28 kg/m^3, about 2e-6 of rho_G at the Sun.
  - So the mu_K = 0 numbers stand for 0.1 per Mpc.
- **D9. Upper estimates, not solved terms.**
  - The Sun's l = 2 tidal scale at the held edge, (1 - mu_e) g/R_D, is an upper estimate.
  - t_f is the local stripping time sqrt(2 R_D/g_ext), not a solved transient. The orbit sets the state at the first
    pericentre.
  - Neither moves a word: the MS Solar-System word is fixed by the gamma - 1 and Mars lines alone.
- **D10. Pal 14.**
  - At the law-orbit pericentre (0.64 kpc) the Jacobi radius, 12 pc, is inside r_h. Its zeros are tidal, as in PAL1's
    NOT EVALUABLE (TIDES).
  - With the Newtonian-halo pericentre (3.75 kpc) it was not run.
- **D11. Card state.** The addendum (line 15) has 9 / 4 / 4 on each footing. Carl's decision of 2026-12-22 has 9 / 4 / 4
  on canonical and 9 / 5 / 3 on alt. Both are quoted; this lane changes neither.
