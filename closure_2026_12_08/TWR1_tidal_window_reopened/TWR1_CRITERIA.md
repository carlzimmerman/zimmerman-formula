# TWR1 frozen criteria: does CQ1's tidal-threshold window reopen, and where does G2 land inside it?

2026-12-08. Written and committed alone, before any script or number of this lane. Carl's words for this push: "keep
going ultrathink i want all gates passed" (2026-12-08). Decision 12-08b fixes only the core: the law
nu = 1/2 + sqrt(1/4 + 1/y) and a0 = kappa c sqrt(G rho_DE) on two footings (canonical 9.3603e-11, alt 1.1312e-10 m/s^2,
never pooled). The screen and L* are free to replace in a proposal. This lane proposes nothing for adoption and changes
no gate word. kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle.

## The question

CQ1 (`cq_lanes_2026_11_04/CQ1_screening_window/`, criteria 98d0cbbefe) built a QUMOND-type screen in CW1's solver:
F_r = F_theta = 0 at nodes x < rscr (the phantom source (nu - 1) g_N zeroed inside the screening radius). Its families
(i) tidal threshold T* (screened where the largest eigenvalue of the Newtonian tidal tensor >= T*) and (ii) Vainshtein
length ell (screened where 2 G M(<r)/r^3 >= T_V = c^2/ell^2) were closed only by the outer globulars (Pal 14, Pal 4).
PAL1 found Pal 14 is not an equilibrium test; P4R1 found Pal 4's rejection of the unscreened law NOT ROBUST.

Is there a T* (family i) or ell (family ii) that passes, at once and on each footing: G1 Cassini, G3 planets, the
unscreened rows (SPARC, dwarfs, Milky Way midplane), and G2 (the pooled DR4 gamma through the registered pipeline inside
Arm A's band)? G6 is reported explicitly beside, never hidden.

## What is pinned (read only, SHA-256 checked at run time; a mismatch stops the run)

| file | SHA-256 |
|---|---|
| `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py` (solver, nu, planets(); exec'd from source, never run) | b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (imported, bytecode off) | 7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9 |
| `cq_lanes_2026_11_04/CQ1_screening_window/cq1.json` | 66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d |
| `closure_2026_12_08/P4R1_pal4_robustness/p4r1.json` | 93e73682a4d87df7eaf936a6c2c4f2b875ee3e807f40e4bb1ab4e8d15778f7af |
| `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json` and `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | printed at run time |

## The wrapper (the smallest one; no file above is edited)

1. **Solver.** CW1's `Solver` source, exec'd with CQ1's one added line, verbatim:
   `if getattr(s, 'rscr', 0.0) > 0: Fr = np.where(X < s.rscr, 0.0, Fr); Ft = np.where(X < s.rscr, 0.0, Ft)`.
2. **No code takes a per-pair radius.** CW1 injects into the frozen pipeline, per pair, the mu-averaged one-body boost
   gamma_avg(x) at x = r_3D / r_M (r_M = sqrt(G M_tot / a0), eta from 1.9e-10 inverted, form PQ), velocity scaled by
   sqrt(gamma). TWR1 keeps exactly that and adds the screen.
3. **Why a step is exact for this injection.** The l = 0 radial field of the curl-free projection of F equals the l = 0
   part of F_r at the same radius (in CW1's solver g_r,0 = a_0, a local quantity; physically, Gauss: the enclosed
   phantom charge is the flux of F through the sphere). Zeroing F inside x_s therefore gives gamma_avg = 1 at x < x_s and
   gamma_avg = gamma_PQ,avg at x >= x_s, exactly. Check KG verifies this on the patched solver before it is used.
4. **The per-pair mass.** `make_population` does not return the true masses or r_3D. TWR1 exec's its source with one
   textual change: the returned dict also carries `Mt=Mt[sel], M1=M1[sel], r3d=r3d[sel]`. The random-number calls are
   untouched; check KP verifies every original key is bit-identical to the unpatched function.

## The per-pair screening radius (CQ1's rule)

For a pair of total mass M_tot = M1 + M2: the tide at distance d from the pair, from both stars (each star's own tide
plus the companion's, far-field form), is 2 G M_tot / d^3; the host tide T_host = 9.08e-30 s^-2 (CQ1's largest Milky
Way midplane value, 4 pi G rho_b) is added. Family (i): r_s = (2 G M_tot / (T* - T_host))^(1/3). Family (ii), point
mass: the same sphere with T* -> T_V = c^2 / ell^2. A pair is screened (gamma = 1) iff r_3D < r_s; otherwise gamma =
gamma_PQ,avg(r_3D / r_M). x_s = r_s / r_M.
Variants (information, no word): V1 the heavier star's mass alone (smaller sphere); V2 the phantom density zeroed
instead of F (no surface layer: gamma = gamma_PQ(x) - (gamma_PQ(x_s) - 1) at x >= x_s, 1 inside; Cassini is not
computed for V2, so V2 has no window).

## Gate lines

- **G1 Cassini.** CW1/CQ1 solver, eta from 2.32e-10 inverted (CQ1's field). The line is **Q2 <= 9.0e-27 s^-2**
  (Hees 2014). x_s,min = the smallest solver node with q <= line there and at every larger node (CQ1's rule, same
  `qcurve`). Upper bound on T* (and T_V): 2 G M_sun / (x_s,min r_M)^3 (CQ1's conversion). Printed beside, not for the
  word: Park's 5.2e-27 (CQ1's line and form B's frozen G1 letter) and the field 1.778e-10 used as Newtonian.
- **G3 planets.** The monopole anomaly |gamma_avg - 1| G M_sun / r^2 of the screened solver at Earth 1.0, Mars 1.524,
  Saturn 9.58 AU must be <= 8.6e-15, 1.40e-15, 6.9e-15 m/s^2, at every T* graded. CW1's planets() worst Z (CZ3 rows) and
  the quadrupole size Q2 r at each planet are printed beside (Q2 is G1's quantity). CQ1's planets bound on T*
  (6.03e-17 s^-2, r_s >= 11 AU) enters the window as an upper bound.
- **Unscreened rows (lower bounds on T*, T_V), read from cq1.json:** G6-SPARC r_screen <= 0.1 r_M for every galaxy
  (UGC 4483 binds: 2.24e-26 / 2.98e-26), dwarfs unscreened at r_h (Upsilon 3), Milky Way midplane unscreened. Family
  (ii) uses CQ1's (ii) rows.
- **The window** per family per footing: [largest lower bound, smallest upper bound] over the rows above. The globulars
  are not in the window (they are reported as G6, below).
- **G2.** The pooled DR4 gamma_inf of the registered pipeline for this screen against **Arm A's band, 1.1614-1.1814
  canonical / 1.1917-1.2267 alt**. Primary estimate: the mean over CW1's own four PQ realisations per footing (the
  populations that gave S4), every grid point fitted with common random numbers (one fit seed per realisation, the same
  at every T*). The data reading of G15 is printed beside: gamma-hat 1.1375 (sigma_tot 0.0629) / 1.1575 (0.0572), from
  outcome_map_dr4.out, with z = (gamma_pred - gamma-hat) / sigma_tot as information.
  Extended set (information): 16 fresh realisations (seed 20261209) through the same fits; if its word differs from the
  primary's the word is printed with the flag FRAGILE.
- **Grid.** T* = 10^(k/8) for k = -216 ... -184 (1e-27 to 1e-23 s^-2), plus the exact window ends and Park's end, on
  each footing. ell = c / sqrt(T) for family (ii). If the mean gamma crosses a band edge between two window grid points,
  bisect in log T* (12 steps, same random numbers).
- **G6, explicit.** This screen leaves every globular unscreened (Pal 4's tide 1.17e-29 << T*), so G6 reads P4R1's
  unscreened-law cells of Pal 4: central (Delta chi2, word) and the frozen justified corner (Delta chi2, word), both
  footings, from p4r1.json. Printed in the lead.

## Words (per family per footing)

- **WINDOW, G2 IN BAND**: the window is open and at least one graded point in it has mean gamma_inf in Arm A's band.
- **WINDOW, G2 BELOW BAND**: the window is open and every graded point is below the band's floor. Print the best
  (largest) pooled gamma, where it sits, and its gap to the floor.
- **WINDOW, G2 ABOVE BAND**: the window is open and every graded point is above the band's top (stated for
  completeness).
- **NO WINDOW**: the largest lower bound exceeds the smallest upper bound; name the binding pair.
- **NOT EVALUABLE**: any of K0, K1, K2, KG, KP fails.
A window with mixed above/below points and none in band after bisection reads **WINDOW, G2 STRADDLES** (stated so no
outcome is left without a word).

## Controls

- **K0** (rscr = 0 reproduces): (a) plain Cassini 6.063 / 6.601 x Park's ceiling, rel <= 1e-9 against cq1.json;
  (b) CW1's pipeline block replayed in its own random-number order (master 1e6, both footings' model medians, K6, the
  six forms x 4 realisations x 2 footings), with PQ's injection taken through TWR1's screen at r_s = 0: every PQ
  realisation equals cw1.json's to 1e-12, mean 1.1494 / 1.2081 (S4's 1.149 / 1.208).
- **K1**: x_s,min at Park's line equals cq1.json's 0.732825 / 0.841395, rel <= 1e-9.
- **K2**: a planted all-Newtonian screen (r_s = infinity through TWR1's step) in place of CW1's N form gives every N
  realisation of cw1.json to 1e-12, mean 1.0019 / 1.0100 (S4's N 1.002 / 1.010). On the grid populations the same
  planted screen is printed (expected near 1.00).
- **KG** (the step is the solver's own): for rscr in {0.3, 0.73, 2.0} the patched solver's a[:, 0] equals the unpatched
  one at every node x >= rscr and is 0 at x < rscr (exact, rel <= 1e-12).
- **KP**: the patched make_population returns every original key bit-identical to the unpatched one (seed 7, N 200,000).
- **KR**: peak RSS < 2 GB.
- **MUTATE** (`--mutate`, outputs `twr1_MUTATE.*`): the screen with the inequality reversed (F zeroed at x > rscr; a
  pair screened iff r_3D > r_s), in the solver and the pipeline alike. It must fail K1 or K2; exit 1 by design.

## Lean

`TWR1.lean`: integer-scaled window ends (exponent and mantissa x 1000), the band edges and pooled gammas (x 10^4) and
the G6 cells; the words re-derived by `decide`. Exit 0. `TWR1_MUTATE.lean`: one word flipped; must exit 1.

## Run

`OMP_NUM_THREADS=1 nice -n 15 python3 -I -B twr1.py [--mutate]`, single thread, preemptible (SIGTERM writes
`twr1_ckpt.json` and exits 143; a rerun resumes the grid). Outputs `twr1.out` / `twr1.json`. Minutes, < 2 GB.

## Stated before any number

- This is a STATIC, weak-field kill test of the screen as CQ1 built it. No relativistic action producing it is built
  here (G0, G4, G5, G8, G9, G14 are not graded for it), and a tidal-keyed screen (second derivatives of the Newtonian
  potential in the action) has open health questions. A window here would make it a candidate for those lanes, no more.
- The pooled estimator is not monotone in the screen: CW1's fixed widths E55 / HALF gave 1.214 / 1.219 above plain
  QUMOND's 1.149 (canonical) though their per-pair boosts are below plain at every separation. So no expectation on
  G2's side of the band is written here.
- RESULT.md leads with the words, then the window and the pooled gamma at its ends and centre beside the band and G15's
  reading, then G6's two cells, then the ledger for this screen row by row against form B (G1, G2, G3, G6, G10a, G12,
  G16), then what would have to be true for it to become a candidate.
