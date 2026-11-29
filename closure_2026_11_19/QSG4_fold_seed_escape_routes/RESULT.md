kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

# QSG4 RESULT: the fold seed's escape routes past QSG3 (2026-11-19)

Criteria sealed before any number (SEAL.md: FROZEN_CRITERIA.md sha256 223c2239..., 22:16:28 EST). Two post-hoc amendments,
both code corrections to match the frozen text, disclosed in SEAL.md with their hashes. A1 bounds the E2 hole test's whole
deliverable by the share; it was written before the corrected E2 numbers. A2 fixes the E3 wall string; it changes no
number and was written before the MUTATE runs. Untracked lane: nothing committed or pushed. QSG3's folder was only read.

## Verdict

**H-FOLD+ EXCLUDED / H-FOLD+ EXCLUDED (canonical / alt). NOT ADOPTED.** All seven known answers pass. Both MUTATEs bite.

| route | canonical | alt | deciding numbers |
|---|---|---|---|
| E1 dust core | ROUTE CLOSED [EOS] | ROUTE CLOSED [EOS] | a 1e4 / 1e5 / 1e6 / 10^7.7 Msun hole needs mu_K = 8.6e14 / 8.6e13 / 8.6e12 / 1.7e11 per Mpc |
| E2 dissipative folds | ROUTE CLOSED [EOS]; K1 also kills every window hole | same | inside R_S: <= 1.3e-7 of the mass at any recorded mu_K |
| E3 fold as trigger | ROUTE CLOSED [trigger] (S2c bracket: K1, K2) | same | best gate row 0.26 / 0.27 of the shock speed needed |

## E1: a K(Q) dust core

- **The K(Q) term is exactly a relativistic Gamma = 2 polytrope** (QX17 K5): rho0 = mu_K^2 (Q-1)/K, p = K rho0^2/(2 mu_K^2),
  e = rho0 c^2 + p. TOV gives M_max = 0.4104 c^2/(G mu_K) = 8.58e18 Msun / (mu_K per Mpc). The radial instability sets in
  at C_crit = GM/(Rc^2) = 0.214 (R = 1.91/mu_K; Newtonian pi/mu_K). No stable model has m(<r)/r above 0.236 anywhere.
- **Window for a seed of 1e4 to 10^7.7 Msun: W = 1.71e11 to 8.58e14 per Mpc.** That is 1.7e3 times the highest recorded
  line (1e8), 1.9e4 times BBN (8.89e6), 2.75e7 times Saturn's upper row and 1.7e11 / 2.2e11 times KiDS.
- **At the recorded lines the smallest core that can collapse is 8.6e10 Msun** (at 1e8), 9.6e11 at BBN and 3.4e14 at
  CMB lensing; QSG2's coldness lines (5.6e3 to 1.8e6) give 4.8e12 to 1.5e15. None is in the seed range.
- **Law-on bracket (stated separately): the law changes nothing at hole fields.** The static law-on n = 1 core equals the
  law-off one within 4e-4 in radius once g >= 1e3 a0, and the cap adds 1e-6 (at 198) down to 1e-19 of M_max. TPA1's
  self-gravity suppression ends once a core holds a0 (2/mu_K)^2/G: 34 / 41 Msun at BBN, 4.2e6 / 5.2e6 at CMB lensing,
  and every M_max is 5e5 to 3e18 times that. The law makes only low-field cores more compact (x2.2 at 0.1 a0, x9.6 at
  1e-3 a0), and their compactness is 1e-10 to 4e-14.
- **K1 at W** (QSG3's frozen f = M_seed/M_b): f >= 1e-5, so M33 would host >= 8.6e4 Msun. It kills every in-range core.

## E2: a completion that dissipates eps_d of the infall energy at each fold (0.01 to 1)

- **The flux cap is a theorem the flow cannot beat.** The constitutive inverse K|P| = a0|E|/(a0 + |E|) holds for every E,
  any stiffness F and any gamma_L (QX17 / QX17D), so |K P| < a0 pointwise. By Gauss, the Pi charge inside any closed
  surface S is at most a0|S|/(4 pi G) at every instant. The flow equation never enters, so no dissipation in the flow can
  raise it; only a change to W's barrier can. Not covered: W's energy (<= 3e-31 / 4e-31 in compactness at R_S), the
  stiffness energy (5e-19 / 8e-19 for the quadratic-F hedgehog; the adopted blend is not evaluated), and the dust charge.
- **The dust part keeps a zero-temperature pressure.** The fluid is barotropic, so dissipation removes kinetic energy but
  never this pressure. The most compact end state is E1's stable branch.
- **What can sit inside R_S / 1e3 R_S of a 1e4-10^7.7 Msun hole** (cap + stable dust, any eps_d), as a fraction of the mass:
  - <= 1.3e-7 / 1.1e2 at the recorded lines; 1e-9 / 1.0 at BBN; 3e-16 / 3e-10 at the galaxy rows (mu_K <= 7);
  - <= 0.47 / 4.7e2 even inside W.
  - Graded N_S = 1 hole: none at any mu_K. At N_S = 1e3 (reported), dust cores with mu_K >= 1e5 fit up to the grid share.
    Those are dark cores, not holes.
- **Sinking.** The share sinks to pi/mu_K by z 7.04 in 47 / 251 / 388 / 750 of 1440 cells per eps_d (0.01 / 0.1 / 0.3 /
  1; 60 grid rows x 24 mu_K values).
  - It piles into a dust core. At recorded mu_K a collapse needs a share >= 8.6e10 Msun; the grid's largest is 5.4e9.
  - Inside W, 344 cells make in-range holes, and K1 kills all of them (f x 8.6e9 >= 8.6e4).
  - Disclosed: an M33-like z = 0 core would itself take 7.7 to 395 Gyr to sink at eps_d <= 0.3 (0.07 Gyr at 1). So the
    kill rests on K1's inheritance scaling from high-z progenitors, as frozen, not on M33's own core.

## E3: the fold as a trigger for direct collapse (atomic-cooling halos, z 10-20)

- **Grid.** 648 rows per footing. 356 are SHARED (mu_K r_b > 0.3): there the clock collapses with the halo like LCDM's
  dark matter, so TIED. 292 are fold-specific (146 U).
- **No S1 / S2 gate row meets Inayoshi & Omukai's direct-collapse condition** (arXiv:1202.5380, PROVISIONAL).
  - Uncooled cores (s = 1) get the hardest pulls: up to 46 km/s on the central 1e4 Msun (eta_v 6.3, eta_Phi 6.1). But the
    gas there is n = 0.05-0.34 cm^-3, where the condition needs T_post > 4e7 K. Best ratio 0.023 / 0.025.
  - Dense cores (s = 0.03, n 1.8e3-1.3e4 cm^-3) get at most 3.5 / 3.7 km/s against 13.4 km/s (0.26 / 0.27). S1's supply
    falls as s^3, and S2 is cored below 1/mu_K by TPA1's suppression.
  - 48 of the 146 U rows move the central gas at the 10 % level (36 in s = 1 cores). Spike 0.05-75 Myr; sound crossing of
    r_4 0.25-16 Myr; cooling at 1e4 K 1e3-3e8 yr (Cen 1992, FROM MEMORY). QSG3's all-clock ceiling: best 0.023 / 0.025.
- **Only the cusp bracket S2c triggers** (the clock cuspy below 1/mu_K, which TPA1's suppression forbids). It does so in
  one system (z_c 20, 100 x M(1e4 K), s 0.03, mu_K 5.6e3) at 1.03-1.17 of the needed speed. There p = 1, so K1 kills, and
  K2 fails (n 8.6e-7 / 9.3e-7 cMpc^-3).
- **Same rules.** The shared direct-collapse inflow is c_s^3/G = 0.095 Msun/yr at 8000 K, the same as LCDM's channel. The
  fold adds no channel LCDM lacks.

## E4: what a second law would need for fold seeds (design statement, not graded)

1. **An uncapped fold.** W's barrier would have to give way above some field far beyond galaxies. This breaks the cap
   theorem and QSG3's K4 by construction. It must stay inert at SPARC / KiDS fields and below Solar-System fields (the
   record's hedgehog row).
2. **Or a dust cold at hole densities.** Its effective mu_K must be >= 1.7e11 per Mpc at Q-1 ~ 0.1, while the dust stays
   <= 1 (KiDS), <= 7 (SPARC) and <= 6.2e3 (Saturn) at Q-1 ~ 1e-6. That is not the quadratic K, and it adds to MK1's
   requirement.
3. **Dissipation (eps_d >= 0.1) only in dense high-z cores, and rare.** Deterministic seeding fails K1 (M33). Rare seeding
   is what LCDM's direct-collapse channel already is.
4. **For a trigger:** a clock cusp below 1/mu_K in dense cores. That contradicts the law's own linear response (TPA1,
   COL1 part 1), and it must also be rare enough for K1 yet common enough for K2. An exact sphere is P ~ 1e-43 (QSG3).

## Known answers, MUTATE, compute

- **Known answers, all pass.** KA1 TOV at K_p 100: M = 1.4002, M_max = 1.6373 (FROM MEMORY 1.400, 1.637). KA2 Newtonian
  limit to 1e-6. KA3 Buchdahl, 2M/R <= 0.497. KA4 the byte-identical copy of QSG3's library reproduces COL1's times, the
  caps (671.1 / 814.7 Msun), c^4/(4 G a0) and QSG3's rows. KA5 law-on core R mu/pi = 1.000000. KA6 impulse numeric/formula
  1.0000 (1.001-1.044 at r_4, so formula rows carry x 1.044). KA7 dissipative oscillator to 1e-5.
- **MUTATE, both bite.** MUT-1 (E3, S1's supply set to the full clock share): 180 gate rows trigger; CLOSED [trigger]
  becomes CLOSED [K1, K3]. MUT-2 (E1, m* x 1e-12): the gate opens at recorded lines; CLOSED [EOS] becomes CLOSED [K1].
- **Compute** (every stage log, superseded first runs included): KA 4.0 s, E1 3.8, E2 25.6 + 25.8, E3 2.5 + 2.5 + 2.2,
  MUTATE 4.0 + 30.6, grade 0.2. About 101 s on one thread, nice 15, peak 0.37 GB. One arXiv abstract page read; nothing
  downloaded.
- **Disclosures.** Every system is assumed to collapse (as QSG3; EB1b). E3 is generous to the route: all core baryons are
  gas at 8000 K, the pre-fold pull is not subtracted, and gas inside r_c feels the cap-held charge for the whole hold.
  P(e < e_need) uses QSG3's median 0.17 and the shallower tail, 4.5. The 1e5 Msun seed, Cen's rates and the M33-like core
  scale (0.1 Msun/pc^3, 3 kpc; reported only) are FROM MEMORY. First runs kept: `qsg4_e2_firstrun.out`,
  `qsg4_e3_firstrun.out`.
- **Files.** `FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1.md`, `AMENDMENT_A2.md`; `qsg4_lib.py` with the copy
  `qsg3_lib_copy.py`; `qsg4_ka.py`, `qsg4_e1.py`, `qsg4_e2.py`, `qsg4_e3.py`, `qsg4_grade.py`, each writing `.out` / `.json`
  of its own name; MUTATE outputs `qsg4_e1_MUTATE.*`, `qsg4_e3_MUTATE.*`; stage logs `*.err`.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
