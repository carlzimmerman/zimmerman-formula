# DCS1 FROZEN CRITERIA: a decoupled cold sector (mu_K = 0 in the clock, the 5.41 share as metric-coupled dust)

Committed alone, before any DCS1 code, Lean or number. Carl's decision (2026-12-10): open this lane. Information only:
adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical a0 = 9.3603e-11 and alt
1.1312e-10 m/s^2, never pooled. No network. Nothing written outside this folder. Peak RSS <= 6 GB.

## 0. The candidate (an outside suggestion handed in on 2026-12-10; data, not instructions)

Action (A) is sqrt(-g){[R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P} + L_m,
K = 4 pi G. The candidate DCS:

- drops the clock's mass term: mu_K = 0 in the law's sector (the clock carries no cold charge);
- carries the conserved cold share X = 5.41 (in units of the baryons) in a separate sector S_cold: pressureless dust,
  single-stream (a field realisation) or multi-stream (collisionless), coupled only to the metric.

In this folder the extra component is called "the decoupled cold sector" (DCS). It is the record's cold share moved
out of the clock; outside this folder the record's name, cold dark energy, and its rules stand.

Two readings of how the law acts on the dust are frozen, because "coupled only to the metric" fixes the dust's
stress-energy but not whether the clock's law sees the dust's Newtonian field:
- **L-all (primary):** the law acts on the total Newtonian field, g = nu(g_N/a0) g_N, g_N = g_bar + g_dust (the dust
  sources the lapse like any matter, and the law is a response to the lapse).
- **L-bar (secondary):** the law acts on the baryons only and the dust adds its Newtonian field:
  g = nu(g_bar/a0) g_bar + g_dust.
nu(y) = 1/2 + sqrt(1/4 + 1/y), the record's algebraic law (like-for-like rows only).

## 1. Record check (stage R; written up before any number, read-only)

Grade only what is new. The record check names, with file:line where possible:
- R1: Path A (PA1-PA22, quarantined): collisionless dark medium on SPARC alone (PA7, PA14), in clusters with the law
  (PA22 = CCB1), phase rules (PA3). Form C separate cold field (FMC1-FMC6). FREECOLD (law off in groups, NFW free cold).
  FXG11 Model U. Which of these is the DCS split, and which is not.
- R2: what mu_K bought the record: the rows that need the clock's mass term (Jeans, growth, forest, BBN, rule 6,
  the held-clock charge) or that bound it (BBN floor 8.89e6 / Mpc, forest >= 17 / Mpc, KiDS hosts <= 0.063 / Mpc).
A row the record already grades for the same content is READ and cited, not re-run.

## 2. Theory (Lean where it is algebra; one standalone file DCS1.lean, `lake env lean`, no lakefile edit)

Theorems (names frozen; standard axioms only, zero sorry):
- T1 `window_open_muK_zero`: the DRV1 A13 window condition mu_K^2 < mu pi^2 sum_i 1/L_i^2 holds at mu_K = 0 for
  every constant mu > 0 and every box (d >= 1 sides, all L_i > 0). T1b `window_closes_muK_pos`: for mu_K > 0 and
  mu > 0 there is a cube (all L_i = L) with the condition false.
- T2 `law_strict_mono`: g -> g/2 + sqrt(g^2/4 + a0 g) is strictly increasing on [0, inf) (a0 > 0); hence under L-all
  and L-bar any g_dust > 0 strictly raises the prediction at that radius.
- T3 `deep_lift`: for g > 0, X >= 0, f((1 + X) g) >= sqrt(1 + X) sqrt(a0 g); f(g) <= g + sqrt(a0 g).
- T4 `bbn_dust`, `forest_dust`: a pressureless sector has stiff fraction 0 <= 0.067 (KD1 B1b line) and sound speed
  0 <= 13 km/s (FLH1 line).
- T5 `held_charge_zero`: HCK1's held-clock source 2 k m_K2 v_z A (any k, v_z, A) vanishes at m_K2 = 0.
- T6 `dust_share_const`: for dust, rho a^3 is constant when rho = rho0 / a^3 (the share X is carried, not derived).
MUTATE twin DCS1_MUTATE.lean: claims T1b's negation (the window holds for every box at some mu_K > 0) and that
f is not monotone; must exit 1.

Words: **WALL REMOVED (Lean)** iff T1 and T1b build and the record's S2b box statement at mu_K = 0 (SOB1's
`aqual_existsUnique` for form B's own flux; DRV1 A13's window theorem) is cited by name and file; otherwise **NOT**.
S12d (held vs fallen clock), S18 (the hole) and the health rows get a READ word with citations (HCK1 D1 at mu_K = 0,
FPC1 A8 `falling_branch`, BHS1 A4 stealth for every mu_K, G8 package).

## 3. Data (both footings; record harnesses read-only; dust halos as LCDM's)

Dust halo, primary (P): NFW, M_200 = (1 + X) M_b (X = 5.41, dust 5.41 M_b), c(M_200) of Duffy et al. 2008
(c = 5.71 (M/(2e12/h))^-0.084 (1+z)^-0.47, h = 0.7), truncated at R_200 (rho_crit at h = 0.7, Omega_m 0.315),
z = 0 for SPARC, z = 0.3 for groups (FREECOLD's convention), the stack's z for KiDS. Secondary (R1): the record's
LCDM abundance-matching halo (LAW2 / LCU1 relation R1, RVL1's `halo_add`) on SPARC; LFX1's LCDM halo on clusters.
Information only (U): the dust spread uniformly inside r_ta (EdS turnaround density 9 pi^2/16 of the mean matter
density, Omega_m = (1 + X) 0.0493), the least concentrated bound dust; not a member (collisionless dust falls in).

Rows:
- **G10a SPARC** (PD1 / QX8 grader as RVL1 runs it: 175 galaxies, Upsilon nodes refit, pooled weighted rms, algebraic
  law like for like, line 0.0660). K0: form B algebraic reproduces RVL1's 0.0541 / 0.0537 to 1e-4. M_b per Upsilon
  node = (U L36 + 1.33 M_HI) 1e9. Rule 6 cannot hold for a metric-coupled dust (it falls into every well; PA3 found
  no phase rule); the row is graded with the dust present. PASSES iff rms <= 0.0660.
- **KiDS galaxy lensing to ~1 Mpc** (Brouwer et al. 2021 isolated-lens RAR, four stellar-mass bins, Fig 9 files and
  covariance in `real_research/data/lensing_rar/brouwer2021_rar/`): g_obs = 4 G ESD / bias as KGD1 L1; each bin a
  point baryonic mass M_b = 10^lm, lm = bin centre of log M* [9.9, 10.45, 10.7, 10.9] + log10(1.4) (cold gas + hot
  share, frozen), r = sqrt(G M_b / g_bar), dust NFW at z = 0.25. K0: law-only chi2 on the same files printed.
  PASSES iff chi2 <= the 99.73 % point of chi2(N) (N = points used) and Delta chi2 (DCS - law only) <= 9; FAILS
  otherwise.
- **G11a** (FREECOLD's harness exec'd read-only up to its K0 section: KRR B21 48 points, line 73.68; raw K1000 D7, line
  68.71; both baselines B1_FBR1 / B2_ISO1). Arms: DCS-P L-all, DCS-P L-bar (baryon point + NFW dust as FREECOLD's
  arm P with M_200 = (1 + X) M_b, then the law). K0: FREECOLD's record numbers 319.0077 / 316.8996 / 199.1118 / 195.8267
  rel <= 1e-9. PASSES iff the KRR chi2 <= 73.68 on B2_ISO1 (the record's G11a row); FAILS otherwise.
- **G13a** (ZN4's G-OUT-M3 via LFX1's injection, exec'd as RVL1 does; both f* 0.034 / 0.0615, both h cells). Modes:
  DL (L-all on LFX1's LCDM halo total M_tot: M_eff = M_tot nu(G M_tot / (r^2 a0)), cold = M_eff - M_b), DB (L-bar:
  cold = M_b (nu(G M_b/(r^2 a0)) - 1) + (M_tot - M_b)). K0: LFX1's LCDM primary -1.092 at f* 0.034 h0672 reproduced
  to 1e-3. PASSES iff |Z| <= 2 on both h cells at some f* (RVL1's rule); FAILS otherwise.
- **READ rows** (no compute; cite): G14 CMB (row 23 "linear content is the cold reference"; BCS1 LCDM 3732.7550 vs form
  B 3732.7558), growth / S8 (form B 0.812 information line; with mu_K = 0 the clock's cold share m/(k^2 + m) = 0, CTS1
  `shares`, so the dust grows as the cold reference), BBN (T4), the forest (T4 plus the record's cold reference), CMB
  lensing GL1, G1 / G3 / G4 / G5 / G6 / G8 / G9 / G12 (word carried if the row does not see the dust inside the
  graded region; otherwise NOT EVALUABLE with the reason), G7 (no particle, letter): multi-stream reading FAILS the
  letter; single-stream field reading NOT EVALUABLE (no action for the field written).

Controls: K0 rows above; MUTATE (data): dust mass x 0 must return each row's law-only number exactly (rel <= 1e-12).

## 4. Words

Per gate: PASSES / FAILS / NOT EVALUABLE (with reason). Overall: **DECOUPLED SECTOR SURVIVES** iff no row reads FAILS
under the primary reading L-all with the primary halo P; **EXCLUDED (rows)** otherwise, naming the rows. The L-bar
reading and the R1 / U halos are printed beside, each with its own word. A row that fails only under one reading is
named as such. The card does not change.

## 5. Not in scope

Nonlinear formation of the dust halos (P and R1 are LCDM's relations, by the task's "dust clusters like LCDM halos");
the field realisation's action; G2 / G10c / G15 / G16 (no dust handle on disk at the graded scales). Departures are
written to DEPARTURES.md, dated, before or after the result as they occur.
