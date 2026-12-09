# WEB1 frozen criteria: does the law's nonlinear superposition in the real environment move G11a and G13a?

2026-12-09. Committed alone, before any script or number of this lane. kappa = 1/2 and 5.41 FITTED. Footings
(canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. The law is nu = 1/2 + sqrt(1/4 + 1/y). Cold dark energy
is a gravitating field component, never a particle. **Adopts nothing; changes no gate word.** No network; no raw data
committed.

## 0. The question, and what the record already does

Idea (lane brief): in QUMOND the phantom density is a nonlinear function of the TOTAL Newtonian field, so a lens inside
the cosmic web is not "isolated phantom + linear neighbour term". G11a and G13a may be built with that linear shortcut.

How the record builds the environment term (read before this file was written):

- **G11a** (FBR1 AMENDMENT A2 harness = KRR1 `krr1.py` with rule 6's layout, variant c, P9, CENTRAL corner;
  `closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.py`):
  - base: each lens's own isolated rule-6 halo, M3(r) = M_b (1 + C(r / r_M)), stacked over the bin's mass histogram;
  - a1: SLS1's measured excess neighbour counts (`sls1_nb.npz`, ex230; real minus background, so signed), per B21 bin,
    in projected annuli and mass bins. Neighbours OUTSIDE the lens's r_ta each carry their own isolated rule-6 halo;
    neighbours INSIDE r_ta carry their baryons only (A2's counted-once fix). Each is projected about the lens and
    **added linearly** (`nb_esd`);
  - host term c_F 0.013 x an offset halo of 3 M_gal; a2 (two-halo, linear EH x Tinker bias) is a favourable-corner
    option only.
  - So the record's G11a neighbour term is a linear sum of isolated halos. Under rule 6 the law acts only inside each
    slow system's R_3 (R_set 51-105 kpc on this harness, EFG1); beyond R_3 the cold component is the reference layout
    (cold dust), which gravitates through the linear Poisson equation.
- **G13a** (ZN4's grader = ZN1/ZN3 text, X30's clusters): gas + stars + cold mass f_c M200 m(r / R200) with M200 from the
  fair share inside R200 and the shape from the zooms. No neighbour, two-halo or law term exists in the graded model;
  the cold component is dust on the hot branch. Clusters are treated as isolated spheres.
- **Prior lanes on the same mechanism:** NFS1 (11-19; form A's AQUAL equation, discrete neighbours, s_stack -0.20: the
  joint solution sits at the total-field bracket, below the linear sum); EFG1 (12-08; QUMOND's EFE from a uniform
  ambient field: Reading 1 rule 6 does not move, Reading 2 the law alone trades G1M for G3M). WEB1 is new in one way:
  the field each body sees is the joint field of the measured neighbours (discrete, signed, 3-D), solved by QUMOND, and
  graded through the gate's own grader.

## 1. Readings

- **Reading 1 (GRADED, form B as adopted).** The law acts inside the lens's R_set (rule 6). Nonlinear reading: inside
  R_set the law acts on the TOTAL baryon field (lens + excess neighbours there), not on the lens alone.
  - delta M = M_joint(< R_set) - [M_lens-law(< R_set) + neighbour baryons(< R_set)], the lens-centred flux mass on a
    grid (section 2), averaged over mocks.
  - Two frozen charge brackets: (A) **added**, delta M as an extra point mass at the lens; (C) **conserved**, delta M
    added inside R_set and the same mass removed from the reference layout's cold part between R_set and r_ta (rule 6's
    budget, as EFG1's conserve branch). Both graded; the word takes the larger move.
  - Neighbour placement bracket: ALL of the bin's projected excess at SC < R_set placed inside the 3-D ball R_set
    (isotropic, uniform in volume), the maximal case.
- **Reading 2 (INFORMATION, the law to every radius, KRR1 form A, EFG1's Reading 2).** QUMOND on the joint field of the
  lens and the deprojected measured neighbours out to 3 Mpc, against the linear sum of the same bodies' isolated QUMOND
  fields on the same grid. Not form B; sets no word on the gate.
- **G13a.** The graded model holds no law term and no environment term (section 0). Frozen expectation: the nonlinearity
  cannot enter it; the word is set by identity, checked numerically by K2 on a cluster mock. A law-alone cluster model
  is not on record and is NOT GRADED here.

## 2. Solver, grid, boundary conditions

- **Reuse:** NFS1's `nfs1_core.py` Box (periodic FFT cube, Gaussian bodies, source mean removed = "the law acts on the
  departure from the mean", lens-centred flux mass from k-space shell sums, isotropic-LOS projection `delta_sigma`),
  read-only. The QUMOND step is the first line of NFS1's solver: g = PL[nu(|g_N + e|) (g_N + e)], rho_eff = -div g /
  (4 pi G) (one pass, no iteration). Nothing new beyond that line and the driver.
- **External field (Carl's actual-field reading, 2026-11-12):** a uniform Newtonian field e added to g_N before nu.
  Primary e_N = 0.000160 (canonical) / 0.000110 (alt) in a0 units (the Milky Way's value, solution of
  nu(e_N) e_N = 1.191e-12 / a0); bracket e_N = 0. The environment reading for other galaxies is not decided on record;
  this lane uses the Milky-Way value as a proxy and says so.
- **Reading 2 grid:** L 12 Mpc, N 256 (h 46.9 kpc), sigma = max(1.5 h, 15 kpc). Convergence runs: N 192 (L 12) and
  L 16 / N 320, on bins 2 and 4, canonical, primary e, the same seeds. Line: |Delta logA| <= 0.02 dex at G1M and G3M.
- **Reading 1 grid:** L 1.5 Mpc, N 256 (h 5.9 kpc), sigma 15 kpc. Convergence: N 192. Same line, on delta M / M_lens-law
  (R_set): |Delta| <= 0.02.
- **Linear reference on the grid:** each body's lone QUMOND field (same e), translated by its phase in k (NFS1's
  lone-template route), summed with the body's sign. So joint minus linear isolates the nonlinear cross term.
- **Graded model:** record vector (harness, CENTRAL) + [DeltaSigma_joint - DeltaSigma_linear](R) per bin, interpolated
  to the grader's radii, mean over mocks. With the difference set to 0 the record is reproduced exactly (K0).

## 3. Mock environments (from committed catalogues; no network)

- Lenses: B21's four G11a bins (`lr_lenses.npz`, KRR1's BINS); each mock draws one lens mass from the bin's M_gal
  histogram with the CENTRAL shifts (d_all 0.095, early-type d_imf 0.15), as the harness stacks.
- Neighbours: the harness's own NCNT per bin (SLS1 ex230, the bin's mass-group weights; masses MJ x 10^(d_all + d_imf / 2)).
  Reading 2: aggregated into NFS1's 12 annuli (0.02-3 Mpc), deprojected with NFS1's frozen isotropic shell matrix, drawn
  as signed Poisson bodies (NFS1's `draw`), nothing beyond 3 Mpc. Signed bodies are the mean-removed field: a negative
  body is a missing galaxy relative to the mean, as a1's negative counts are.
- Mocks: K = 12 per (bin, footing, e) for Reading 2; K = 12 per (bin, footing) for Reading 1 at primary e and 4 at e 0.
  If the measured cost per mock makes K = 12 exceed 8 h of wall time, K = 6 everywhere (stated in the result).
- G13a K2 mock: a 10^14.3 M_sun baryon cluster (M3-like gas + stars) with 20 bodies of 10^11-10^13 M_sun drawn uniformly
  within 3 Mpc.

## 4. Controls (any failure -> the word is NOT EVALUABLE for that reading)

- **K0:** difference 0 reproduces the record exactly: Reading 1 chi^2 319.0077 / 316.8996 (FBR1 A2 R6cX), Reading 2
  1958.1096 / 2296.7817 (KRR1 A), rel <= 1e-9.
- **K1:** one isolated lens (log M_b 10.7) on each grid against the analytic QUMOND flux mass (law with the Gaussian's
  enclosed fraction; with e > 0, EFG1's exact 1-D route `efg1_core.Meff`): max |ratio - 1| <= 0.03 over 0.3-2.7 Mpc
  (Reading 2 grid) / 0.03-0.2 Mpc (Reading 1 grid).
- **K2:** nu = 1 (Newton): joint minus linear <= 1e-8 of the joint flux mass at every radius, on a G11a mock and on the
  G13a cluster mock (exact superposition).
- **MUTATE:** a0 x 10 on a bin-2 canonical mock set: the nonlinear difference at G1M or G3M must change by >= 0.02 dex
  (the test can see the mechanism), else NOT EVALUABLE.
- Lean: the word arithmetic certified (main exit 0, mutant exit 1); it certifies bookkeeping only.

## 5. Words (per reading, per footing)

The record's grader: a group passes if |A - 1| <= 2 sigma; the row passes if every group passes and p >= 0.01.
- **NONLINEARITY CLOSES G11a**: the record row fails, the row with the difference passes.
- **NONLINEARITY MOVES G11a**: some group's logA moves by >= 0.02 dex (KRR1's MU1 line) but the row still fails;
  the direction is stated per group (toward or away from the data).
- **NONLINEARITY DOES NOT MOVE G11a**: no group moves by >= 0.02 dex.
- **G13a**: DOES NOT MOVE if the graded model has no term the law acts on and K2 passes; otherwise NOT EVALUABLE.
- Reading 1 sets the lane's graded word on G11a; Reading 2 is information. A non-converged reading is NOT EVALUABLE.

## 6. Compute and hygiene

Preemptible background driver: one checkpoint per mock (JSON), SIGTERM saves and exits, resume skips done work; nice 15;
disk watchdog pauses below 15 GB free; threads capped; memory < 12 GB. No raw data committed; no home paths, user names
or mail addresses in any file; explicit-path commits; replay push onto origin/main.
