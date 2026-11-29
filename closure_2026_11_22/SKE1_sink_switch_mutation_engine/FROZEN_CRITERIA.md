# SKE1 FROZEN CRITERIA: a mutation engine over the held-state dynamics (switch rule x sink law x amplitude)

Written 2026-11-22 before any SKE1 number. Scratch lane, untracked (commit freeze until Gaia DR4). Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## 1. Question

The record's last lanes (STP1, DSW1, SHK1, 2026-11-22) end at one point: the switched (held) charge needs an energy
sink to stand, and no conservative local action supplies it. NED2-NED5 searched static keys and the survivor did not
form. SKE1 searches DYNAMICS instead: which pair (switch rule, sink law), built only from quantities the record already
has and with no fitted constant beyond one dimensionless amplitude A, makes the record's own shell infall FORM the
law's halo in every mass cell on both footings, with the SAME A everywhere?

Observation from STP1's friction control (stp1_shells_A3_pc.out, read before this sheet): residual unswitched dust
inside x_k (1.1-3.0 M_b) acts on the held charge like extra baryons, so the held charge builds a law halo around it;
giants over-fill (D_k to 1.86), the 9.4 cells sit at 0.88-0.93. So the switch rule is mutated together with the sink.

## 2. Forward model

`ske1_shells.py` = copy-and-modify of STP1's `stp1_shells_A3.py` (STP1 untouched). Units G = a0 = M_b = 1; Plummer
baryons b 0.3; centre reflection RC 0.05; fixed central charge 0.05; eps = 1 self-similar cycloids from turnaround;
supply X_s, x_ta, x_k from RRG1's `rrg1_budget.json` rows (z 0, per footing, k, log M_b); ETA 0.01; held push = exact
derivative of E_W (unchanged). The sink acts on HELD shells only (dust untouched, so the cosmic background and first
infall are untouched) as an exact exponential operator v -> v exp(-Gamma dt/2) before and after each kick-drift-kick;
the loss is 1/2 dq (v_before^2 - v_after^2), included in the energy check.

## 3. Grammar

Switch rules W (per-element memory = the centre-passage count, as in STP1):
- `apo`: held at the first apocentre after the k-th centre passage (the record's rule).
- `peri`: held at the k-th centre passage.
- `front`: `apo`, plus every dust shell with >= 1 centre passage that lies inside R_h(t) = max radius of held shells
  switches at once (space-field memory; DSW1 NG-E says an energy-conserving version needs the held phase to be the lower
  vacuum, so this rule carries that flag).

k in {2, 3}.

Sinks F (a = -Gamma v on held shells; g_tot = gravity magnitude at the shell, g_N = M_b(r)/r^2, Om = sqrt(g_tot/r),
v_c = sqrt(g_tot r), v_reg = sqrt(v^2 + (0.1 v_c)^2)):

| id | Gamma | reading |
|---|---|---|
| F0 | 0 | no sink (control) |
| F1 | A Om | drag at the local orbital rate |
| F2 | A a0 / v_reg | deceleration of size a0 |
| F3 | A g_tot / v_reg | deceleration of size the local field |
| F4 | A sqrt(g_N a0) / v_reg | deceleration of size the deep-MOND field |
| F5 | A \|v\| / r | quadratic drag |
| F6 | A H(t) | Hubble-rate drag (flat background H0 67.4, Omega_m 0.315, borrowed and disclosed; tau = 13.8 Gyr t/t0) |
| F7 | A sqrt(4 pi G rho_held) | held free-fall rate (rho_held from +-5 held neighbours) |
| F8 | A Om (1 - g_N/g_tot) | orbital-rate drag gated by the non-baryonic share of gravity |
| F9 | A Om exp(-Om (t - t_sw)) | a burst after the switch that dies in about one orbit |
| F10 | A sqrt(4 pi G rho_b) | baryon free-fall rate (Plummer) |

Screening amplitudes A in {0.1, 0.3, 1, 3, 10}.

## 4. Cells and resolution

- Screening: canonical, log M_b 9.4 and 10.9, N_sh 200.
- Full: both footings, log M_b {9.0, 9.4, 10.45, 10.9, 11.2}, N_sh 200.
- Confirmation: the full cells at N_sh 500 (N_sh 500 governs any disagreement).

## 5. Per-cell gates (a cell FORMS only if all four hold)

- G-STOP: f_osc <= 0.05 and the D_k samples over the last 10 % of time have sd <= 0.05 x mean (STP1's definition).
- G-HOLD: 0.794 <= D_k <= 1.26 (STP1's band).
- G-LAY: rms over r_j = x_k {0.25, 0.35, 0.5, 0.7, 0.85, 1.0} of log10(Q_enc(<r_j) / Q_law(r_j)) <= 0.10 dex, Q_enc = all
  charge (held + dust + central), Q_law from the baryons alone.
- G-HEALTH: energy drift <= 1e-2 and clip fraction <= 1e-2.

Violation score (for ranking and refinement only, never a word): per cell, max(0, f_osc/0.05 - 1) (f_osc NaN -> 5) +
max(0, sd/(0.05 mean) - 1) + dex distance of D_k outside the band / 0.05 + max(0, lay/0.10 - 1) + 10 if G-HEALTH fails;
V = sum over cells.

## 6. Stages

- S1: every (W, k, F, A): 3 x 2 x 10 x 5 = 300 arms + 6 F0 controls, on the two screening cells.
- S2: each (W, k, F) whose best A FORMS both screening cells or has V <= 1.0 is refined at A x 3^(-1/2) and A x 3^(1/2)
  around its best grid A (screening cells); every A that FORMS both screening cells goes to the full cells.
- S3: every (W, k, F, A) that FORMS all full cells on both footings at N_sh 200 goes to N_sh 500 with twins M1-M3.

## 7. Words

- Per candidate and footing: FORMS (all cells), PARTIAL (some), FAILS (none).
- Engine word **FOUND (CANDIDATE)**: at least one (W, k, F, A) FORMS all full cells on both footings at N_sh 500 with the
  same A, and twins M1 (A -> -A) and M2 (sink off, same W and k) both fail to FORM. Tag NATURAL if one of {1/4, 1/2, 1, 2,
  4, pi, 2 pi, 1/(2 pi)} lies inside the contiguous range of grid A values that FORM (N_sh 200, full cells, both footings).
- **NOT FOUND**: none does.
- **LOW POWER** (added to either word): more than 25 % of the 60 non-control (W, k, F) families have an A that FORMS both
  screening cells. Then the harness cannot tell sinks apart, and only the switch rule is being tested.
- M3 (A x 100) is reported, not graded.

## 8. Known answers (before any word is read)

- KA1: W apo, F0, N_sh 500 on STP1's 16 KiDS cells reproduces STP1's A3 control D_k to <= 1e-6 (the copy is faithful).
- KA2: a constant-rate sink gamma = v_law(x_k)/x_k (STP1's positive control, now as the exponential operator), N_sh 500,
  16 KiDS cells: stops/holds words agree with STP1 pc in >= 14 of 16 cells and median |Delta D_k| <= 0.05.
- KA3: a held law profile at rest stays put for 20 dynamical times with every sink F1-F10 on at A = 10:
  max |r/r0 - 1| <= 1e-3 (velocity-odd sinks vanish at rest).
- Inherited and NOT fixed: STP1's KA-C (caustic ratios of the dust stage) fails. Every SKE1 word carries the tag
  HARNESS KA-C OPEN.
If KA1 or KA3 fails, the engine word is NOT EVALUABLE. If KA2 fails, it is reported and the words stand with that tag.

## 9. Limits declared now

Spherical, Newtonian order. Supply = RRG1's reference (LCDM-like retention, F_b 0.0909); RTN1 found the record's own
law-off infall delivers D_k <= 0.32, and CLA2/CLA3 found 3D clumpy assembly near 1 for giants and 25-35 % short for
dwarfs. No energy channel is derived: E_loss is reported as the bill (in M_b v_f^2, since v_f = 1 in these units).
`front` needs space-field memory. Forest, KiDS, early-universe and health-symbol rows are not run. Any FOUND is a
candidate for its own frozen lane, not a result.
