# KO3 AMENDMENTS

FROZEN_CRITERIA.md (sha256 34f9a58080..., origin ee5d242ed4) is never edited. Each amendment is dated and says what had
been seen. Kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## A1 (2026-12-07, POST HOC: written after KA-R7d failed, before any fit with the repaired columns and before WG was fitted with any column of this lane)

### What has been seen

- `ko3_columns_ko2.out` and `ko3_columns_graded_r1.out`: KA-R0 (pair counts) passes on both builds; KA-R1 passes (0.0e+00).
  Rung 1: 1,681 uniform + 3,072 graded delta nodes = 4,753.
- `ko3_layout_LCDM.out`: KA-R7a-c pass (example halos printed there).
- `ko3_plants_A_c.out`: every check passes, KA-N for layout A 0 of 300 outside (as RKB1).
- `logs/plants_LCDM.txt`: **KA-R7d FAILS**: the LCDM neighbour kernels, node-interpolated at 0.25 dex in log M_gal and
  0.2 in z (RGK1's node set, copied), miss direct quadrature in 5 of 300 configurations (canonical, largest 7.1e-2 of the
  maximum) and 4 of 300 (alt, 3.4e-2). Every miss lies at log M_gal 11.5-12.2, where Moster 2013's M200 rises steeply with
  M* (M200 / M_gal 35 at log M_gal 10.8, 78 at 11.0, 358 at 11.3), so the halo's edge R200 moves by a large factor between
  mass nodes.
- Nothing else: no KA-R2 / KA-R5 / TW1 result, no fit, no R of either prediction through any column set, no data reading.

### The frozen consequence (stands)

By FROZEN_CRITERIA section 5 a failed known answer gives the label **NO VERDICT** and no word. That is the frozen
outcome of this lane, and RESULT.md prints it first. `ko3_fit.py` run as frozen refuses to fit WG with the repaired
columns.

### Post hoc A1 (declared now; reported beside the frozen label, never in place of it)

- The LCDM plant is rebuilt with the mass nodes at **0.05 dex** (`RGK1_NM_STEP=0.05`; copied script's existing switch),
  z nodes unchanged (0.2), saved as `plant_LCDM_A1`; its KA-N is recomputed with the same 300 configurations, seeds and
  line. If it still fails, the rival is reported as NOT EVALUABLE and no like-for-like word is printed.
- `ko3_fit.py --a1` then runs the frozen procedure unchanged, except that the LCDM gate and plant are the A1 ones. Every
  other gate (KA-R0-R6, KA-R7a-c) is the frozen one, and any other failure still stops the fit. Its words are printed as
  **POST HOC (A1)**.
- TW3 (the rival's response twin) keeps the 0.25-dex nodes: it has no KA-N of its own, and it only asks whether R_L moves.
- Form B's own prediction (layout A) is untouched by A1: its plant passed every frozen check.

### What would follow (stated before computing)

- If A1's KA-N passes and every other gate passes, the post hoc words are the lane's reading for the owner, labelled
  post hoc; the frozen label stays NO VERDICT. The form-B word is expected as in section 9 (early FAILS (data above),
  late PASSES); the failure that triggered A1 lies in the rival's numerics, not in the instrument or in form B.

## A2 (2026-12-07, POST HOC: written after the ladder's rung 2 failed KA-R2, before WG was fitted with any repaired column)

### What has been seen

- KA-R2, rung 1 (graded_r1): 7301 sample 1 / 1 / 0 / 0 entries outside (230 canonical / alt, 115 canonical / alt) of
  13,000 each; 7303 sample 0 / 0 / 3 / 3. Rung 2 (graded_r2, 9,977 delta nodes): 7301 1 / 1 / 0 / 0; 7303 0 / 0 / 1 / 1.
  KO2's own table (TW1): 155 / 155 / 173 / 173, exactly K3B1's; the twin bites.
- The 7301 residual is one entry of lens 92800 (late, log M* 9.26), |X_indep - X_rep| = 0.553 S on **both** rungs: the
  graded delta nodes do not move it, so it is not delta-node interpolation. The 7303 residual (lens 165323, late,
  log M* 9.75) falls from 1.04 S (rung 1) to 0.35 S (rung 2). The cell radii of these lenses stay above the table's r
  floor (r >= 1.7e-3 l for neighbours up to log M* 12). The cause of the residual is not identified.
- KA-R5 passes (offset ratios 10.00, 10.00; dev(1e-6) 1.1e-6). KA-R3 and KA-R4 pass on every column set. MUTATE M1 and M2
  bite on rung 1 (A1 mode). The unrepaired run (`ko3_fit_ko2.out`, reported) reproduces ko2.json and RKB1 exactly and
  prints, through KO2's own columns: early d_B +4.92 (primary), +3.73 (B1); late +0.75, +1.66; and the frozen 0.25-dex
  LCDM plant's R_L (-0.14 primary, both types), whose KA-N failed.
- The frozen fits on rung 1 and rung 2 refused WG (gate), as frozen.

### The frozen consequence (stands)

By FROZEN_CRITERIA section 4, rung 2 failing KA-R2 gives the instrument label **NOT REPAIRED**, and row 12 keeps NO
POWER: nothing is graded. (KA-R7d's failure, A1, would separately have given NO VERDICT.)

### Post hoc A2 (declared now; reported, never a word)

- `ko3_fit.py --columns graded_r2 --a1 --posthoc-a2`: the frozen procedure with the KA-R2 gate reported but not blocking
  (every other gate still blocks; A1's rival rule applies). Its readings are printed as **POST HOC (A2), NOT A WORD**:
  the d values and the labels the frozen rule would give, beside the frozen NOT REPAIRED.
- The MUTATE twins M1 / M2 are re-run on rung 2 in the same mode.
- What would follow (stated before computing): the rung-2 columns differ from KO2's in about 1 entry in 13,000 of the
  checked samples against 155-173 before; R_data and R_A should each move by less than 0.002 (K3B1 P3), so the post hoc
  early-type reading should stay "data above" at d about +4.8 (primary) and +3.6 (B1), and late types within 2.
