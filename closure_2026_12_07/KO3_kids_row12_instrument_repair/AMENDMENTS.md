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
