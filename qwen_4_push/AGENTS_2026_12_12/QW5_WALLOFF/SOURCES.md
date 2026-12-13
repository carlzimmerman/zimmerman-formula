# QW5_WALLOFF — SOURCES

Read-only inputs, with the commit that fixes their content. Nothing here is re-derived by
assertion; every number quoted from another lane is named with its file and commit.

| source | commit | what is used |
|---|---|---|
| `fable52_push/FLD1_fold_reach/fld1_shells.py` | `0d9227c7d538c2bf18753380a1eaba07741c84df` | the device: `U = a0 y/(a0-|y|)` (line 43), `np.clip(... 0.999999 a0)` (line 80), the `rw = max(1.2 sqrt(G m/a0), 0.3)` wall and `ECORR` reflection (lines 84-115), KDK leapfrog, adaptive `dt`, `R_1/R_2/R_3` |
| `fable52_push/COL1_clock_collapse/col1_lib.py` | `899241a0f853a1be6ca30ceb0dd8750b28e718bf` | `J(s) = (a0^2/K)[s/a0 - ln(1+s/a0)]`, `Jp = (a0/K)s/(a0+|s|)`, the Legendre/`W` relation, `Cosmo`, `a0_of`, `smoothstep`, units (kpc, km/s, Msun; TU = 0.977792 Gyr) |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` | `c7b3195af1643717ba7a449d80d6f1db60133eeb` | the text insertions the engine reproduces: passage counter, S-cos `A = 11.3` perturbation, 72+ column accounting, `mph`, `Q(R)` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_<footing>_M<m>_N2400_A11.3.json` | committed with CSD1 | the read-only `R_3(t)` surface (record's own moving boundary) used by every arm's `Rext/Dext/Cext` columns |
| `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` | `c4008a456c91dbb986160b0d8855ffe7043815ee` | the two footings' `h, omega_d, omega_b` settings |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/FROZEN_CRITERIA.md` | `394e65db34d46ea2b758175607eb19a413e5ccda` | the S1 (`Q_tot` rank sum) / S2 (wall off) substitutions, the stop conditions, the moving-boundary accounting, the 5 % MOVED band |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/QW5_G0B_POST_results.json` | committed with that lane | the as-found `MS`/`MSC` termination: `468/471` and `464/467` steps, `stop = NONFINITE_OR_RMIN`, `t = 0.693776 / 0.693872`, `r_min = 9.87e-4 / 9.84e-4 kpc`; the `P`/`P10` pressure rows (quoted, not re-run) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/_scratch/run_B_<footing>_M9.json` | committed in the QW5_G0B_POST rescue | the device's null-arm rows used by control C1 (read-only) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` and `g0bf_cosmo.py` | `cadf1c7f78a5033f45827087abb00bcb5eaa5a46` | the bilinear benchmark construction and the frozen `D_3 = 0.08570` canonical / `0.07770` alt at `log M_b = 10.75`, `z = 0.3` |
| `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json` | `fe264016b017577a7f6deaabc3ac66d32478931f` | `Phi_3/c^2` read-only context (not used in any gate) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | committed with that lane | the pressure critical values `c_s^2 = 6.494e-7 / 6.043e-7` (131 / 133 m/s) quoted in C3; not re-run |

The record's own claims quoted read-only in FROZEN_CRITERIA section 1 (device line numbers,
the wall-off D7 stop, the pressure channel's stored negative) are taken from these files at
the commits above. `_scratch/` (this lane's run JSONs) is untracked and is not a source; it
is the lane's own output. The lane's engine, analysis, driver and twins are new files in
this folder and are committed with the result.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
