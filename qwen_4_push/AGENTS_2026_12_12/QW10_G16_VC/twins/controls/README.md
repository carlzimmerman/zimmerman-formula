# QW10_G16_VC · twin controls

Each twin in `../../twins/MUTATE.md` has a control: the **same check**, run on the **unmutated** inputs, must PASS.
The controls are executed inside `../../scripts/qw10_twins.py` in the same process as the twins, so twin and control
share one code path and differ only in the mutation. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

| control | what it runs | measured | line | result |
|---|---|---|---|---|
| **C-T1** | `abs(s - s_M1) <= 0.02` with `s = s_rec = s_M1` | 0.000000 | 0.02 | **PASS** |
| **C-T2** | `abs(a0_used/a0_tagged - 1) <= 1e-12` with the canonical row tagged canonical | ratio deviation 0.0 | 1e-12 | **PASS** |
| **C-T3** | `s` inside `[0.875, 1.125]` for the primary effective-mass measure `s_M2` | 1.00058487 | in range | **PASS** |
| **C-T4** | `abs(V - band(s_rec)) <= 1 %` for the reconstruction's own plane-field nu_mono curve | 226.3324 vs 226.4329, rel 4.44e-04 | 1 % | **PASS** |

The control arm also covers the lane's nine run controls K1-K9 (`../../QW10_G16_VC_RUN.out`, section
"CONTROLS: K1=... K9=..."): all nine PASS before the word is issued. The checker (`../../scripts/qw10_check.py`)
re-verifies the whole set from the committed JSON (40/40 PASS) and its `--mutate` arm flips one expectation and
exits 1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
