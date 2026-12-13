# QW7D_G0B_PHASE — twins and controls

One script, `qw7d_twins.py`, holds both halves (a single capture, `../twins.out`). It
exits non-zero if any twin is **not** caught or any control fails, so a green exit is the
statement "5/5 twins fail on content and 6/6 controls pass".

| id | what it presents | catch (frozen) | measured |
|---|---|---|---|
| T1 | `<Q>/<C_law>` as the average of `Q/C_law` | relative gap `>= 0.20` on both footings | `0.6475 / 0.6634` |
| T2 | `max_t D` as the phase-independent statistic | ratio `>= 5` on both; `>= 1` while the average is `< 1` (at least one footing, since the alt maximum is `0.90857`) | `41.91x / 38.76x` |
| T3 | the `R_3` reading as the fold statistic | relative gap `>= 0.20` | `2.343 / 2.295` |
| T4 | the device patch's `3375.0 M_b` as the "share" | the share is `5.41 M_b`; the patch reading would be `A5 = 376.3 / 340.9` against the record's `0.6032 / 0.5465` | caught at both footings |
| T5 | the pericentre pin as the phase-independent statistic | ratio `>= 2` | `17.38x / 18.97x` |
| C1 | the null arm vs the committed CSD1 run | bit-identical, 72 columns | `0.000e+00`, 0 NaN mismatches |
| C2 | the dense run at `z = 0.3` vs SURFACE's committed `D` | `<= 1e-4` relative | `0.0` (exact) |
| C3 | the fold statistic vs QW5_G0B_PHASE | `<= 1e-6` relative | `0.0` (`D_bar`), `6.2e-13` (`<C_law>`) |
| C4 | the record's four numbers (QW4 `D_3`, `C_law/M_b`, exact `A5`) | `<= 1e-6`, `<= 1e-12` | `0.0` |
| C5 | the analytic estimator + quadrature order (**AMENDMENT A1**) | `<= 1e-9` (periodic), `<= 1e-2` with halving `>= 1.8` (piecewise), ratio `>= 50` | `1.59e-16`, `0.0`, `2.10e-03` / `2.000`, `100.00` |
| C6 | the `decimal` arithmetic of `A5` and the gaps | `<= 1e-15` relative | `0.0` |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
