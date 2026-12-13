# QW7D_G16_SHAPE · twin controls

Each twin's control runs the same code with the mutation undone and must PASS. The control results are printed
beside each twin in `../../QW7D_G16_SHAPE_TWINS.out` and stored under `controls` in
`../../QW7D_G16_SHAPE_twins.json`.

| twin | control (mutation undone) | check | measured | line | result |
|---|---|---|---|---|---|
| T1 | the real pointwise phantom `-(1/4piG) div[(nu-1) grad Phi_N]` on the same spherical Gaussian source | C2 spherical mass identity | max \|dev\| **0.0014** | 0.02 | **PASS** |
| T2 | the canonical S2-LC pipeline with the canonical a0 | C6 footing tag | a0 tag = 9.360324825027975e-11 exactly | 1e-6 | **PASS** |
| T3 | the base S2-LC source, no flattening | source quadrupole at `R_sun` | **+0.85832** | > 0.10 | **PASS** |

The controls are the record's own configurations, not twins of it: T1's control is the density whose spherical
integral is the exact identity, T2's is the canonical run, T3's is the flattened source. All three reproduce.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
