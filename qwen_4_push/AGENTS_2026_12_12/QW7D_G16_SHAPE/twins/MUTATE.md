# QW7D_G16_SHAPE · MUTATE (twins T1-T3)

Each twin is a one-line mutation of the production pipeline. All three are implemented as explicit code paths in
`../scripts/qw7d_twins.py` (§T1, §T2, §T3 below name the exact mutation), run by that script, captured in
`../QW7D_G16_SHAPE_TWINS.out` and stored in `../QW7D_G16_SHAPE_twins.json`. Each twin has a control that runs the
same code with the mutation undone and PASSES; the controls live in `controls/` (README maps them).

| twin | mutation (exactly) | frozen check it attacks | measured | line | result |
|---|---|---|---|---|---|
| **T1** | `rho_c = (nu-1) rho_b` — the divergence's `grad(nu)` term dropped (the flux-divergence replaced by a cell-wise product). | C2, the spherical mass identity `int rho_c inside r = M_b(<r)(nu-1)`; a wrong `rho_c` must break it. | max \|dev\| **0.6967** (per radius +0.190 +0.068 −0.196 −0.462 −0.697) | 0.02 | **DETECTED** |
| **T2** | the canonical S2-LC pipeline run with the **alt** a0 and labelled `canonical`. | C6, the footing tag / anchors; the output's a0 and the footing's own quantities must not pass as canonical. | a0 tag mismatch **2.085e-01** relative; `q_rho` 0.07418 vs 0.07624 | 1e-6 | **DETECTED** |
| **T3** | `rho_c` replaced by its equal-solid-angle spherical average over the half-sphere at each radius, then re-evaluated on the cells (the QW6 D15 trap). | the source quadrupole at `R_sun`: the disc's shape must enter the source; `|quad_twin - quad_base| >= 0.10`. | quad **+0.00332** vs base **+0.85832** (diff 0.85500); `q_rho` **0.99339** (the frozen `q_rho` gate would PASS) | 0.10 | **DETECTED** |

T3 is the important one: like QW6's flatten-to-1D twin, it **passes** the numerical `q_rho` gate (0.99339 is inside
[0.80, 1.00]) and is rejected only by the content check. The frozen numerical gates are therefore not
shape-discriminating on their own; the shape content has to be tested on the source.

Twins fail on content (each exits its own frozen check); controls reproduce. No twin passed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
