# QW6_LAW_REGRADE · DEPARTURES (append-only)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_LAW_REGRADE`. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; adopts nothing; changes no gate word.

## D1 — G11a and G13a: the class N is a path result, not a token result

`FROZEN_CRITERIA.md` §2 pre-registered both rows as N "confirmed by C6". C6 is a text scan
(control), and it finds `Mph`/`nu(` tokens in both harnesses. The actual confirmation is the
committed code's deciding path:

- **G11a** — RGK1's `rgk1_layout_eval.M3(p,x)` mode 0 is
  `CR = X m_nfw(min(x, x_ta)/x_s)/m_t`, which contains no closure call. Modes 1 and 2 use
  `law = min(Mph(x), X)` only for `x <= x_set`. The G11a 0.5-1.1 Mpc row sits at
  `x = r/r_M` of order 1.3-2.8 for a `10^11 M_sun` lens, above the layout's `x_set`, so the
  deciding outer ESD is the 5.41 NFW share and is law-free. The inner rows (not the gate)
  would read `Mph`.
- **G13a** — ZN1's `zn1_def.zn1_fn` builds the BASE profile from `ZN1_SHAPES` (`lnm`,
  `x_edge`) and `Mfair`; `zn1_m200_fs` uses the 5.41 share and the Tinker threshold. Neither
  `Mph` nor `nu` is called on the BASE path. The U-shape candidate in `QW5_CLUSTER_U_DYN`
  (`u_dyn_chain.py`'s `_mph`) is an ingredient, not the row.

No number changes. The class table is corrected in words only; the C6 control now checks both
the tokens and the note.

## D2 — G6: the D10 central cell is not bit-reproduced; the full floor is OPEN

The wrapped D10 solver (n=2 `_pflux`, n=2 `law_v`, n=2 `g_mw`) gives, at NGC 2419's P1/E_mid
cell, CAN AQUAL `5.794` (canonical) / `5.967` (alt) against the record's `5.987` / `6.019`
(3.2 % / 0.9 %). The record's printed `24 pc` value is an interpolation of its 24-point LG
grid, and the production also carries the 1D/2D controls; the cell is not a bit-level
control. The full 989 s LG-grid production was not rerun. The QUAD/CAN ratio at the cell is
`0.910 / 0.904`, so every sigma falls and the floor cannot rise; L* = 25 pc stays above it.
The word PASSES is certified by the direction, not by the exact floor. Named OPEN in the
report §9.

## D3 — G2: the exact QUAD pooled S4 is OPEN

The record's bare-law `S4 = 1.147 / 1.207` is computed by ASG1/MUT1's `gamma_avg` two-body
kernel table, which is a precomputed canonical-law table. It is not rebuilt here. The word
FAILS is certified by the strict pointwise inequality `nu_QUAD(y) < nu_CAN(y)` (I4) and the
record's own band/chi2: the canonical gap `0.0144` widens, and the alt `1.207` already fails
the bins chi2 `84.5`. The exact QUAD number is OPEN.

## D4 — G16: the pulsar sigmas are not recomputed

RKZ2 stage 2 is rerun exactly under both closures: the exact-field `d` is `2.02 / 3.91` in
both (the exact field is computed from the baryon profile, not the law), and the RM-v band
moves `45.06-67.37 → 43.26-64.21` (can) and `45.97-68.74 → 44.06-65.28` (alt). PSR1's full 2D
field solve for the pulsar line-of-sight sigmas is not rerun; the G16 word is NOT DECIDED by
decision 12-07n, so no word is at stake. Named OPEN.

## D5 — G12: the word move is marginal (0.6 % curve scale)

The LFL1 canonical delta under QUAD is `-9.094` against the frozen `delta <= -9.00` line, a
`0.094` crossing. The lane's own sensitivity scan (same scorer, QUAD curve scaled) gives
`0.995 → -9.609`, `1.000 → -9.094`, `1.005 → -8.596 (LEVEL)`: a `+0.5 %` curve change returns
LEVEL. The move is real at the record's own curve and frozen boundary; it is flagged FRAGILE.
This is the single row that makes the card LAW-DEPENDENT; the report prints the fragility
beside the verdict, not instead of it.

## D6 — the adopted tally convention

`QW5_PACKAGE` §1 states the adopted tally counts the same seventeen rows "with G0b as a scoped
no-go: 10 / 4 / 2 / 1"; the four FAILS are G2, G10c, G11a, G13a. The CLOSURE_SHEET's literal
reading is `10 / 5 / 2` with G0b and G13a both FAILS. Both are printed; the control uses the
adopted `10/4/2/1`. No gate word is changed by this lane.

## D7 — cosmetic markdown escape in FROZEN_CRITERIA

The G1 row of the §2 table contains a stray `\|Q2\|` escape (the row prints correctly in the
report). No number, threshold or word is affected; the frozen file is not edited after the
run (this is the append-only note).

## D8 — first-run parse failure at G16

The first `qw6_regrade.py` run crashed in the G16 block (a text split on a four-space footing
header; the stage2 output uses two spaces, and the JSON is the cleaner source). Fixed by
reading `_scratch/rkz2_stage2.json` for `d_EF` and a two-space regex for the band. The CAN
`d_EF` values are identical (`2.019560679873361 / 3.910222215796808`); no number changed.

## D9 — first-run G12 sensitivity bug

The first draft set `out["QUAD_sensitivity"]` inside the closure loop and dropped
`out[kind] = per`, causing a `KeyError: 'CAN'` after the QUAD run. Fixed by writing
`out[kind] = per` inside the loop and the sensitivity after it. The CAN numbers in the fixed
run are identical to the earlier successful run (`7.716 / 7.241 / 7.014`); no number changed.

## D10 — the G6 solver substitution

The n=2 solver changes `_pflux` to `a = 1/(1+2|v|)`, `dn = a - 2 vn^2 a^2/|v|`,
`dt = -2 vn vt a^2/|v|`, and `law_v(gN) = sqrt(gN^2+gN)`; the production path `Solver2D.divp`
and the `g_mw` external field use these. The `iso_1d` control path is not patched (it is a
canonical control, not production). This is a solver-level substitution, documented in
`qw6_regrade.py::_pflux_quad` and `row_g6`.

## D11 — G0b control refinement (supersedes the first result commit's 5th decimal)

The first result commit (`b19c8860a0`) evaluated `C_law` from `mph(R_3)` and reproduced QW4's
`Claw_k3/M_b` to `1.4e-4` (8.9696 vs 8.9683; 9.9012 vs 9.8998). The refined adapter uses the
run's own cumulative charge `Claw_k3/M_b` for CAN (exact) and, for QUAD, multiplies it by
`mph_QUAD(R_3)/mph_CAN(R_3)` — the law ratio at the same `R_3/M_b`, which removes the profile
correction from both sides. The numbers move in the fifth decimal: `8.9696 → 8.9683`
(can), `9.9012 → 9.8998` (alt); QUAD `8.5181 → 8.5169`, `9.4456 → 9.4442`; `A5` and the
shortfalls move by `< 2e-4`. No word moves; the NO-GO stands. The refined run is a separate
commit on top of the result commit; the report and JSON carry the refined numbers.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
