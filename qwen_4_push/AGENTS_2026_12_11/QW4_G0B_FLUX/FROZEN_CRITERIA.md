# QW4_G0B_FLUX — frozen criteria (lane restart, deepseek)

2026-12-11. Committed ALONE first, before any script, number, Lean file or build
output exists in this folder. Read with `../../../../BRIEF.md` (qwen_4_push wave
2026-12-11). Lane question: **astra_63_push/CLOSURE.md section 1 step 3 (G0b).**

## 1. The frozen question

At the moving third caustic `R_3(t)` verify the transport identity

    dQ/dt = 4 pi R_3^2 (N dR_3/dt - J_r) + S(t),      S = Int_{r<R_3} 4 pi r^2 s dr,

with the **corrected** flux sign of the ZBS2 tilt-sign erratum
(`CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md`, FPC1 A6):
`psi = Phi - xi_t + |grad xi|^2/2`, `J = -N grad xi` (spherical `J_r = N v_r`,
`v_r = -d_r xi`). The slipped sign `J = +N grad xi` is never used except as the
frozen MUTATE. `S = 0` follows from rule 2 on shell (`d_t N + div J = EL_xi = 0`);
no other integrated source is derived; if one appears it is printed with its
derivation and counted once.

Then integrate from cosmological initial conditions (the cosmic share, at
`z_i = 10`, in the record's S-cos patch tuned to PD1's share 59.5 `M_b`) to the
rule-6 target, and answer: does the integrated flow put `C_law(R_3)` inside
`R_3`? The phantom is counted exactly once: the same `N` is the boundary flux
density, the enclosed charge and the Poisson source (`Lap Phi = K(rho_b + N)`,
ZBS2 Q1). Every gain inside is matched to a donor debit outside; the energy
book is balanced (rest mass moved, gravitational work released, kinetic
recipient). A fit to 5.41 is not evidence of transport: the CMB fit is an input
to nothing in the transport chain, and the verdict must not move with it.

Scope: verify or refute G0b's transport at `R_3`, both footings separately,
never pooled. Changing rules 5 or 6 defines a new candidate and is out of scope.
If it fails, the scoped no-go of `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`
is retained and the exact failure numbers and the failed step are reported.

## 2. Definitions and units (frozen)

- Footings: canonical `a0 = 9.3603e-11 m s^-2`; alt `a0 = 1.1312e-10 m s^-2`.
  Every table is printed per footing; no pooled number is formed.
- Masses in `M_sun`, radii in kpc, velocities in km/s, time in Gyr. Conversion
  `1 km/s = 1.022712165 kpc/Gyr`. Charge density `N` in `M_sun/kpc^3`.
- `Q(t) = Int_0^{R_3(t)} 4 pi r^2 N dr`; the stored CSD1 quantity is
  `Q = D_3 * C_law` with `D_3` and `Claw` the columns of
  `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/*.json`.
  `C_law(R_3)` is the law's phantom mass at `R_3` (CSD1's `Claw`; R6CONV's
  recomputation matches it to 1.3e-4).
- `Rdot_3 = dR_3/dt`, a local linear fit over `+-0.25 Gyr` of the stored
  `R_3_kpc` series (CSD1's own estimator). The boundary band is the narrowest
  stored band, `w = 0.05` (`Nout_w0.05_k3`, `vout_w0.05_k3`); `w = 0.10/0.20`
  are printed as band-width sensitivity, not as the frozen check.
- Initial condition: the record's S-cos runs (cosmological share in the patch,
  `A = 11.3`, start `z_i = 10`, law on). S-seed runs (`A = 0`, the record's
  isolated seed) are secondary and never substitute for S-cos.
- The target: `D_3 = 1` (the whole `C_law(R_3)` inside `R_3`). A separate
  charitable sensitivity subtracts the halo baryons' own cosmic share
  `X M_b`, i.e. requires `D_3 >= 1 - X/(C_law/M_b)`, and is labelled K6. K6 is
  not the frozen target (the charge is a separate conserved field, not carried
  locally by baryons), but it is reported because it is the most generous
  reading available.

## 3. Frozen checks (thresholds fixed here, readings printed at run time)

Each check prints `K# measured = <value> threshold = <rule> PASS/FAIL`, with the
measured value and the threshold on separate tokens of the same line.

- **K1 — exact identity.** Sympy, arbitrary smooth spherically symmetric
  `N(r,t)`, `v(r,t)`, `R(t)`, with `s = d_t N + (1/r^2) d_r(r^2 N v)`: residual
  of `d/dt Int_0^R 4 pi r^2 N - 4 pi R^2 (N Rdot - N v) - S` is identically
  zero. Threshold: exact zero (`simplify` = 0). PASS iff zero.
- **K2 — sign discriminator, exact.** The same expression with the slipped
  sign (`v -> -v`) differs by `8 pi R^2 N v`. Threshold: the difference equals
  `8 pi R^2 N v` exactly on the symbolic witness and is non-zero on an
  infalling witness (`v<0`, `|v|>|Rdot|`). PASS iff non-zero with the predicted
  coefficient.
- **K3 — smooth numerical convergence.** A synthetic spherical solution with a
  non-zero conserved source (`N`, `v` chosen smooth; `S` evaluated by
  quadrature) is integrated on grids with `dt, dr -> dt/2, dr/2, dt/4, dr/4`;
  the moving-boundary identity residual must fall at order >= 1.8 and reach
  `<= 1e-8` relative at the finest grid. PASS iff both.
- **K4 — record identity at moving R_3.** For the six S-cos runs (log M_b
  9, 10.45, 11.5 x two footings): `Delta Q = Q(z=0) - Q(z_i)` against
  `I = Int 4 pi R_3^2 N_out (Rdot_3 - v_out) dt` on the `w=0.05` band. Threshold:
  corrected-sign ratio `I/Delta Q` in `[0.75, 1.25]` for **all six** runs; the
  slipped sign must give `I_old/Delta Q <= 0.65` for all six. PASS iff both
  arms hold. S-seed ratios are printed as secondary.
- **K5 — target reached (frozen target).** At the last output (`z = 0`) and at
  the benchmark `log10 M_b = 10.75`, `z = 0.3` (bilinear interpolation of the
  S-cos ledger in `log M_b` and `z`), the delivered fraction `D_3` must be
  `>= 1`. Threshold `D_3 >= 1`. PASS iff the benchmark cell reaches it; the
  best and worst grid cells are printed beside.
- **K6 — charitable sensitivity (share subtracted once).** Threshold:
  `D_3 >= 1 - X/(C_law/M_b)` with `X = 5.41`, in the benchmark cell. PASS iff
  met; best/worst cells printed. (Not the frozen target; reported because it is
  the most generous accounting.)
- **K7 — donor debit.** For every graded cell, `gain = Q`, `debit = Q` (the
  same charge leaving the donor region), residual `= (gain - debit)/gain`;
  availability `Q <= P_patch` and the required gain `Q_req <= P_patch`, with
  `P_patch = 59.5 M_b` (PD1's share; R6CONV's `M_pass`). Threshold:
  `|residual| <= 1e-12` and both availability inequalities true in all cells.
  PASS iff all hold. This is an accounting check: passing it does not establish
  transport.
- **K8 — energy balance.** `E_rest = Q c^2` moved and debited (residual
  `<= 1e-12` relative); gravitational energy released `= Q * Phi_3`
  (`Phi_3/c^2` from R6CONV's committed column); kinetic recipient available
  `= M_pass * Phi_3`; threshold `Q_req <= M_pass` in all cells (the required
  transport is downhill within the patch's kinetic budget). PASS iff both.
- **K9 — the 5.41 fit is not evidence.** Repeat K5/K6 with
  `X in {5.2137, 5.4096, 5.4112, 5.41}`. Threshold: the shortfall ratio
  `required/measured` stays `>= 1.5` under every X and the transport scripts
  read no CMB likelihood input. PASS iff both.
- **K10 — MUTATE M1, reversed flux sign.** The slipped-sign twin must be caught
  on content: on the record histories `I_old/Delta Q <= 0.65` on all six S-cos
  runs, and on the synthetic solution the slipped-sign residual is `>= 1e-2`
  relative at the finest grid. Threshold: all six + the synthetic bound.
  PASS iff caught everywhere. The MUTATE run exits 1 with the catching numbers.
- **K11 — MUTATE M2, phantom not counted once.** Two planted ledgers: (a) the
  phantom dropped from the debit (debit set to 0), residual `= Q`; (b) the
  phantom counted twice (debit `= 2Q`), residual `= -Q`. Threshold: each
  planted residual equals the planted term to `<= 1e-9` relative and is
  `>= 1e-6` in absolute relative terms; the matching check must reject both.
  PASS iff both rejected with the exact planted value. The MUTATE run exits 1.
- **K12 — controls.** C0: re-read the CSD1 `D_3`/`Claw` z=0 table and reproduce
  R6CONV's printed values to `<= 1e-6` relative. C1: the identity at `v = 0`
  reduces to `dQ/dt = 4 pi R^2 N Rdot` and the synthetic check passes at
  `<= 1e-10`. C2: a comoving boundary (`v = Rdot`) with `S = 0` gives
  `dQ/dt = 0` to `<= 1e-10`. C3: no CMB likelihood input in the transport code
  (grep of the lane's scripts for `planck`, `chi2`, `likelihood`, `100 theta*`
  finds none; `X` is a free parameter). PASS iff all four controls pass.

## 4. Verdict rule (frozen)

- **TRANSPORT ESTABLISHED (numbers)** iff K4 passes and K5 passes (target
  reached in the benchmark cell) and K7, K8, K9, K12 pass. Only then.
- **NO-GO RETAINED (numbers)** iff K4 passes (the corrected identity holds at
  the record's moving `R_3`) and K5 fails (the integrated flow does not reach
  `C_law(R_3)`), with K10/K11 catching their twins and K7/K8/K9/K12 passing.
  The failed step is named: "the integrated flux at moving `R_3` (transport
  magnitude)". The scoped no-go of
  `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` is retained.
- **OPEN (named step)** if K4 or K3 fails (identity not verified) or K7/K8 fail
  (the ledger itself is not closed). The named step is printed; no no-go and no
  transport word is claimed.
- A fit to 5.41 never licenses any of the three words.

## 5. Doors closed (carried from the record; not reopened)

- **G0B_DERIVE2 (NO DERIVATION).** Clock-flow no-go by exhaustion: the twist
  vanishes identically; `|q|` is even and the law's source odd; the
  one-amplitude shape spans 373x; the identification's residual reaches 0.663;
  creation is 5-7 orders short and over the 5.41 budget in 9/9 z=0 cells;
  conserving transport capacity 24.8-33.5%. Not re-derived here.
- **G0B_FIXED (NO SELECTION).** The recombination "fixed point" is rank 1;
  `5.41 - 5.4070 = 3/5407`; the constant-share attractor is CLW's
  `q = 3/(lambda^2-3)`, not 5.41. 5.41 stays FITTED.
- **G0B_HORIZON (NO, both routes).** The horizon ratio cancels; `16/3` is the
  fitted `kappa`; `16/3(1+2 alpha)` is numerology with `p = 0.065`. 5.41 stays
  FITTED.
- **G0B_DERIVE** is named by the task but its folder is empty on this snapshot
  (recorded in DEPARTURES); its content is carried by G0B_DERIVE2, G0B_FIXED
  and G0B_HORIZON.
- **ZBS2 Q1:** the phantom IS the conserved charge (`Lap Phi = K(rho_b + N)`);
  the tilt-sign erratum changes `psi` and `J` only, no graded number.
- **CSD1 / FLD1 / COL1:** the record's own integrated flow delivers
  `D_3 = 0.0095-0.0681` (S-seed) and `0.0195-0.1208` (S-cos); this lane uses
  those histories as its cosmological integration and does not re-run the
  2400-shell device.
- **R6CONV:** the per-cell energy ceiling and the 5.41 budget; the creation
  branch is closed, transport is what this lane tests.
- **FDP1 A1/A2:** a freely falling shell cannot gain charge; U-shape is not a
  held state.
- **DJN1:** the dynamic join, no third option, held charge frozen.
- **CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE:** 5.41 is free; G0b is
  NO-GO (PROVEN) on the letter; changing rules 5 or 6 is a new candidate and
  out of scope.
- Shared-brief doors (Door B, ARGON, JCL1, ARA7, HCK1 A5, etc.) are not
  reopened; nothing here touches a gate word.

## 6. Deliverables and commit discipline

FROZEN_CRITERIA.md (this file, alone first); REPORT.md; `g0bf_identity.py`,
`g0bf_cosmo.py`, `g0bf_verify.py`, `make_numbers.py` and their `.out` files;
`QW4_G0B_FLUX_results.json`; MUTATE `.out`/`.json` records; DEPARTURES.md;
SOURCES.md with commit pins at result time. Pathspec commits only; scratch in
`_scratch/`, not committed. Every file ends with the termination line.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
