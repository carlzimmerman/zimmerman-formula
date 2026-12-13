# QW4_G0B_FLUX — the moving-caustic transport identity with the corrected sign: verified; the rule-6 target is not reached

**Word: NO-GO RETAINED (numbers), canonical and alt separately. The transport identity at the moving
third caustic `R_3` is VERIFIED with the corrected flux sign `J = -N grad xi` (K1-K4, V1; the slipped
sign is caught by 2.3-2.8x). The cosmological integration from the cosmic share does not reach
`C_law(R_3)`: benchmark `D_3 = 0.08570` canonical / `0.07770` alt against the frozen target 1
(11.669x / 12.870x short), and even the charitable share-subtracted reading (the halo's own cosmic
share pre-supplied, not the frozen target) gives 0.08570 vs 0.39676 (4.630x) / 0.07770 vs 0.45352
(5.837x). The donor debit and the energy
balance PASS, so the failure is the integrated flux magnitude, not the budget or the energy. The
scoped no-go of `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` is retained; G0b stays FAILS on the
letter. No gate word changes.**

2026-12-11. Criteria `FROZEN_CRITERIA.md` committed alone first (15d0440683), before any script,
number or output existed in this folder. Information only; adopts nothing. kappa = 1/2, 5.41 and L*
FITTED. Footings canonical (`a0 = 9.3603e-11 m s^-2`) and alt (`1.1312e-10`) are never pooled. No
network. Every number below is produced by `g0bf_identity.py`, `g0bf_cosmo.py`, `g0bf_verify.py` or
`make_numbers.py`, or read from a committed file named inline; the merged record is
`QW4_G0B_FLUX_results.json`.

## 1. The question, and the answer in one line

`astra_63_push/CLOSURE.md` section 1 step 3 asks: at the moving `R_3`, verify

    dQ/dt = 4 pi R_3^2 (N dR_3/dt - J_r) + S,

with the corrected composite `psi = Phi - xi_t + |grad xi|^2/2`, `J = -N grad xi` (FPC1 A6; ZBS2
erratum), integrate from cosmological initial conditions to the rule-6 target, count the phantom
exactly once, match every gain to a donor debit and an energy balance. A fit to 5.41 does not
establish transport.

The answer, split by what was actually established:

- **The identity holds** with the corrected sign at the record's moving `R_3`: the integrated boundary
  flux reproduces the stored charge change at ratio **0.9123-1.0068** in all six S-cos runs (K4); the
  slipped sign gives **0.3526-0.4281** and is caught (K10). The exact symbolic and smooth numerical
  identities pass at machine precision (K1-K3, V1).
- **The target is not reached.** The record's own cosmological-seeded integration (S-cos, patch at the
  cosmic share, `z_i = 10`) delivers `D_3 = 0.08570` canonical / `0.07770` alt at the benchmark
  `log10 M_b = 10.75, z = 0.3`, against the rule-6 target 1: **11.669x / 12.870x short** (K5). The
  most generous available reading, which subtracts the halo's own cosmic share, still needs
  `0.39676` / `0.45352` and gets `0.08570` / `0.07770`: **4.630x / 5.837x short** (K6).
- **The ledger is not the obstruction.** Every gain is matched unit-for-unit to a donor debit
  (residual 0), the required gain is inside the patch's supply (`Q_req <= 59.5 M_b`), and the rest
  mass moved is debited with the gravitational work released and the kinetic recipient available
  (K7, K8). The no-go is a **transport-magnitude** no-go.

## 2. The identity at the moving caustic (K1-K4, V1, K10)

Definitions: `Q(t) = Int_0^{R_3(t)} 4 pi r^2 N dr`, `J_r = N v_r`, `v_r = -d_r xi` (the corrected
leaf-normal velocity), `S = Int_{r<R_3} 4 pi r^2 s dr`, `s = d_t N + (1/r^2) d_r(r^2 N v) = -EL_xi`.
Rule 2 (`d_t N + div J = 0` on shell) gives `S = 0`; no other integrated source is derived. The
algebra is exactly the divergence theorem:

    dQ/dt = 4 pi R^2 N(R) Rdot + Int_0^R 4 pi r^2 d_t N
          = 4 pi R^2 (N Rdot - N v(R)) + S.

| check | measured | threshold | result |
|---|---|---|---|
| K1 exact symbolic witness, `J=-N grad xi` | residual `0` exactly | exactly 0 | PASS |
| K2 slipped sign, symbolic | residual equals `+8 pi R^2 N |v|` exactly (the printed expression) | equals `-8 pi R^2 N v`, non-zero | PASS |
| K3 smooth numerical convergence | finest max rel residual `1.149e-13`, order `2.87` | `<= 1e-8`, order `>= 1.8` | PASS |
| K4 record identity, six S-cos runs | corrected ratios `0.9123-1.0068`; slipped `0.3526-0.4281` | corr in [0.75,1.25], slipped `<= 0.65` | PASS |
| K10 MUTATE M1 (slipped sign) | max slipped ratio `0.4281`; synthetic slipped residual `0.786` | `<= 0.65`; `>= 1e-2` | PASS (caught) |
| V1 exact Gaussian (zero source) | finest `3.418e-13`, order `2.53`; slipped `1.160` | `<= 1e-10`; slipped `>= 1e-2` | PASS |

The six S-cos runs, integrated from the first formation of `R_3` to `z = 0`:

| footing | log M_b | `Delta Q` (M_sun) | `I_corr` | `I_old` | ratio corr | ratio old |
|---|---|---|---|---|---|---|
| canonical | 9.00 | 8.6221e8 | 7.8661e8 | 3.6909e8 | 0.9123 | 0.4281 |
| canonical | 10.45 | 2.4308e10 | 2.4473e10 | 8.5709e9 | 1.0068 | 0.3526 |
| canonical | 11.50 | 2.7658e11 | 2.7524e11 | 1.0211e11 | 0.9952 | 0.3692 |
| alt | 9.00 | 8.6212e8 | 7.9052e8 | 3.6647e8 | 0.9170 | 0.4251 |
| alt | 10.45 | 2.4307e10 | 2.3624e10 | 9.6029e9 | 0.9719 | 0.3951 |
| alt | 11.50 | 2.7656e11 | 2.6791e11 | 1.0737e11 | 0.9687 | 0.3882 |

`Delta Q = Q(z=0) - Q(z_i)` with `Q = D_3 C_law`; `I = Int 4 pi R_3^2 N_out (Rdot_3 - v_out) dt` on
the narrowest stored band (`w = 0.05`); `Rdot_3` is CSD1's local linear fit over `+-0.25 Gyr`. The
18 S-seed runs are secondary: corrected ratio median `0.9824`, range `0.9288-1.0545`; slipped median
`0.3620`. V2 re-estimates `Rdot_3` with `np.gradient`; the largest ratio change is `0.0014`.

**What this establishes.** The record's own flow uses the attractive (corrected) sign: the boundary
flux with `J = -N grad xi` accounts for the charge change, and the slipped sign under-predicts it by
2.3-2.8x. The erratum is confirmed; it does not rescue G0b, because the magnitude is the problem.

## 3. The rule-6 target from the cosmological integration (K5, K6)

The integration is the record's S-cos history: a patch at the cosmic share (PD1's 59.5 `M_b`),
growing-mode perturbation, `z_i = 10`, law on, 2400 shells (CSD1/FLD1/COL1; not re-run). At each
output `D_3 = Q(<R_3)/C_law(R_3)`; the target is `D_3 = 1`. The benchmark is the six static records'
`log10 M_b = 10.75`, `z = 0.3`, interpolated bilinearly in `log M_b` and `z` from the S-cos cells at
`(9, 10.45, 11.5)` and `(0, 2.2)`.

| footing | benchmark `D_3` | `C_law/M_b` | target | shortfall | charitable required | charitable shortfall |
|---|---|---|---|---|---|---|
| canonical | **0.08570** | 8.9683 | 1 | **11.669x** | 0.39676 | **4.630x** |
| alt | **0.07770** | 9.8998 | 1 | **12.870x** | 0.45352 | **5.837x** |

The `z = 0` grid, never pooled:

| footing | log M_b 9.0 | 10.45 | 11.5 | best (log M_b 11.5) strict / once | worst (log M_b 9.0) strict / once |
|---|---|---|---|---|---|
| canonical | 0.04434 | 0.07823 | **0.12076** | **8.281x / 2.111x** | 22.555x / 16.314x |
| alt | 0.04025 | 0.07092 | **0.10930** | **9.149x / 2.980x** | 24.846x / 18.605x |

The charitable required is `1 - X/(C_law/M_b)` with `X = 5.41`; the charitable shortfall is
required/measured. It is not the frozen target. The frozen target treats the charge as the separate
conserved field it is (ZBS2 Q1: the same `N` is the flux density, the enclosed charge and the
Poisson source); the halo's baryons do not automatically put `X M_b` of charge inside `R_3` (the
initial charge inside the comoving volume of `R_3` is negligible). The charitable reading is
reported because it is the most generous accounting available, and even it fails, by 2.111x at the
best cell (canonical) and 2.980x (alt).

**Phantom counted exactly once.** One `N` appears in the boundary flux `J_r = N v_r`, the enclosed
charge `Q`, and the Poisson source `Lap Phi = K(rho_b + N)`; the target `C_law` is that same phantom
mass inside `R_3`, counted once. The debit ledger uses the same `Q` once. K11 plants the two
violations: phantom doubled (debit `2Q`) leaves residual `-1.000000000`; phantom dropped (debit 0)
leaves `+1.000000000`; both are caught at the exact planted value. Adding a separate `X M_b` term to
the target, or dropping the phantom from the debit, breaks the match.

## 4. Donor debit and energy balance (K7, K8)

`P_patch = 59.5 M_b` (PD1's share; R6CONV's `M_pass`). For every graded cell and the benchmark:

| footing | cell | gain = debit (M_sun) | `Q_req` (M_sun) | `P_patch` (M_sun) | debit residual | `Q_req/M_pass` |
|---|---|---|---|---|---|---|
| canonical | benchmark 10.75 | 4.3219e10 | 2.0010e11 | 3.3459e12 | 0 | 0.0598 |
| canonical | 9.00 | 8.6692e8 | 1.4143e10 | 5.9500e10 | 0 | 0.2377 |
| canonical | 10.45 | 2.4395e10 | 1.5935e11 | 1.6769e12 | 0 | 0.0950 |
| canonical | 11.50 | 2.7731e11 | 5.8552e11 | 1.8816e13 | 0 | 0.0311 |
| alt | benchmark 10.75 | 4.3257e10 | 2.5248e11 | 3.3459e12 | 0 | 0.0755 |
| alt | 9.00 | 8.6692e8 | 1.6129e10 | 5.9500e10 | 0 | 0.2711 |
| alt | 10.45 | 2.4395e10 | 1.9149e11 | 1.6769e12 | 0 | 0.1142 |
| alt | 11.50 | 2.7731e11 | 8.2645e11 | 1.8816e13 | 0 | 0.0439 |

`Q_req = C_law - X M_b` (the charitable required gain). The rest-mass energy moved equals the
rest-mass energy debited (residual 0); the gravitational energy released per unit rest mass is
`Phi_3/c^2 = 3.104e-7` canonical / `3.397e-7` alt at the benchmark (R6CONV's own column, log-M
interpolated for 10.75), and `Q_req <= M_pass` in every cell (largest `0.2711`). **The donor pool and
the energy book do not fail; the delivered flux does.**

## 5. The 5.41 fit is not evidence of transport (K9)

`X` is varied over its fitted cluster `{5.2137, 5.4096, 5.4112, 5.41}`. The benchmark charitable
required moves from `0.41865` to `0.39676` canonical and `0.47335` to `0.45352` alt; the shortfall
stays `4.628x-6.092x` and never approaches 1. The transport scripts contain no CMB likelihood input
(the token scan is empty; `X` is a free parameter). **No value of the fitted share establishes
transport; a fit to 5.41 is not used as evidence anywhere in the chain.**

## 6. MUTATE and controls (K10-K12, V1-V4)

- **M1, reversed flux sign:** caught on all six S-cos runs (`I_old/Delta Q = 0.3526-0.4281 <= 0.65`)
  and on the exact Gaussian (`1.160 >= 1e-2`); the MUTATE runs exit 1 with the catching numbers.
- **M2, phantom not counted once:** both planted twins caught at `±1.000000000` exactly (K11).
- **C0:** the CSD1 `z = 0` table is re-read against R6CONV; the max relative deviation over 18 cells
  is `2.220e-15` (K12), reproduced independently at `2.220e-15` (V4).
- **C1/C2:** `v = 0` reduces to `dQ/dt = 4 pi R^2 N Rdot` (`7.621e-13`); a comoving boundary with
  `S = 0` gives `dQ/dt = 0` (`3.053e-13`, `Q` drift `8.5e-16`).
- **V2/V3:** independent `Rdot` estimator changes the K4 ratios by at most `0.0014`; the CMB-token
  scan is empty.

## 7. Doors closed carried (not reopened)

- **G0B_DERIVE2:** the clock-flow no-go by exhaustion (twist zero; `|q|` even vs the signed source;
  amplitude shape 373x; residual 0.663; creation 5-7 orders short; transport capacity 24.8-33.5 %).
- **G0B_FIXED:** the CMB "fixed point" selects nothing; `5.41 - 5.4070 = 3/5407`; CLW's
  `q = 3/(lambda^2-3)`. 5.41 stays FITTED.
- **G0B_HORIZON:** the horizon ratio cancels; `16/3` is the fitted kappa; `16/3(1+2 alpha)` is
  numerology. 5.41 stays FITTED.
- **G0B_DERIVE** is named by the task, but its folder is empty on this snapshot (DEPARTURES D1); its
  content is carried by G0B_DERIVE2, G0B_FIXED and G0B_HORIZON.
- **ZBS2 Q1 / FPC1 A6:** the phantom is the conserved charge; the corrected composite and flux are
  the ones used here.
- **CSD1 / FLD1 / COL1 / R6CONV:** the 1-7 % (S-seed) and 2-12 % (S-cos) delivery, the per-cell
  `C_law`, the energy ceiling and the 5.41 budget. This lane does not re-run the 2400-shell device.
- **FDP1 A1/A2, DJN1, CARLS 2026-12-10 decisions:** transfer forbidden relative to free-falling
  matter; U-shape not a held state; the dynamic join; 5.41 free and G0b NO-GO (PROVEN) on the
  letter. Changing rules 5 or 6 is a new candidate and out of scope.

## 8. What this does and does not say

- **It does not reopen G0b.** The best cell in the whole record delivers `0.12076` of `C_law`
  (canonical; `0.10930` alt), 8.281x / 9.149x short of the frozen target and 2.111x / 2.980x short
  even of the charitable reading. The benchmark is 11.669x / 12.870x short.
- **It locates the failure.** The identity is not the problem; the donors are not the problem; the
  energy is not the problem. The integrated flux is: the S-seed flow delivers `0.486-0.492 M_b` of
  charge at `z = 0` (canonical; `0.486-0.492` alt) and the S-cos flow `0.866-0.877 M_b`, nearly
  **constant across the grid**, while the law's phantom at `R_3` demands `7.23-28.45 M_b`
  (canonical; `7.99-31.33` alt). The delivery does not grow with the demand; that is why `D_3` falls
  with mass. The best cell delivers `0.8769 M_b` of the `7.26 M_b` demanded (`D_3 = 0.12076`).
- **It confirms the corrected sign.** A lane that used the old ZBS2 sign would find an even smaller
  delivered fraction (the slipped-sign boundary flux is 0.35-0.43 of the corrected one), i.e., the
  erratum moves the bookkeeping in the right direction but cannot close a magnitude gap of 8-13x.
- **It is scoped.** The identity is verified on the smooth witness and on the record's stored S-cos
  histories; the multistream caustic is represented by the narrowest stored band's net flux (the
  `w = 0.10` band gives corrected ratios `0.897-0.960` median `0.9106`, and `w = 0.20` gives
  `0.805-0.836` median `0.8270`; DEPARTURES D4). No new 2400-shell run, no Boltzmann run, no Lean
  formalisation of the calculus, no gate regrade.

## 9. Remaining open steps (named)

1. **A flow solution with `D_3 >= 1`** (or >= the charitable 0.397-0.454 at the benchmark) inside
   `R_3`: none exists in the record; the measured best is 0.121. This is the step that would move
   G0b, and it is a different dynamical member, not a re-reading.
2. **An independent 2400-shell S-cos run at `log10 M_b = 10.75`, `z = 0.3`**: CSD1's S-cos grid has
   9, 10.45 and 11.5 only; the benchmark here is bilinear interpolation (DEPARTURES D3).
3. **Post-crossing / multistream dynamics behind `R_3`**: the record's independent-shell equation is
   exact only up to the crossing; the continuation is open (COL1, FLD1's own caveat).
4. **Spatial donor assignment across overlapping hosts** (CLOSURE section 1 step 4): this lane does
   the aggregate debit only; the per-volume overlap budget is the next lane.
5. **A Lean/analytic formalisation of the identity** with the corrected composite: this lane's K1-K3
   are sympy/numerical; FPC1 A6's `xi_conservation_covariant` is the cited Lean identity, not
   re-proved here.
6. **A derivation of 5.41**: remains FITTED; G0B_FIXED's rank argument and G0B_HORIZON's look-elsewhere
   count stand; a fit to 5.41 never establishes transport.

## 10. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX
python3 g0bf_identity.py            # K1,K2,K3,C1,C2                      exit 0
MUTATE=1 python3 g0bf_identity.py   # slipped sign caught                 exit 1
python3 g0bf_cosmo.py               # K4-K9,K10,K11,K12C0 + results JSON  exit 0
MUTATE=1 python3 g0bf_cosmo.py      # M1/M2 caught                        exit 1
python3 g0bf_verify.py              # V1-V4 independent path              exit 0
MUTATE=1 python3 g0bf_verify.py     # V1 slipped sign caught              exit 1
python3 make_numbers.py             # final JSON + hashes + verdict
```

Read-only inputs: `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/*.json` (S-cos
`_A11.3` and S-seed), `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json`, and the record
files pinned in `SOURCES.md`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
