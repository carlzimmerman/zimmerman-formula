# QW6_EPOCH_BBN_AUDIT — REPORT

**Lane QW6_EPOCH_BBN_AUDIT (neon #1), wave 2026-12-12.** Criteria
`FROZEN_CRITERIA.md` committed alone as **51d854b0ca** before any script, number or capture
existed in this folder. Run: `python3 -B qw6_epoch_bbn.py` (4.6 s, exit 0); independent
controls `python3 -B twins/controls/check_epoch.py` (exit 0, 7/7 PASS); twins
`python3 -B twins/run_twins.py` (exit 0, 3/3 fail as required). Read-only refs, no network.
Footings never pooled; `kappa = 1/2`, the share `5.41` and `L*` are FITTED; adopts nothing;
changes no gate word.

## 1. Verdict

**BLOW-UP CONFIRMED (numbers, p_min).** The Epoch.lean stiff-carrier term at constant
`mu = 198/Mpc` exists exactly as `(K D/(c mu))^2 a^-6`, is positive, and is not removable by a
vacuum refit. On the record's B2 background it gives

| quantity (H_A, record B2 + first-principles radiation) | value |
|---|---|
| `Omega_stiff,0` | **6.852053366514e-14** |
| `Omega_r,0` | 9.2074657657985476e-5 |
| `R_0 = rho_stiff/rho_rad` today | 7.4418450644326418e-10 |
| `R(z=3e8)` | **6.697660602640448e7** |
| `Delta N_eff(z=3e8)` (claim's post-e± conversion) | **4.989224458875360e8** |

The claim's printed `6.8e7` is **APPROXIMATE**, not exact. Under its own rounded inputs
(`H_0 = 67.74`, `Omega_c = 0.264`, `Omega_r = 9.0e-5`) the formula gives
`Omega_stiff,0 = 6.807501024471553e-14` and `R(3e8) = 6.807501069854893e7`, i.e. the printed
`6.81e7` to its three digits; on the record's B2 background the exact value is **6.6977e7**,
1.5 % lower. The figure is not wrong: the sign, the `a^-6`, the order of magnitude and the
BBN kill are all right.

The claim's threshold `p_min = 1` is **REFUTED** as the exact minimum. The exact roots are

| anchor | `p_min` | carrier exponent `n = -6 + 2 p_min` |
|---|---|---|
| A-frozen, `z_BBN = 3e8`, `Delta N_eff` post-e± | **0.5720121695605460** | **-4.855975660878908** |
| A-1MeV, `a_BBN = 2.35e-10`, `g_* = 10.75` (L84) | **0.6188596588144082** | **-4.762280682371184** |
| A-D, `a_BBN = 3.36e-9` (L84 D bottleneck) | 0.5668962210825699 | -4.866207557834860 |

Both footings give **bit-identical** `p_min` (the stiff term carries no `a0`). The strictest
(record 1 MeV) root is the word-bearing one: **`p_min = 0.6188596588144082`**. The claim's
`p >= 1` is a sufficient condition, not the exact minimum; the true minimum is below 1, so the
record's N1 candidate `p = 3/2` passes with ~17 orders of margin. The blow-up exists; constant
`mu = 198/Mpc` is excluded; a milder evolution than the claim assumed already saves it.

## 2. The exact coefficient and its provenance

In the record's Lean units (`c = 1`), `FPC1_A10.lean` defines
`f(q) = mu^2 (q-1)^2/(2K)`, `Lred = N a^3 f(tau'/N)`, `q = tau'/N`. By the chain rule:

- `n = dL/dtau / a^3 = f'(q) = mu^2(q-1)/K`; `D = a^3 n = mu^2 a^3 (q-1)/K`, so
  `q - 1 = K D/(mu^2 a^3)` (the record's `clock`/`conserved`, `Expansion.lean`);
- `p = dL/da / (3 a^2) = f(q) = K D^2/(2 mu^2 a^6)` (`Tensor.lean` `pressure = stiff`);
- `eps = -dL/dN / a^3 = q f' - f = D/a^3 + K D^2/(2 mu^2 a^6)` (`Tensor.lean` `content`);
- `3H^2 = Lambda + 2K[(B+D)/a^3 + stiff]` (`Expansion.lean` `background`), and at `a = 1`
  `3H_0^2 = Lambda + 2K(B+D) + (K D/mu)^2` (`Epoch.lean` `load`, `today`).

Thus `2K rho_stiff = (K D/mu)^2 a^-6` exactly, with `rho_stiff = pressure` (w = +1) and
`rho_stiff > 0` (`stiff_pos`). Restoring `c` in the physical Friedmann equation
(`2K rho/c^2`) gives the coefficient **`(K D/(c mu))^2 a^-6`**; this is the c-restored form used
for every number below. The sympy checks in `qw6_epoch_bbn.out` section 1 are literal zeros:
`eps - (D/a^3 + K D^2/(2 mu^2 a^6)) = 0`, `2K p - (K D/mu)^2 a^-6 = 0`, the `Epoch.lean` load
identity `= 0`, and the c-restored form `= 0`. The provenance is the conserved quadratic clock
charge, and `Certificate.lean`'s `sameAction` / `noVacuumRefit` certify that the background is
the same action (no vacuum refit can cancel the term). **Word: PROVED MODULO the c-restoration
(scope: the record's action and its stated reduction; the physical-units step is named, not
derived).**

The identification `2K D = 3 H_0^2 Omega_c` (D is the dark charge; the `5.41` share is FITTED)
then gives `Omega_stiff,0 = (3/4) Omega_c^2 (H_0/(c mu_0))^2`. The B2 fit gives
`omega_c/omega_b = 5.4095831638`, the record's fitted share `5.41` to 0.008 %; the lane uses
`Omega_c = omega_c/h^2` from the B2 JSON, not the rounded 0.264.

## 3. The magnitude, both footings, and the 1e-12 rule

Three hypothesis sets, printed separately and never pooled:

| set | `Omega_stiff,0` | `Omega_r,0` | `R_0` | `R(3e8)` | `Delta N_eff(3e8)` |
|---|---|---|---|---|---|
| **H_A** B2 + first-principles radiation | 6.852053366514e-14 | 9.207465765799e-5 | 7.441845064433e-10 | **6.697660602640e7** | 4.989224458875e8 |
| **H_B** B2 + record BOLTZ2 radiation (`omega_g = 2.4697e-5`) | 6.852053366514e-14 | 9.195270933745e-5 | 7.451714490943e-10 | 6.706543086559e7 | 4.995841202938e8 |
| **H_C** claim's rounded inputs | 6.807501024472e-14 | 9.0e-5 | 7.563890027191e-10 | 6.807501069855e7 | 5.071046870925e8 |

`H_A` is the word-bearing set (first-principles `T_CMB`, `N_eff`). `H_B` is the record's
committed recombination background, the one that prints `z_rec = 1089.3402189807564`. The 0.13 %
difference between their `Omega_r` values moves `R(3e8)` by 0.13 % and `p_min` by 4e-5; it is a
hypothesis-set difference, reported, never averaged.

**The 1e-12 rule.** The closed form and the direct density evaluation
(`rho_stiff = K D^2/(2 mu^2 a^6)` over `rho_rad = Omega_r rho_crit c^2 a^-4`, at
`a = 1/(1+z)`, with `D` from `2K D = 3H_0^2 Omega_c`) agree to **1e-80 relative or better** at
z = 0, z_rec, z_eq and z = 3e8 on both H_A and H_B (the capture prints the per-row differences;
the worst is `1e-89` from the Decimal 90-digit path, i.e. at the arithmetic floor). The 1e-12
line is therefore met by a wide margin. This is an arithmetic statement under the stated
constants, not a claim that `G`, `T_CMB` or `N_eff` are known to 1e-12.

**Both footings.** The stiff term contains no `a0`. With the same `(h, Omega_c, Omega_r, mu_0)`
the canonical `a0 = 9.3603e-11` and alt `a0 = 1.1312e-10` columns give the same `R_0`, `R(z)`
and `p_min`: an identity by construction, printed in both columns, never averaged (as in the
record's L84 and QW5_BOLTZ2 statements). If the record's closure
`a0 = c H_Lambda/Z`, `Z = sqrt(32 pi/3)`, flatness and the B2 `omega_b, omega_c, Omega_r` are
imposed, each footing fixes its own `h`:

| footing | `h` | `Omega_Lambda` | `Omega_stiff,0` | `R_0` |
|---|---|---|---|---|
| canonical | 0.6740783123174683 | 0.6845372856055804 | 6.852053321783376e-14 | 7.441845064433e-10 |
| alt | 0.7730547195486665 | 0.7601452779160842 | 5.209799035538878e-14 | 7.441845064433e-10 (**identical**) |

The canonical closure reproduces the B2 `h = 0.6740783101172539` to **3.3e-9 relative** (a
control, K4). The alt closure gives `h = 0.7730547`, `Omega_stiff,0 = 5.209799e-14`, and the
same `R_0` because `Omega_stiff ∝ h^-2` while `Omega_r ∝ h^-2` — the cancellation is exact to
`1e-89` and is never used to average the absolute columns. The canonical F-closure
`Omega_stiff,0 = 6.852053321783e-14` differs from the H_A table's `6.852053366514e-14` in the
11th digit because the F-closure `h` differs from the B2 `h` by 3.3e-9; H_A uses the B2 `h`
directly. If instead `H_0` is held at the B2
value and only `Omega_Lambda` floats, the alt footing requires `Omega_Lambda = 0.99976`,
`Omega_m = 2.39e-4`, which is incompatible with the B2 `omega_m = 0.31537`; that branch is not a
viable cosmology and is not used (D4). The absolute alt `Omega_stiff,0 = 5.209799e-14` is
reported as its own column, not pooled with the canonical 6.852053e-14.

**The figure word.** `6.81e-14` is **EXACT under the claim's own rounded hypothesis set**
(`6.807501024471553e-14`) and **APPROXIMATE relative to the record's B2 background**
(`6.852053366514044e-14`, 0.65 % higher). `6.8e7` is **APPROXIMATE**: exact to the claim's
three printed digits under its own inputs (`6.8075e7`), but the record-background exact value is
`6.697660602640e7`, 1.5 % lower. Neither figure is wrong; neither is record-exact.

**Thermal sensitivity (indicative, no word).** At `T(3e8) = 70.46 keV` a free Fermi gas gives
`rho_e+/rho_gamma = 0.06105`, lowering `R(3e8)` to `6.464367606589e7` (3.5 % below the record's
`a^-4` convention). This is not a full thermal history (it uses `T_gamma = T_CMB(1+z)` and a
free gas) and carries no word; it does not move the verdict.

## 4. `p_min` and the boundary values

The frozen substitution is `(K D/(c mu_phys))^2 a^-6` with
`mu_phys(a) = mu_0 a^-p`, i.e. `R(z;p) = R_0 (1+z)^{2-2p}`, `R_0 = Omega_stiff/Omega_r`. The
`|Delta N_eff| < 0.1` floor gives, per anchor, `R_max`; the exact root is
`p_min = 1 - ln(R_max/R_0)/(2 ln(1+z_BBN))`, solved by mpmath at 90 digits and by bisection
(the two agree to `< 4e-31`; capture section 7). The anchor table:

| anchor | `R_max` | `z` | `p_min` | `n = -6+2p_min` |
|---|---|---|---|---|
| A-frozen `z=3e8` | 0.01342425192100937 | 3.0e8 | **0.5720121695605460** | -4.855975660878908 |
| A-1MeV `a=2.35e-10` | 0.01627906976744186 | 4.255319147936e9 | **0.6188596588144082** | -4.762280682371184 |
| A-D `a=3.36e-9` | 0.01627906976744186 | 2.976190466190e8 | 0.5668962210825699 | -4.866207557834860 |

The record's own L84 rows supply the 1 MeV and D-bottleneck anchors; the claim's `z=3e8` is the
third. The strictest root is `0.6188596588144082` (1 MeV). At `p = p_min(frozen)` the A-frozen
row gives `Delta N_eff = 0.1` exactly, but the 1 MeV row gives `0.7983`; that is why the strict
root is higher. At `p = p_min(strict)` the 1 MeV row gives `0.1` exactly and the `z=3e8` row
gives `0.01606`. Both footings give both roots identically (no `a0` enters), so the per-footing
columns are the same two exact numbers, printed separately and never pooled:

| footing | `p_min` A-frozen `z=3e8` | `n` A-frozen | `p_min` A-1MeV | `n` A-1MeV |
|---|---|---|---|---|
| canonical `a0 = 9.3603e-11` | 0.5720121695605460 | -4.855975660878908 | 0.6188596588144082 | -4.762280682371184 |
| alt `a0 = 1.1312e-10` | 0.5720121695605460 | -4.855975660878908 | 0.6188596588144082 | -4.762280682371184 |

Boundary and record candidates (H_A):

| `p` | `R(3e8)` | `Delta N_eff(3e8)` | `R(1MeV)` | `Delta N_eff(1MeV)` |
|---|---|---|---|---|
| **0** constant `mu` (MKV1 benchmark) | **6.697660602640e7** | **4.989224458875e8** | 1.347550034302e10 | 8.277807353569e10 |
| **1** the claim's threshold | 7.441845064433e-10 | 5.543582695127e-9 | 7.441845064433e-10 | 4.571419111009e-9 |
| **3/2** N1 (`mu_eff^2 ∝ rho_c ∝ a^-3`) | 2.480615013209e-18 | 1.847860892216e-17 | 1.748833590142e-19 | 1.074283491087e-18 |
| `p_min` (frozen) | 0.013424251921 | 0.1 | 0.129960739571 | 0.798330257366 |
| `p_min` (strict 1 MeV) | 0.002155889015 | 0.016059658503 | 0.016279069767 | 0.1 |

At `p = 3/2` the carrier-term exponent is exactly `-6 + 2(3/2) = -3`: the N1 amplitude-weighted
candidate turns the stiff `a^-6` into the dust scaling `a^-3` that neon 01 claims, and the table
confirms it passes with ~16 orders of margin. At `p = 1` the exponent is `-4` (radiation-like)
and `R` is constant; at `p = 0` it is `-6` and `R` grows as `(1+z)^2`.

**`p = 0` is excluded by 9.7 orders in `R` and 9.7 orders in `Delta N_eff`** (4.99e8 against
0.1 = 4.99e9× the floor). `p = 1` passes with 1.8e7 margin in `R`; `p = 3/2` passes with
~5.4e15 margin. The record's N1 candidate is safe; the claim's own `p >= 1` is not the exact
minimum. **Word: REFUTED for the `p_min = 1` threshold; DERIVED (H_A + A-1MeV) for the exact
0.6188596588144082; PROVED MODULO the frozen substitution for the scaling
`a^{-6+2p}`.** The full N1 action derivation is not attempted: the substitution
`mu -> mu_0 a^-p` is the claim's own background reading, and the N1 charge normalization is
OPEN (D5).

## 5. CMB equality and `z_rec`: which epoch kills constant `mu`

On H_A, matter-radiation equality is `z_eq = 3424.162252219050`. At `p = 0`:

| epoch | `R` at `p=0` | `Delta N_eff` (A-frozen) | verdict at equality alone |
|---|---|---|---|
| `z_eq = 3424.16` | 8.730576502762e-3 | 0.06503585119 | **passes** `< 0.1` |
| `z_rec = 1089.34021898` | 8.847176430573e-4 | 0.00659 | passes |
| `z = 3e8` | 6.697660602640e7 | 4.989224458875e8 | **fails by 4.99e9×** |

So constant `mu` is **not** killed at CMB equality by the `|Delta N_eff| < 0.1` line: it is
already 0.87 % of radiation at equality, which is small enough to pass that floor, and 0.088 %
at `z_rec`. The kill is at **BBN**, where the `a^-2` growth has made it 6.7e7 times radiation.
This is the honest refinement of the claim: the blow-up is real and fatal, but its fatal epoch
is BBN, not equality. The stiff-radiation equality (`R = 1`) at `p = 0` is `z = 36656.23` (the
neon's rounded 3.636e4); at `p = p_min(frozen)` it moves to `z = 4.615595343813e10`, before BBN,
which is the structural meaning of the bound. The record's `z_rec = 1089.3402189807564` is
reproduced by the record's own committed recombination module in control K3 (exact against its
JSON; 2.0e-7 relative against the frozen 1089.34 anchor).

## 6. Controls and twins

Controls (`twins/controls/check_epoch.py`, separate code path, all PASS, exit 0):

| check | measured | line | result |
|---|---|---|---|
| K1 coefficient chain | e1=e2=e3=e4=0 | literal zero | **PASS** |
| K2 `Omega_stiff` two paths (H_C) | 6.8075010244715532e-14 vs 6.8075010244715532e-14, rel 1e-80 | <=1e-12 | **PASS** |
| K2 claim printed `6.8075e-14` | rel 1.5049e-7 | <=5e-6 (5-digit printing) | **PASS** |
| K3 `z_rec` | module 1089.3402189807564; JSON 1089.3402189807564; anchor rel 2.0102e-7 | exact vs JSON, <=2 % vs 1089.34 | **PASS** |
| K4 `R(3e8)` H_A direct vs closed | rel 9e-80; H_C vs 6.81e7 rel 3.67e-4 | <=1e-12 / <=5e-4 | **PASS** |
| K5 footing cancellation | `R_0` can vs alt rel 1e-79 | <=1e-12 | **PASS** |
| K6 `p_min` independent bisection | 0.5720121695605460 vs JSON 0.5720121695605460 | <=1e-12 | **PASS** |
| K1-K6 together | 7/7 | — | **ALL PASS** |

Twins (`twins/run_twins.py`, exit 0; each twin exits 1 and prints `FAILS AS REQUIRED`):

| twin | mutation | measured | failed criterion |
|---|---|---|---|
| T1 `signflip` | `a^{-6-2p}` | `p_min = -0.5720121695605460`; its `p=0` row still gives `R = 6.697660602640e7`, `Delta N_eff = 4.989224458875e8` | `p_min` outside (0,1); `p=0` still fails |
| T2 `drop_a6` | `a^-4` | `R = 7.441845064433e-10`, `Delta N_eff = 5.543582695127e-9` | the frozen term is `a^-6`; true `R = 6.697660602640e7`, 16.95 orders above the mutant |
| T3 `p0` | constant `mu` asserted safe | `R = 6.697660602640e7`, `Delta N_eff = 4.989224458875e8` | 4.99e9× the floor; `R > 1` |

A twin that passed would have falsified the criteria; none did. Two criteria-text defects were
found and are recorded in `DEPARTURES.md` (D1: the K2 line was phrased as a 1e-12 match to a
5-digit printed figure, which is impossible; the control grades the printed precision and the
two exact paths separately. D2: the criteria said the dropped-`a^-6` twin is "15 orders" below;
the measured value is 16.95 orders).

## 7. First kill

No audit kill fired: the coefficient chain, the 1e-12 double path, the `z_rec` control and both
footings all pass. **The claim's own kill fires**: at constant `mu` the BBN row
`R(3e8) = 6.697660602640e7` is `4.99e9` times the `|Delta N_eff| < 0.1` floor, and
`Delta N_eff = 4.989224458875e8`. The first non-claim failure is the claim's exact threshold:
`p_min = 1` is not the minimum; the exact roots are 0.5668962211 (D bottleneck), 0.5720121696
(`z=3e8`) and 0.6188596588 (1 MeV). The strictest exact root is **0.6188596588144082**; the
`p >= 1` statement is sufficient but not exact.

## 8. What this lane does not claim

- It does not derive the N1 action's background. The substitution `mu -> mu_0 a^-p` and the
  resulting `a^{-6+2p}` scaling are the claim's own reading; a full N1 variation (charge
  normalization, the `rho_c` background, and the pressure) is **OPEN**.
- It does not compute a full BBN network or a thermal `e±` history. The `Delta N_eff` conversion
  is the record's (L84) plus the post-e± convention; the `e±` row is indicative.
- It does not claim the `6.8e7` figure is exact on the record background; it is 6.6977e7 there.
- It does not claim `p_min = 1`; that statement is REFUTED as exact.
- It does not pool the footings: the alt closure `h = 0.7730547` and the alt absolute
  `Omega_stiff,0 = 5.209799e-14` are printed beside the canonical column, and the identical
  `R_0`/`p_min` is stated as an identity, not as an average.
- It does not change any gate word, adopt the N1 mechanism, or regrade G14.

## 9. Remaining open steps, named

1. **The N1 background derivation.** Vary the N1 action (canonical Madelung kinetic term,
  `mu_eff^2 ∝ rho_c`) on flat FRW and derive the exact `mu_eff(a)`, the clock charge and the
  stiff-term scaling. This lane audits the claim's substitution, not N1's action.
2. **The `p` value the record actually wants.** The exact threshold is anchor-dependent
  (0.5669-0.6189); the record should choose which BBN anchor (1 MeV, 0.07 MeV, or `z=3e8`) is
  its standard, and whether the `Delta N_eff` conversion is post-e± or L84's `g_* = 10.75`.
3. **A full thermal `e±` history at `z=3e8`.** The indicative row is 3.5 % below the `a^-4`
  convention; a proper entropy-conserving history would pin the exact `R` to the 1e-3 level.
4. **The `5.41` vs `5.409583` difference.** The B2 fit's `omega_c/omega_b` is 5.409583, the
  record's FITTED share is 5.41; the 0.008 % difference in `Omega_stiff` is below every
  threshold here but should be stated whenever the share is used in a stiff-term number.
5. **The alt footing's `h = 0.7730547`** under the B2 densities (or its `Omega_m = 2.39e-4`
  under fixed `H_0`) is a cosmology-level consequence of the alt `a0`; it is reported, not
  resolved. The record's alt column is not a viable B2 cosmology on the fixed-`H_0` reading.

## 10. Hypotheses printed

`T_CMB = 2.7255 K`, `N_eff = 3.046`, `f_nu = (7/8)(4/11)^(4/3) = 0.2271073176602390`
(stated, standard); flat FRW, GR; B2 `h = 0.6740783101172539`,
`omega_b = 0.022356930725653812`, `omega_c = 0.12094167604861616`
(`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json`, pin 215ea5a0);
`G = 6.67430e-11`, `hbar = 1.054571817e-34`, `k_B = 1.380649e-23`, `c = 299792458`,
`Mpc = 3.0856775814913673e22 m`; `mu_0 = 198/Mpc` (MKV1 conditional benchmark);
`Omega_stiff,0 = (3/4) Omega_c^2 (H_0/(c mu_0))^2` with `2K D = 3H_0^2 Omega_c`; the record's
FITTED share `5.41` (B2 gives 5.409583); `Delta N_eff < 0.1`; anchors `z=3e8`, `a=2.35e-10`,
`a=3.36e-9` (L84), and `z_rec = 1089.3402189807564` (QW5_BOLTZ2). The `p`-scaling
`R(z;p) = R_0 (1+z)^{2-2p}` is the frozen substitution; the rest of the N1 action is not used.
Both footings: canonical `a0 = 9.3603e-11`, alt `a0 = 1.1312e-10 m/s^2`, never pooled.

## 11. Files

`FROZEN_CRITERIA.md` (51d854b0ca); `qw6_epoch_bbn.py` -> `qw6_epoch_bbn.out` (163 lines, exit 0),
`QW6_EPOCH_BBN_AUDIT_results.json`; `twins/controls/check_epoch.py` -> `twins/controls/controls.out` (exit 0,
7/7 PASS); `twins/T1_signflip.py`, `twins/T2_drop_a6.py`, `twins/T3_p0.py` -> `twins/*.out`,
`twins/*.json`; `twins/run_twins.py` -> `twins/twins.out` (exit 0, 3/3 fail as required);
`DEPARTURES.md`; `SOURCES.md`; this report. Scratch (`_scratch/`) is not committed. Run order:
criteria commit, main script, controls, three twins, twin runner.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
