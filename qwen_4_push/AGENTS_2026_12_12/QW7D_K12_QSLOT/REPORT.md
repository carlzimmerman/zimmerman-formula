# QW7D_K12_QSLOT — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12.
Criteria frozen and committed ALONE first (`FROZEN_CRITERIA.md`, `94b4657039`), not edited after the run.
Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, the share 5.41 and
L* are FITTED; footings are never pooled.

## 0. The words

| item | word | exact content |
|---|---|---|
| **Part A (K12), the (D1) fix** | **D1 DISCHARGED** | the record member's own magnitudes `k1 = 1`, `k2 = 1/8` (S\*, `e = 0`), `k1 = 4` (A4 corner), `k1 = 133/8` (graded `e = 1/5`), `k2 = 1/8` everywhere; `H_red = diag(1, 8) != I`; `SymmetriserExists` instantiated at THOSE rationals in `QW7D_K12.lean`; positivity proved for the WHOLE class; the kill condition did not fire and cannot (analytic theorem) |
| **Part B (QSLOT), the (D2) fix** | **D2 NEGATIVE** | S7 reproduced (`max|dF/dQ| = 1.27e-3 .. 1.54e-3`, six cells); `W'(p)` identified as the Q-slot (charge) Euler-Lagrange residual; the Q-enforced re-solve gives `max|W'(p)| = 0` but a `MemberBalance` residual of exactly `-1.000000` (1.0e9 x the 1e-9 line); the balance-enforced re-solve has NO member in the record's class (the branch from `C(U)=0` collapses to `C = -1` at `u = 392.3950`, `Delta u = 0.0418`); the only exact balance member is the void `C = Q = -1`, `T = 1+Q = 0` |
| premise count | **13 -> 13** | master 9 -> V2 draft 13 -> 13 after this lane. The `hSymmetriser` drop is now GENUINE (a theorem at the record's numbers); the `hbal` drop is REFUSED with a proof; no premise added, none removed by Part B. See §3 |

No first kill fired: the frozen kill condition ("if either magnitude is <= 0 on the record's member,
D1 closes NEGATIVE") was checked on the 768-state frozen class (0 states killed) and then answered
analytically for every admissible state (`QW7D.k1_class_pos`, `QW7D.k2_class_pos`), so it cannot fire.

## 1. Part A — K12: the record member's OWN symmetriser magnitudes, then the discharge at them

### 1.1 The constants, and only the record's sources

| symbol | value | source (read-only, sha256 in `qw7d_anchors.out`) |
|---|---|---|
| `a`, `H_l`, `Q0` (S\*) | `1/2`, `2`, `4/5` | `QW5_J_FORM/qw5jf_form.py` L53 `SSTAR`, PARSED as an AST with `F = fractions.Fraction` |
| `a`, `H_l`, `Q0` (A4) | `2`, `1/2`, `5/4` | same file L54 `A4W` |
| the class | `a, H_l in {1/2, 2}`, `Q0 in {4/5, 5/4}` (64 corners) | same file L56 `GRID` |
| `eta` | `10, 100, 1000, 10000`; and the member's own `1.812092044242` (canonical) / `1.648372800` (alt) | same file L63 `ETAS`; `QW5_CARRIER_STATIONARY_results.json` `cells[*].eta` |
| `e` | gated `{0, 1/20, 1/5}`; reported `1.96e-8` | `QW5_J_DERIVE/FROZEN_CRITERIA.md` L171-L173 (`e in {0, 1.96e-8, 0.05, 0.2}`) |
| `sigma_E`, `K` | `1`, `1` | `qw5jf_form.py` L73 `par()`: `SYM["sE"]: sp.Integer(1)`, `SYM["K"]: sp.Integer(1)` |
| the formulas | `k1 = 2a + e eta^2/(H_l Q0^2)`, `k2 = sigma_E/(8K)` | `QW5_J_FORM/scripts/QW5_J_Form.lean` `kinG` (+ docstring L11, L123); `qw5jf_form.py` L125-L127 |

Nothing is typed by hand into the arithmetic: the constants are parsed from the record's own source,
`sigma_E`/`K` are parsed from `par()`, and the repair set from the record's frozen criteria.

### 1.2 The frozen data (exact rationals, `qw7d_k12.out`)

| state | `k1` | `k2` | `H_red = diag(1/k1, 1/k2)` |
|---|---|---|---|
| **S\*** (`a=1/2, H_l=2, Q0=4/5, e=0, eta=10, sigma_E=K=1`) | **1** | **1/8** | `diag(1, 8) != I` |
| **A4 corner** (`a=2, H_l=1/2, Q0=5/4, e=0`) | **4** | **1/8** | `diag(1/4, 8) != I` |
| S\*, graded `e=1/5`, `eta=10` | **133/8** | **1/8** | `diag(8/133, 8)` |
| S\* / A4 at the member's own eta `1.812092044242`, `e=1/5` | `1.513074621375853` / `4.840621459662198` | `1/8` | (floats, labelled; footings SEPARATE) |
| S\* / A4 at the member's own eta `1.648372800` (alt footing), `e=1/5` | `1.424552013654915` / `4.695586019172213` | `1/8` | (floats, labelled; never pooled with canonical) |

The 768-state gated scan (64 corners x 4 eta rungs x 3 `e` values):

- `min k1 = 1` (at `a = 1/2`, `e = 0`), `max k1 = 62500004` (at `a = 2`, `H_l = 1/2`, `Q0 = 4/5`,
  `e = 1/5`, `eta = 10000`: `4 + (1/5)*1e8/(1/2*(4/5)^2)`);
- `k2 = 1/8` at every state;
- **states with `k1 <= 0` or `k2 <= 0`: 0 of 768**;
- reported, not gated: at the Row-S admissible `e = 1.96e-8`, `min k1 = 78125049/78125000`
  (`~1.0000000128`), `max k1 = 10.125`.

**Residuals.** (i) The record's own printed values are reproduced EXACTLY: `qw5jf_form.json`
`S3.numbers["S*"].k1 = "1"` and `["A4corner"].k1 = "4"` against the lane's rationals, deviation `0`;
`k2 = "sigma_E/(8*K)"` at `sigma_E = K = 1` is `1/8`, deviation `0`; the record's committed Lean theorems
`kinG_Sstar = diag(-1,0,0,-1/8)` and `kinG_A4corner = diag(-4,0,0,-1/8)` are both present at those
hashes. (ii) `fractions.Fraction` vs `sympy.Rational`, the whole 768-state table: residual `0`.

### 1.3 The Lean instantiation at THOSE numbers (`QW7D_K12.lean`, 20 theorems, all `[propext, Classical.choice, Quot.sound]`)

The record's constants are `def`s with their source printed in the docstring; `k1Rec`, `k2Rec` are
defined BY the two formulas; `k1Rec_value : k1Rec = 1`, `k2Rec_value : k2Rec = 1/8`, `k1A4_value : 4`,
`k1Graded_value : 133/8` are PROVED by `norm_num`; then

- `symmetriser_record : SymmetriserExists := symmetriser_exists_of_pos k1Rec k2Rec ...` — the closed
  term's witnesses are `k1Rec` and `k2Rec`, i.e. the record's own constants plugged into the record's
  own formula (PROVED equal to `1` and `1/8`, not `1 1`; the term is not reducible to the numerals,
  which is exactly why `k1Rec_value`, `k2Rec_value` and `Hrec_value` exist);
- `symmetriser_A4` at `4, 1/8`, `symmetriser_record_graded` at `133/8, 1/8`;
- `Hrec_value : Hrec = diag(1, 8)` and **`Hrec_ne_one : Hrec != 1`** — the audit's finding answered by a
  theorem: the discharge is not the `H = I` dodge;
- `Hrec_mul_Grec : Hrec * Grec = -1` (from `QW5JF.Hred_mul_Gred`) and `Hrec_posDef`
  (from `QW5JF.Hred_posDef`) — the record's own construction, at the record's own numbers;
- `k1_class_pos`, `k2_class_pos` — positivity for EVERY admissible state (`a > 0`, `e >= 0`,
  `H_l > 0`, `Q0 != 0`, `sigma_E > 0`, `K > 0`), so the kill scan is not the argument;
- `k1_zero_not_posDef` and `k2_zero_not_posDef` — the kill condition WITH TEETH: at `k1 = 0` or
  `k2 = 0` the reduced symmetriser is not positive definite (`1/0 = 0` kills the slot), so the
  instantiation is unavailable there.

`SymmetriserExists` is restated VERBATIM from the master and the build script diffs the normalised
text (`qw7d_anchors.out`: identical).

## 2. Part B — QSLOT: what W'(p) is, and why the balance route is closed

### 2.1 B1 — S7 reproduced (`qw7d_qslot.out` §B1), on the record's own machinery

The six members are rebuilt with `QW5_CARRIER_STATIONARY/scripts/qw5cs_common.build_member`
(imported READ-ONLY; QW5_INNER_MATCH's frozen construction, the record's own `Q_rec`), and
`max|dF/dQ| = max|W'(p)|` is evaluated over `[0, U]` with a golden-section refinement of the argmax:

| cell | lane `max|W'(p)|` | record `S7` (print) | `S2 max|R4|` (lane / record) | `S3a` (lane / record) |
|---|---|---|---|---|
| c\|canonical | 1.489777861e-03 | 1.489777e-03 | 1.154632e-14 / 1.155e-14 | 2.842171e-14 / 2.842e-14 |
| m\|canonical | 1.542354906e-03 | 1.542352e-03 | 1.154632e-14 / 1.155e-14 | 2.842171e-14 / 2.842e-14 |
| p\|canonical | 1.434443304e-03 | 1.434443e-03 | 1.154632e-14 / 1.155e-14 | 2.842171e-14 / 2.842e-14 |
| c\|alt | 1.303125416e-03 | 1.303125e-03 | 9.658940e-15 / 9.659e-15 | 2.842171e-14 / 2.842e-14 |
| m\|alt | 1.334637629e-03 | 1.334638e-03 | 9.769963e-15 / 9.770e-15 | 2.842171e-14 / 2.842e-14 |
| p\|alt | 1.272177386e-03 | 1.272176e-03 | 9.547918e-15 / 9.548e-15 | 2.842171e-14 / 2.842e-14 |

S2 and S3a reproduce to relative `0.00e+00` on all six cells. S7 reproduces to `5.8e-07 .. 2.0e-06`
relative: 4/6 cells inside the frozen `1e-6` line, 2/6 just outside. **The cause is the record's own
numbers, not this lane's:** `max|W'| = max|p|/(1-max|p|)` exactly, and that identity evaluated at the
record's own `S6.p_absmax` reproduces the lane's values to `<= 9.57e-08` on all six cells — the record's
printed `S7` is `5.8e-07 .. 2.0e-06` BELOW the maximum implied by its own `S6` (S7 is a node sample,
S6 a maximum). Reported in full in `DEPARTURES.md` D3; no threshold moved; nothing below uses the 7th
digit.

**The S7 fact stands: the record's member is NOT stationary under a variation of `Q`** —
`max|dF/dQ| = 1.27e-3 .. 1.54e-3`, six orders above the record's own `1e-9` gate.

### 2.2 B2 — what `W'(p)` is, physically and in the record's own symbols

`F[C,Q] = Int[(C_u)^2/(2 eta^2 u^2) + u^2 W((Q-C)/u^2)]du`, so the slots are
`V2: dL/dC = -W'(p)` and `V3: dL/dQ = +W'(p)`, with `p = (Q-C)/u^2 = K P_r/a0` and
`p/(1-|p|) = a_c/a0 + T/u^2`, `T = 1+Q`. At the member's own `u*` (the argmax):

| cell | `u*` | `C(u*)` | `Q(u*)` | `p(u*)` | `W'(p)` | `a_c/a0 = W' - T/u^2` |
|---|---|---|---|---|---|---|
| c\|canonical | 5.813968 | 2.702150 | 2.752433 | 1.488e-03 | 1.489778e-03 | -0.109522 |
| m\|canonical | 5.837722 | 2.825542 | 2.878023 | 1.540e-03 | 1.542355e-03 | -0.112253 |
| p\|canonical | 5.787434 | 2.572743 | 2.620720 | 1.432e-03 | 1.434443e-03 | -0.106665 |
| c\|alt | 6.433620 | 2.903140 | 2.957008 | 1.301e-03 | 1.303125e-03 | -0.094296 |
| m\|alt | 6.451030 | 2.992959 | 3.048427 | 1.333e-03 | 1.334638e-03 | -0.095946 |
| p\|alt | 6.415828 | 2.815117 | 2.867417 | 1.271e-03 | 1.272177e-03 | -0.092682 |

**Identification.** `W'(p) = dL/dQ = dF/dQ` is the **Euler-Lagrange residual of the Q (charge) slot** —
the force conjugate to the charge, `p/(1-|p|) = a_c/a0 + T/u^2`. The record HOLDS `Q` fixed
(`QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` L72, `QW5CS_RES.out` S7 note), so `V3` is never imposed:
`W'(p) != 0` is the unbalanced charge-sector force the one-field (fixed-charge) treatment leaves
behind. It is the SAME OMISSION CLASS as AG1's G081 V2-4: there the linearized Euler equation dropped
`-delta_rho * dPhi0/dr`, "the standard force of the perturbed density in the equilibrium field"
(`argon_push/AG1_g081_mode_adjudication/FROZEN_CRITERIA.md` L14-L17; MUTATE M2 at L76), the cross term
between the varied field and the held background. Here the cross-coupling is
`d^2L/dCdQ = -W''(p)/u^2` and the dropped one-sided variation is `V3`. **It is not the same term in
the same equation — it is the same structural omission**, and it has the same consequence class: the
held-field treatment selects a solution the full variation does not admit (AG1: the double homology
zero mode was fake; here: the Q-enforced member is not the record's, §2.3).

### 2.3 B3 — re-solve with the Q variation ENFORCED (route 1)

`V3 = 0 <=> W'(p) = 0 <=> p = 0 <=> Q = C`; then `V2/V7` gives `C_uu - 2C_u/u = 0`, and on the record's
Dirichlet class `C(0) = C(U) = 0` this forces `C = 0`, `Q = 0`. A genuine `solve_bvp` run of the coupled
system (4001 nodes, tol 1e-12) returns status 0 with `max|C| = 5.179e-19`. Re-running the frozen checks
on the re-solved member:

| check | value on the Q-enforced member | reading |
|---|---|---|
| S2 (`max|R4|`, inner) | 6.492e-16 | the carrier equation still holds |
| S3a (`max|R4|`, all u) | 6.492e-16 | same |
| S7 (`max|W'(p)|`) | **0.000e+00** | the member IS stationary under a Q variation |
| `MemberBalance` residual | **-1.000000 at every u** | `0 = 1 + 0 + 0`; **1.0e9 x the 1e-9 line** |
| `Q(u_m)` | 0 | the record's `Q(u_m) = 35.1053778` |

**Route 1 fails the balance by exactly 1 and is not the record's member.** The reason both slots cannot
hold at once is exact: `V2` needs `W'(p) != 0` wherever the flux term is non-zero, `V3` needs
`W'(p) = 0`; together they force the constant carrier (and, with the record's Dirichlet data, the zero
carrier), where the balance reads `0 = 1`.

### 2.4 B4 — re-solve with the BALANCE enforced (route 2), on the record's class

`MemberBalance` is identity 3 (`QW7CVA`-proved equivalent, both directions). With `B = u^2 p/(1-|p|)` it
reads `1 + C = u^2 p|p|/(1-|p|)` — so `p >= 0`, `1 + C >= 0`, and `C >= -1` everywhere.

1. **The cap at the origin.** With `C(0) = 0` (the record's Dirichlet origin), `A = (1+C)/u^2 -> infinity`,
   `p -> 1`, `1-|p| ~ u^2/(1+C)`: at `u = 1e-6`, `1e-5`, `3.16e-5` the value `1-|p|` is `0` (p rounds to
   exactly 1); at `1e-4` it is `7.45e-9`; at `1e-3`, `1.000008e-06`; at `1e-2`, `9.998e-05`; at `0.1`,
   `9.804864e-03`; at `0.5`, `0.1715729`. So for ANY member with `C(0) = 0` the frozen `S6` cap
   `|p| <= 1-1e-9` fails on a neighbourhood of the origin, and `W'' = 1/(1-|p|)^2 -> infinity`.
2. **The `C` the balance requires on the record's own member** (its own `p` at each `u`): `-0.999999982`
   at `u = 0.5` (vs the member's `+0.002248`, difference `-1.002248`), `-0.999999739` at `1.0`,
   `-0.999891421` at `10.0`, `-0.999804633` at `22.0` (vs `+33.681259`). The balance demands `C ~ -1`
   and the record supplies `C >= 0`.
3. **The only exact balance member is the void**: `C = -1`, `Q = -1` satisfies `MemberBalance` exactly
   (residual `0`), identity 1 (residual `0`), identity 2 (`|p| = 0 < 1`) and identity 3 (residual `0`),
   with `T = 1+Q = 0`. Its charge is `-1`, not the record's `35.1053778`; its carrier is `-1`, not the
   record's `0` at the faces. It is a model of `StationaryMember`, not a member of the record.
4. **No Dirichlet member exists.** Integrating the balance-enforced system (`D = 1+C`:
   `D_uu - 2D_u/u = -eta^2 D/p`) inwards from the outer Dirichlet face `D(U) = 1`, for
   `D'(U) = s in {0, +-1, +-10, +-100}`, `D` collapses to `0` at `u = 392.395008 +- 0.0418`
   (`U - u = 0.0418` for every `s`, terminal event) and the branch cannot be continued (`D < 0` has no
   real `p`). At large `u` the source is `-eta^2 u^3 sqrt(D) = -1.985e+08` at `u = U`, which is why
   `Delta u ~ 1/sqrt(eta^2 U) = 0.0279`. The only GLOBAL solution of the balance-enforced system is the
   constant void.

**Consequently**: the record's member fails `MemberBalance` by `35.699` (inner piece, `c|canonical` at
`u = 22.425`; `35.322 .. 36.549` across the six cells) to `119.925` (full member, at `u = 112.809`;
`119.925 .. 119.959` across the six) — `~1.2e11` times the `1e-9` line — and no member of the record's
class satisfies the balance to ANY tolerance, not merely to `1e-9`.

### 2.5 B5 — the Lean-dischargeable content (`QW7D_QSLOT.lean`, 11 theorems, all `[propext, Classical.choice, Quot.sound]`)

| theorem | content |
|---|---|
| `balance_algebra` | `MemberBalance` at `u != 0` gives `1 + C = B|B|/(u^2+|B|)` |
| `balance_mul` | and `(1+C)(1-|p|) = u^2 p |p|`, `p = B/(u^2+|B|)` |
| `balance_bound` | under the frozen cap `|p| <= 1/2`: `|1 + C| <= u^2/2` |
| `no_member_balance` | `MemberBalance` on `[u1,u2]`, `0 < u1 < 1`, `|C(u1)| < 1/2`, cap `|p(u1)| <= 1/2` => **False** |
| `no_balance_near_origin` | `ContinuousAt C at 0` and `C(0) = 0` => `exists delta > 0`, no balance member on any `[u1,u2]` with `0 < u1 < delta`, cap |
| `qslot_zero_iff` | `W'(p) = 0 <-> p = 0` (`|p| < 1`) |
| `qslot_and_balance_force_neg_one` | Q slot enforced (`p = 0`) + balance => `C = -1` identically (`T = 0`) |
| `void_balance` (CONTROL) | `C = -1` satisfies `MemberBalance` — it is not `True` and not empty |
| `void_stationary` (CONTROL) | `C = Q = -1` satisfies all three identities of `StationaryMember` |
| `zero_carrier_not_balance` | the Q-enforced member of the Dirichlet class (`C = 0`) FAILS the balance |
| `zero_carrier_residual` | and its residual is exactly `-1` |

## 3. The premise count before / after

| | premises | composition |
|---|---|---|
| master `TheoryOfGravity.certified` (QW6) | **9** | 3 fitted parameters (`Lam kappa share`) + 3 value premises (`hLam hkappa hshare`) + `hC1Slice` + `hSymmetriser` + `hStationary` |
| V2 draft (audit's count of `5a665b3c`) | **13** | 3 + 3 + `he hu1 hC1 hC2 hbal hQm` + `hC1Slice` |
| **after this lane** | **13 -> 13** | unchanged. What changes is the STATUS of one drop and of one retention: |

- `hSymmetriser` (N2): its removal by the V2 draft was VACUOUS (`k1 = k2 = 1`, `H = I`). It is now
  GENUINE: `QW7D.symmetriser_record : SymmetriserExists` is a theorem at the record's own magnitudes
  (`1, 1/8`, i.e. `H_red = diag(1, 8)`), so a cert may drop the premise without weakening anything.
  Taking only that drop at the master gives `9 -> 8`.
- `hbal` (part of N3's reduction): its removal is REFUSED, with a proof that `MemberBalance` is
  unsatisfiable on the record's class (`no_member_balance`, `no_balance_near_origin`). It stays a
  premise, and the V2 draft's `13` stands.
- No premise is ADDED by this lane: the K12 lemmas are closed terms and the QSLOT theorems are
  conditional statements with no new certificate precondition.

So the honest answer to "(premise count before/after)" is: **master 9, V2 draft 13, after this lane 13**;
`9 -> 7` remains unreachable (it would need `hbal` gone AND the regularity premises gone), and the one
drop this lane makes genuine is `hSymmetriser`.

## 4. Twins and controls

| id | mutation | outcome |
|---|---|---|
| NT1 | `k1` with the e-term sign flipped (`2a - e eta^2/(H_l Q0^2)`) | FIRES: `-117/8` at S\*, `e = 1/5`, `eta = 10` — the kill condition triggers |
| NT2 | `k2 = sigma_E*8K` | FIRES: `8 != 1/8` |
| NC1 | the plain recomputation vs the record's `S3` strings | PASS, deviation `0` |
| NC2 | `Fraction` vs `sympy.Rational`, 768 states | PASS, residual `0` |
| T1 | `symmetriser_exists_of_pos 0 (1/8) ...` (k1 = 0) | REJECTED (unsolved goals in the twin) |
| T5 | `symmetriser_exists_of_pos 1 0 ...` (k2 = 0) | REJECTED (unsolved goals in the twin) |
| T2 | `Hrec = 1` at the record's numbers | REJECTED (unsolved goals in the twin) |
| T3 | `MemberBalance (fun _ => 0) 1 1 2` | REJECTED (unsolved goals in the twin) |
| T4 | `no_member_balance` with the cap deleted | REJECTED (`linarith` cannot close: the cap is load-bearing) |
| C1 | the record's instantiation `k1Rec, k2Rec`, `Hrec != 1`, `Hrec*Grec = -1` | COMPILES |
| C2 | the void satisfies `MemberBalance` and all of `StationaryMember` | COMPILES |
| C3 | `W'(0) = 0`, `W'(1/2) != 0` | COMPILES |

5/5 twins rejected on content, 3/3 controls compile, 2/2 numeric twins fire, 2/2 numeric controls pass.

## 5. The build

`QW7D BUILD OK`. Import closure: **1 record module compiled from source** (`QW5_J_Form`, 20.4 s, exit 0,
0 errors, 0 sorry-warnings) + the 2 lane modules (`QW7D_K12` 4.8 s, `QW7D_QSLOT` 6.3 s, both exit 0,
0 errors, 0 sorry-warnings) + the axiom-audit module. **Axiom audit by a Lean command that walks the
environment over the namespace `QW7D`: 32 theorems, non-standard 0** (20 from `QW7D_K12`, 11 from
`QW7D_QSLOT`, plus the equation lemma `QW7D.Bsym.eq_1`). Lane source scan: 0
sorry/admit/axiom/native_decide/unsafe lines. Toolchain Lean `4.34.0-rc2`
(`6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib `85e3a25e006c`. One `LEAN_PATH`
(`<out>:<Mathlib+deps>`), the record's `.lake/build` OFF the path, `LEAN_NUM_THREADS=2`, `nice -n 10`,
one Lean process at a time. **Wall clock 66.4 s; peak child RSS 3157.9 MiB.** Restated definitions
identical to the record: yes (4/4).

## 6. What this answers in the audit, and what it does not

**Answered.**
- (D1) is no longer vacuous: the record's numbers occur in the compiled term, `H_red = diag(1, 8) != I`
  is a theorem, and the positivity is proved on the whole class rather than sampled.
- (D2)'s objection is answered by a result: the balance premise is not merely "violated by the record's
  member" — it is **unsatisfiable on the record's class**, for a reason that is a one-line algebraic
  consequence of the balance itself (`1 + C = u^2 p|p|/(1-|p|)`), and the S7 non-stationarity is
  identified as the Q-slot residual (the missing self-consistency term in the AG1 sense).

**Not answered / not claimed.**
- No new certificate: the 151-module `certifiedV2` closure is not rebuilt here (DEPARTURES D7). What is
  proved is the piece: `SymmetriserExists` at the record's numbers, and the obstruction of the balance.
- The `T = 0` void is not given a physical reading here; it is recorded as the unique exact solution of
  the balance-enforced system.
- Nothing about data, fits, footings' pooling, or any gate word.

## 7. Remaining open steps (named, for the next wave)

1. **Cert assembly**: re-issue `certifiedV2` with `hSymmetriser` replaced by `TheoryOfGravity`-level
   consumption of `QW7D.symmetriser_record` (or the four K12 lemmas), keeping `hbal` as a premise. That
   is bookkeeping on the 151-module closure, not a new theorem — and the honest count stays 13.
2. **The record's S6/S7 inconsistency**: `QW5_CARRIER_STATIONARY` should print S7 as
   `max|p|/(1-max|p|)` (or sample S6 and S7 on the same grid). `qw7d_qslot.out` §B1 quantifies it
   (`5.8e-07 .. 2.0e-06`) and `DEPARTURES.md` D3 records it.
3. **The V-equation vs the Dirichlet class**: identity 3 forces `C >= -1` and, at the origin, either
   `C(0) = -1` or `|p(0)| = 1`. The record's class has `C(0) = 0` and `|p| < 1`. One of the two must
   change; which one is a physics decision about the moving system, not a proof step, and it is THE
   named open step this lane leaves.
4. **The void's status**: whether `C = Q = -1`, `T = 0` is a physical (screened/void) state of the
   theory or an artefact of the balance equation — not decided.
5. **The AG1 structural link**: this lane identifies the omission CLASS (a bilinear cross-coupling whose
   one-sided variation was dropped). A term-by-term map from `W'(p)` to `-delta_rho grad Phi_0` — i.e. a
   derivation of one from the other inside a single action — is NOT attempted and is not claimed.

## 8. Scope

This lane certifies: two exact rational data tables (768 gated states + the two committed witnesses),
their agreement with the record's own printed magnitudes (residual 0), a Lean discharge of
`SymmetriserExists` at the record's numbers with `H_red != I` and the record's `H_red G_red = -I`, the
algebra of `MemberBalance` and its unsatisfiability on the record's class, and the identification of
the S7 residual as the Q-slot force with its numbers. It certifies no physics, no data fit, no member of
the record satisfying the balance (there is none), and no gate word. kappa = 1/2, the share 5.41 and L*
are FITTED; footings are never pooled; the lane adopts nothing and changes no gate word; the parent
re-verifies every number by rerunning `qw7d_k12.py`, `qw7d_qslot.py` and `build_qw7d.py`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
