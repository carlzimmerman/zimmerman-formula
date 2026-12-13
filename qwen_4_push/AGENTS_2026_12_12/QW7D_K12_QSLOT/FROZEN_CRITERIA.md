# QW7D_K12_QSLOT · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12. This file is
the frozen question. It is committed ALONE, pathspec-only, before the lane contains anything
else. No threshold, target or word below may move after this commit; every deviation is a
DEPARTURES entry.

**Information only: this lane adopts nothing and changes no gate word.** kappa = 1/2, the share
5.41 and L* are FITTED, never derived. Footings are never pooled: canonical a0 = 9.3603e-11
m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately, never averaged, never mixed. No network.
No fabricated number: every number printed with its source file and the exact hypothesis set it
depends on; an honest NEGATIVE is a deliverable.

## Why this lane exists (the two treatments it answers)

`qwen_4_push/glm_suggestions/06_POST_AUDIT_PATH.md` §Event 1 prescribes a two-part fix of the
Cert V2 draft, and `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/REPORT.md` supplies the
findings the fix must answer:

- **(D1) the symmetriser discharge is vacuous.** `symmetriser_exists_of_pos` is applied at
  `k1 = k2 = 1`, i.e. `H = diag(1,1) = I`; the record's magnitudes
  `k1 = 2a + e eta^2/(H_l Q0^2)`, `k2 = sigma_E/(8K)` occur in no code (`qw7cva_d1_scan.out`:
  `H_l` 0, `Q0` 0, `sigma_E` 0 occurrences in the drafts' code).
- **(D2) the balance premise is false on the record's member.** S7 of `QW5CS_RES.out` reports
  `max|dF/dQ| = max|W'(p)| = 1.27e-3 / 1.49e-3 > 1e-9` — the record's member is NOT stationary
  under a variation of `Q` — and the pointwise `MemberBalance` residual on the member's own
  inner coefficients runs -1.00 (u = 0.5) to -34.68 (u = 22.0), ~99 % off.

## Part A — K12: the record member's OWN symmetriser magnitudes, as frozen data

**Frozen question.** Compute, exactly (rational arithmetic, no float anywhere in the number),
the two reduced magnitudes

    k1 = 2a + e*eta^2/(H_l*Q0^2)        k2 = sigma_E/(8K)

of the constraint-reduced kinetic symbol `G_red = diag(-k1, -k2)` of `QW5_J_FORM` L3, on the
record's own frozen states; commit them as frozen data with their residuals; then instantiate
`symmetriser_exists_of_pos` at THOSE exact witnesses — not at `1 1` — so that the record's
numbers occur in the compiled Lean term.

**The constants, and only these sources (no value is typed in by hand into the arithmetic).**

| symbol | value | source (record, read-only) |
|---|---|---|
| formula `k1` | `2a + e eta^2/(H_l Q0^2)` | `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean` `kinG` (docstring L11/L123); `QW5_J_FORM/qw5jf_form.py` L125 |
| formula `k2` | `sigma_E/(8K)` | same two files (`qw5jf_form.py` L126) |
| `a`, `H_l`, `Q0` | the S\* state `(1/2, 2, 4/5)`; the A4 corner `(2, 1/2, 5/4)`; the frozen grid `a, H_l in {1/2, 2}`, `Q0 in {4/5, 5/4}` | `QW5_J_FORM/qw5jf_form.py` L53-L57 (`SSTAR`, `A4W`, `GRID`, `CORNERS`) |
| `e` (repair) | `0`, `1/20`, `1/5` | `QW5_J_FORM/qw5jf_form.py` L70-L74 (`par`) and `QW5_J_DERIVE` REPORT §1 (`e in {0.05, 0.2}`) |
| `eta` | the J-form ladder `10, 100, 1000, 10000`; and, reported separately, the carrier member's own `1.8120920442420851` (canonical) / `1.648372800` (alt) | `qw5jf_form.py` L63 (`ETAS`); `QW5_CARRIER_STATIONARY/QW5_CARRIER_STATIONARY_results.json` `cells[*].eta` |
| `sigma_E`, `K` | `1`, `1` | `qw5jf_form.py` L65 and L73 (`SYM["sE"]: sp.Integer(1)`, `SYM["K"]: sp.Integer(1)`) |

The record's own printed magnitudes are the CONTROL target of Part A: `qw5jf_form.json` `S3`
prints `k1 = "1"` at S\* and `k1 = "4"` at the A4 corner, `k2 = "sigma_E/(8*K)"` at both. The
lane's exact rational arithmetic must reproduce them.

**Checks (measured value and threshold printed separately).**

- **A1 (data first).** Exact rational `k1`, `k2` at every state of the frozen set
  (64 corners x 4 eta rungs x e in {0, 1/20, 1/5} = 768 states), plus the S\* and A4-corner
  lines and the member's-own-eta lines (six cells, footings separate). Residuals reported:
  (i) the deviation from the record's own printed `S3` strings (must be exactly 0, i.e. the
  rationals match the printed values); (ii) the deviation between the two independent exact
  paths — the closed form `2a + e*eta^2/(H_l*Q0^2)` evaluated with `fractions.Fraction`, and the
  same expression rebuilt from the parsed source constants with `sympy.Rational` — must be 0.
- **A2 (kill scan).** The frozen kill condition, verbatim from `06_POST_AUDIT_PATH.md`:
  *if either magnitude is <= 0 on the record's member, the reduced symmetriser is indefinite and
  D1 closes NEGATIVE.* Gate: `min k1 > 0` and `min k2 > 0` over all 768 states. Any state with
  `k1 <= 0` or `k2 <= 0` => **D1 NEGATIVE**, recorded, not dodged.
- **A3 (Lean instantiation at the record's numbers).** A Lean file in which the record's
  constants `a, e, eta, H_l, Q0, sigma_E, K` are DEFINED as rationals with their source printed
  in the docstring, `k1Rec`, `k2Rec` are defined by the two formulas, their exact values are
  proved by `norm_num`, their positivity is proved, and `SymmetriserExists` is discharged at
  `k1Rec, k2Rec` — so the closed term contains `1`, `1/8` (S\*) and `4`, `1/8` (A4 corner), not
  `1 1`. Additional gates on the same file: `H_red * G_red = -I_2` at the record's numbers
  (`QW5JF.Hred_mul_Gred`), `H_red` positive definite there (`QW5JF.Hred_posDef`),
  `H_red != I` PROVED (the exact content the audit found missing), and a general theorem
  `0 < a -> 0 <= e -> 0 < H_l -> Q0 != 0 -> 0 < sigma_E -> 0 < K -> 0 < k1 and 0 < k2`
  (positivity on the whole class, not only at the sampled points). Axioms over every theorem
  exactly `[propext, Classical.choice, Quot.sound]`; zero `sorry`/`admit`/`axiom`.
- **A4 (the kill condition has teeth).** A twin at `k1 = 0` (and one at `k2 = 0`) must FAIL: the
  reduced symmetriser cannot be positive definite there, and the Lean construction must not
  compile. This proves A2 is not an empty gate.

**Word, Part A (frozen):** **D1 DISCHARGED** iff A1, A2, A3, A4 hold with `min k1 > 0` and
`min k2 > 0`; **D1 NEGATIVE** iff A2 fires; **D1 OPEN (step)** iff A1/A2 hold but A3 or A4 does
not, with the exact failing step named.

## Part B — QSLOT: what W'(p) is, and whether enforcing the Q variation saves the balance

**Frozen question.** The record's own variational principle (`astra_63_push/THEORY.md`, frozen in
`QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` L9-L14 and L67-L78) is

    F[C,Q] = Int [ (dC/du)^2/(2 eta^2 u^2) + u^2 W(p) ] du,   p = (Q-C)/u^2,
    W(p) = -|p| - log(1-|p|),  W'(p) = p/(1-|p|),  W''(p) = 1/(1-|p|)^2,  |p| < 1,

with slots `(V1) dL/dC_u = C_u/(eta^2 u^2)`, `(V2) dL/dC = -W'(p)`, `(V3) dL/dQ = +W'(p)`,
`(V7) C_uu - 2C_u/u = -eta^2 (Q-C)/(1-|p|)`, `(V8) d^2F = Int[k_u^2/(eta^2 u^2) + W'' k^2/u^2]`,
and `T = 1+Q`, `a_c/a0 = p/(1-|p|) - T/u^2`. The record HOLDS `Q` fixed ("the Q slot is data,
not a variational field", `QW5CS_RES.out` S7 note), so `(V2)` is imposed and `(V3)` is not.
`QW5_CARRIER_STATIONARY`'s own S7 gate is `max|dF/dQ| > 1e-9` — a PASS meaning the member is NOT
stationary under a variation of `Q`.

1. **B1 reproduce S7.** Rebuild the six members (variant c/m/p x footing canonical/alt) with the
   record's own frozen construction (import `QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py`
   read-only; `build_member`), evaluate `max|W'(p)|` over `[0, U]`, and reproduce
   `QW5CS_RES.out`'s six printed values: `1.489777e-03`, `1.542352e-03`, `1.434443e-03`,
   `1.303125e-03`, `1.334638e-03`, `1.272176e-03` (c|canonical, m|canonical, p|canonical,
   c|alt, m|alt, p|alt). Threshold: relative deviation <= 1e-06 on every cell (the quoted
   numbers are the record's, rounded to 6 d.p.; the reconstruction is deterministic). Also
   reproduce S2 (`max|R4|` inner, 2001 nodes: 1.155e-14 canonical / 9.659e-15, 9.770e-15,
   9.548e-15 alt) and S3a (`max|R4|` at the member's own collocation nodes: 2.842e-14) to
   relative <= 1e-06. A failure to reproduce is a FINDING (report the exact values; do not
   adjust the target).
2. **B2 identify W'(p) physically.** State what `W'(p) = dL/dQ = dF/dQ` is, with the record's
   own symbols: it is the slot conjugate to the charge, `p = (Q-C)/u^2 = KP_r/a0` the
   dimensionless carrier pressure, `p/(1-|p|) = a_c/a0 + T/u^2` the carrier's own acceleration
   `a_c/a0` plus the clock term. Requirement: the identification is stated as a structural
   comparison with AG1's G081 V2-4 omission (`argon_push/AG1_g081_mode_adjudication/
   FROZEN_CRITERIA.md` L14-L17, L36, L76: the linearized Euler equation omits
   `-delta_rho * dPhi0/dr`, "the standard force of the perturbed density in the equilibrium
   field") — same omission CLASS (a two-slot bilinear coupling whose one-sided variation was
   dropped because the other slot was held), not the same term. The comparison is a statement,
   not a gate; the gate is B1/B3/B4's numbers.
3. **B3 re-solve with the Q variation ENFORCED (route 1).** Impose `(V3) = 0`, i.e.
   `dF/dQ = W'(p) = 0` on the same class (the record's Dirichlet `C(0) = C(U) = 0`, `|p| < 1`),
   Q now a variational field. Re-run S2, S3a and S7 on the re-solved member (S7's quantity is
   now expected to be 0; it is REPORTED, not gated as a no-stationarity PASS). Then test
   `MemberBalance` pointwise on the re-solved member. Gate: `max|MemberBalance| <= 1e-9`
   => the balance is dischargeable on a member produced by this route.
4. **B4 re-solve with the balance ENFORCED (route 2).** Impose `MemberBalance` (equivalently
   identity 3 of `StationaryMember`, `QW7CVA`-proved equivalent) as the equation for `Q`, with
   the carrier equation `(V7)`; on the record's class this is the system
   `1 + C = u^2 p|p|/(1-|p|)`, `C_uu - 2C_u/u = -eta^2 u^2 p/(1-|p|)`. Report: (i) whether a
   solution exists with `C(0) = C(U) = 0`, `|p| <= 1-1e-9` (the S6 cap), `Q >= 0`; (ii) the
   behaviour at the origin (the exact algebraic consequence of the balance as `u -> 0`); (iii)
   the exact constant solution if one exists, and its `T = 1+Q`. Gate: a member with
   `max|MemberBalance| <= 1e-9`, `max|p| <= 1-1e-9`, `C(0) = C(U) = 0` and `Q(u_m)` equal to the
   record's own `Q(u_m)` (35.1053778015241 canonical / 35.695103 alt) to <= 1e-9.
5. **B5 the Lean-dischargeable statement.** Whatever B3/B4 return, the Lean file must carry the
   exact algebraic content: (i) `MemberBalance` at `u != 0` is equivalent to
   `1 + C(u) = u^2 p|p|/(1-|p|)` with `p = B/(u^2+|B|)`; (ii) the bound
   `|1 + C(u)| <= u^2 |p|^2/(1-|p|)`, hence `<= u^2/2` under the frozen cap `|p| <= 1/2`;
   (iii) the no-go theorem: `MemberBalance` on a slab `[u1,u2]` with `0 < u1`, `C` continuous at
   0 with `C(0) = 0`, `|C(u1)| < 1/2`, `u1 < 1` and `|p(u1)| <= 1/2` is FALSE (a contradiction,
   not a premise); (iv) if the Q slot and the balance are BOTH imposed, `C = -1` identically
   (`T = 0`); (v) a CONTROL that `MemberBalance` is satisfiable at all: `C = -1`, `Q = -1`
   satisfies all three identities of `StationaryMember` exactly (`T = 0`); (vi) the
   Q-enforced member `C = 0` has `MemberBalance` residual exactly `-1`. Axioms standard, zero
   `sorry`.

**Word, Part B (frozen):** **D2 GENUINE** iff B1, B3 and B5 hold and B3's re-solved member
satisfies `max|MemberBalance| <= 1e-9` on the record's class with the record's charge;
**D2 NEGATIVE** iff B1 holds and B3 or B4 shows no member of the record's class satisfies the
balance to 1e-9 (the exact obstruction printed); **D2 OPEN (step)** iff B1 does not reproduce
S7 (the record's own number is then in question and that is the finding).

## Twins and controls (frozen expectations)

| id | what it attacks | must |
|---|---|---|
| NT1 | `k1` with the e-term sign flipped (`2a - e eta^2/(H_l Q0^2)`) | FAIL: at S\*, e = 1/5, eta = 10 it is `-14.625` — A2's kill fires |
| NT2 | `k2` with `sigma_E*8K` instead of `sigma_E/(8K)` | FAIL: 8 vs 1/8, A1's control mismatch |
| NT3 | `W'(p)` evaluated as `p` instead of `p/(1-|p|)` | FAIL: S7 mismatch (1.4876e-03 vs 1.4898e-03, rel 1.5e-03 > 1e-06) |
| NT4 | `max|W'(p)|` on the inner polynomial only (annulus dropped) | FAIL: misses the annulus maximum, S7 mismatch |
| NC1 | the plain recomputation | PASS (the six S7 numbers, S2, S3a) |
| NC2 | the record's own `S3` strings vs the lane's rationals | PASS (exact) |
| LT1 | `symmetriser_exists_of_pos 0 (1/8) ...` (k1 = 0) | FAIL to compile |
| LT2 | `Hred at the record's numbers = 1` | FAIL to compile |
| LT3 | `MemberBalance (fun _ => 0) eta 1 2` (the record's member shape) | FAIL to compile |
| LT4 | the no-go theorem with the `|p| <= 1/2` cap deleted | FAIL to compile |
| LC1 | the record's instantiation `k1Rec, k2Rec` | compile, standard axioms |
| LC2 | `C = -1, Q = -1` satisfies `StationaryMember` (the void control) | compile, standard axioms |

A twin that PASSES means these criteria were wrong: say so in DEPARTURES.md and in the REPORT,
prominently. A control that FAILS aborts the claim it controls.

## Files this lane will commit

`FROZEN_CRITERIA.md` (this file, alone first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`qw7d_k12.py` + `qw7d_k12.out`, `qw7d_qslot.py` + `qw7d_qslot.out`, `build_qw7d.py` +
`qw7d_build.out` + `qw7d_axioms.out` + `qw7d_twins.out` + `qw7d_anchors.out`,
`QW7D_K12.lean`, `QW7D_QSLOT.lean`, `QW7D_K12_QSLOT_results.json`, `twins/*.lean`,
`twins/controls/*.lean`. `_scratch/` is untracked and never committed. Commits are
pathspec-only; `git diff --name-status HEAD~1 HEAD` after each commit must list only this
folder's files.

## Words (frozen)

Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
NOT EVALUATED / STATEMENT FALSE. This lane's words: **D1 DISCHARGED / D1 NEGATIVE** and
**D2 GENUINE / D2 NEGATIVE**, plus the premise count before and after. Claim closure only for
the scope actually established. A negative result is a deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
