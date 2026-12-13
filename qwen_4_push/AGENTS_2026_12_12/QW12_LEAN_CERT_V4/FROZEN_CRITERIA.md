# QW12_LEAN_CERT_V4 — frozen criteria (committed alone, before any Lean file, script or number)

## 1 · What is being certified, and what is not

`TheoryOfGravity.certifiedV3` (QW8_WIRE_K12, 26 conjuncts, 8 premises) is the record's master
certificate. Reading its proof (`QW6_MASTER_CERT/MasterGravityCert.lean`):

- the only premise any conjunct consumes is `hLam : 0 < Lam` (C11, `QW5B7L.exists_two_roots`);
- `kappa` enters C12 only as a variable (`no_unit_rate_clock kappa T` holds for every kappa);
  `hkappa`, `hshare`, `hC1Slice` and `hStationary` are consumed by NO conjunct (C13-C16 quantify
  over their own `Qm' Cm' ...`);
- `StationaryMember` is unsatisfiable on the record's member class (QW7D_K12_QSLOT
  `no_member_balance`; the only global balance member is the void C = Q = -1, T = 0).

So V3 is an implication whose extra premises add no content, one of them false on the record's class.
V4 fixes this in two parts. Neither part claims the gates pass; Part B certifies the verdict
arithmetic, PASS and FAIL alike.

## 2 · Part A — `TheoryOfGravity.certifiedV4` (theory, no idle premise)

- A1. `certifiedV4 (Lam : ℝ) (hLam : 0 < Lam) : <the 26 conjuncts of certifiedV3, verbatim>`.
  Premise count 1 (`#premises` = 2 binders: `Lam`, `hLam`), conjunct count 26.
- A2. `certifiedV3_of_V4`: certifiedV3's statement derived from certifiedV4 (shows the dropped
  premises were idle: V3 follows from V4 for every value of them).
- A3. `certifiedV4_nonvacuous : ∃ Lam : ℝ, 0 < Lam` with the record's Lambda value as witness,
  and `certifiedV4_instance` applying V4 at it.
- A4. `stationaryMember_record_void`: carry QW7D's `no_member_balance` beside, under the master's
  name, so the premise V3 carried is printed with its proved status (false on the record's class).
- A5. S14b's flux second half (QW9_S14B_FLUX) is OPEN: V4 does NOT claim it. No new conjunct is
  added beyond the 26 unless it is an existing record theorem that builds from source.

## 3 · Part B — `EmpiricalClosureCert.lean` (the 17-row gate card from statistics, not typed words)

- B1. For every gate row on the closure sheet (`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`)
  and per footing: the deciding statistic(s) and the frozen line(s) as exact rationals, each taken
  from a committed record file (path, commit, key or line) by a generator script; the row word
  is DEFINED in Lean from those numbers by the row's own rule (e.g. `|Z| <= 2`, `rms <= 0.0660`,
  `chi2_F - chi2_halo` level), and proved by `norm_num` / `decide`.
- B2. Rows whose current word is a decision (G0b NO-GO by Carl's 12-10 decision, G16 NOT DECIDED by
  Carl's 12-07n decision) or a data label (G15 UNDECIDED, G11b/G13b-d CANNOT BE DECIDED) are typed
  as `decision`/`noData` with the decision's file and commit as a string, and their underlying
  statistic certified beside where one exists. They are never certified as PASS.
- B3. `gateCard_canonical` / `gateCard_alt`: the tally DERIVED from the per-row words equals the
  record's current tally (form B, both footings: 10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) /
  2 NOT DECIDED (G15, G16) / 1 NO-GO (G0b)). If the derived tally disagrees with the record, the
  lane prints the disagreement and the word is MISMATCH; the Lean file is not edited to agree.
- B4. A checker script re-reads every source file, recomputes its sha256, and compares every Lean
  literal to its source value (exact rational for decimals as printed; float values to 1e-12 rel).

## 4 · Build, twins, controls

- Build from source, one Lean process at a time, record lake build folder OFF the path, no olean
  copied in (QW8's `build_qw8.py` pattern). Toolchain as pinned (`lean_2026/lean-toolchain`).
- Axioms: every new theorem exactly `[propext, Classical.choice, Quot.sound]` (or a subset);
  0 `sorry`/`admit`/`axiom`/`native_decide`/`unsafe` in lane sources.
- T1: certifiedV4 with `hLam` removed must FAIL to compile (C11 needs it).
- T2: one Part B literal moved across its line (a FAIL statistic set inside the line) must change
  the derived tally, so `gateCard_*` FAILS to compile.
- T3: the checker on a copy of one source JSON with one value changed must exit non-zero.
- C1: certifiedV3 still builds and reports 8 premises / 26 conjuncts (control reproduces QW8).
- C2: FRZ1.lean's tally theorems still build (the record's earlier word-only card).

## 5 · Words

- **V4-CERTIFIED**: A1-A4 and B1-B4 build, axioms standard, twins fail on content, controls pass.
- **V4-PARTIAL**: Part A or Part B builds alone; the other's failed step is named.
- **MISMATCH** (Part B): the tally derived from statistics differs from the record's words; printed.

The words certify the record's state. They are not gate passes: the card is 10/17 per footing.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
