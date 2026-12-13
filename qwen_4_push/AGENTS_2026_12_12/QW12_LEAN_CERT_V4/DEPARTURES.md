# QW12_LEAN_CERT_V4 — DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW12_LEAN_CERT_V4`, qwen_4_push wave 2026-12-12.
Every deviation from `FROZEN_CRITERIA.md` (committed alone, 3283342c95; not edited), every judgement
call, with its consequence. Information only: this lane adopts nothing and changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

## D1 — `hLam` is idle too: the criteria's section 1 premise is refuted, and T1 cannot fail on content

Criteria section 1 says the only premise any conjunct consumes is `hLam`, and T1 says "C11 needs it".
C11's own statement is `∀ M, 0 < M → 0 < Lam → 9 Lam M^2 < 1 → ...`: it carries `0 < Lam` as its own
antecedent. The master's proof (`intro M hM _ h9; exact QW5B7L.exists_two_roots (Lam := Lam) hM hLam h9`)
discards that antecedent and uses `hLam` instead, by choice. With the antecedent used,
`TheoryOfGravity.certifiedV4_premise_free (Lam : ℝ) {kappa : ℝ}` proves the same 26 conjuncts with NO
premise; it compiles in `QW12_CertV4.lean` with the standard axioms.
**Consequence:** `certifiedV4` is built exactly as frozen (A1: one premise, `hLam`), and the
premise-free form is printed beside as information. The frozen T1 (certifiedV4 with `hLam` removed,
the master's proof kept) fails to compile ONLY because the name `hLam` is unknown; that is not a
failure on content, so T1 is not counted as a twin rejected on content (`qw12_twins.out`). The word
of section 5 is therefore not V4-CERTIFIED; the build prints V4-PARTIAL with the failed step named
(Part A's T1), the closest frozen word (REPORT section 0). No threshold, statement or count of
the criteria was moved to change this.

## D2 — `kappa` is an implicit binder of `certifiedV4`

A1 asks for 2 binders (`Lam`, `hLam`) and the 26 conjuncts verbatim; the verbatim C12 mentions the
variable `kappa`. It is bound as `{kappa : ℝ}` (implicit: C12 holds for every kappa, no value is
assumed). `#premises` prints explicit 2, implicit 1. **Consequence:** the premise count is the frozen
2 explicit binders; the implicit binder is data, as QW8's 5 implicit data binders were.

## D3 — V4 is proved by the master's own proof lines, not by applying `certified`

Applying `certified` would require `hC1Slice` and `hStationary` for some concrete data; A4 shows
`StationaryMember` is false on the record's class, and no `MethodOfLines` witness is on record. The
generator copies the master's `refine` line and 25 bullets verbatim (`make_qw12_v4.py`), so the
compiled proof is the master's proof with the idle hypotheses absent. **Consequence:** compiling V4
is itself the check that no conjunct consumes `hkappa`, `hshare`, `hC1Slice`, `hSymmetriser` or
`hStationary`.

## D4 — A2 is stated as `certifiedV3`'s own type (`type_of% @certifiedV3.{u, u_1, u_2}`)

So the derived statement cannot drift from V3's. **Consequence:** stronger than a restatement.

## D5 — A3 witness: the record's Lambda 1.0890e-52 m^-2

Read by `make_qw12_v4.py` from `deepseek_push/DS_FINAL_2026_10_21/BRIEF.md` line 94 (commit 3c11f5d2e0;
markdown only). `fL M Lam r = 1 - 2M/r - Lam r^2/3` is unit-consistent in metres (M, r lengths, Lam in
m^-2). `certifiedV4_instance` applies V4 at it with kappa = 1/2 (fitted value). The record's own
QW5_B7_LAMBDA sample (`M = 1, Lam = 1/100`) is not used.

## D6 — A4: the bridge `StationaryMember -> QW7D.MemberBalance` is proved here

QW7D's `no_member_balance` is stated for `QW7D.MemberBalance` (Bsym form), not for the master's
`StationaryMember`. This lane proves `stationaryMember_memberBalance` (identities 1-3 imply the
balance, `0 < u1`, `eta != 0`) and `bsym_of_identity1` (`Bsym/(u^2+|Bsym|) = p`), so QW7D's cap is the
master's `|p(u1)| <= 1/2`. `stationaryMember_record_void` then reads: on `0 < u1 < 1`, `eta != 0`,
`|C(u1)| < 1/2`, `|p(u1)| <= 1/2`, `¬ StationaryMember`. `no_member_balance_record` carries QW7D's
theorem unchanged; `stationaryMember_void_control` shows the void `C = Q = -1` satisfies it.
**Consequence:** the class hypotheses are QW7D's own; the statement is about the record's class.

## D7 — G8 (and the sub-rows G10b canonical, G10d) are typed as decision rows

B2 names G0b and G16 as decision rows. The sheet also marks G8's PASSES as set by the owner decision of
2026-12-04 (criterion B chosen after the row was graded under criterion A; light-cone criterion A FAILS
beside), and G10b canonical / G10d as NOT DECIDED (RED TEAM) by decision 2026-12-08a. These are typed
`Basis.decision` with file and commit. G8's decision word is PASSES and counts in the record's ten;
`passes_from_statistics` proves that 9 of the 10 PASSES are derived from statistics and one (G8) is
the decision word. G10b canonical's and G10d's letters (statistic above the 0.15 line) are certified
beside as FAILS. **Consequence:** the tally keeps the record's words; nothing a decision set is
presented as a statistic's verdict.

## D8 — G5 and G7 are structural rows, read from text

G5's rule (ARA2 L1 / ARA3 G5) is "light and matter see one potential, derived". Its statistic is the
derived first-order slip (`gamma - 1 = 0 at O(GM)`), read from `w1_ppn.json`'s `labels` string by
regex; rule PASSES iff it is exactly 0. G7's statistic is form B's number of particle species, 0,
read as the presence of "never a particle" on line 11 of the final form B decision (1005946f33); rule
PASSES iff 0. Neither is a measured number. **Consequence:** printed here so no reader takes them for
measurements.

## D9 — rule and cell choices where the sheet quotes a row in words

- G1: one number for both footings, AX1's max over C6's 24 cells (1.856e-34), against Park 5.2e-27.
- G2: the max of C6's four gamma_v - 1 values at L* = 24 pc per footing, Arm A's band from ARA3.
- G3: V3W's frozen grade (Cassini 2-sigma band [-2.5e-5, 6.7e-5] for both signs of the remainder; beta
  remainder <= 1e-4) at the L* = 24 pc cell (the record's quoted cell; 25 pc is not tabulated).
- G4: +-|dv/c| at 100 Hz inside GW170817's window [-3e-15, 7e-16] (ARA2 row G).
- G6: D10's P1 E_mid floor (21.68 / 22.85 pc, the sheet's numbers) against the adopted L* = 25 pc.
- G9: the alpha2-equivalent at 1 AU, L* = 24 pc (4.08e-14) against |alpha2| < 2.4e-7.
- G10a: PD1 P2 (0.0563 / 0.0558 against 0.0660, the sheet's numbers), not QX8's exact-field grade.
- G10c: PASSES iff both AGC 114905's most favourable reading inside +-1 sigma of inclination and the
  105-HUD median's upper 95 % bound at +1 sigma reach the line 0 (RTG10's "crosses inside +-1 sigma"
  test, read by sign). Both are below 0 on both footings.
- G11a: the corrected row of Carl's 2026-12-10 erratum (ISO1's chi2 199.1 / 195.8, G11R1's W1) against
  the p = 0.01 line 73.7 on 48 points; the frozen sheet's FBR1 numbers are superseded by that decision.
- G11c: V3W W3's frozen grade, |z_D1| <= 2 and |z_D2| <= 2 (z_D2 the photo-z-allowance value used).
- G12: no MWB1 row reads EXCLUDED (count in `mwb1_score.out` = 0) and LFL1's Delta = chi2_L - chi2_F
  > -9 (the halo is not preferred).
- G13a: RTG13's easiest cell (SHIFT generous, f* 0.0615, h 0.686: 2.18 / 2.15) against Z <= 2, the
  headline cell (2.69 / 2.65) certified beside.
- G14: CSA1's one fit with H0 free (footing-independent; both footings read the same numbers): Delta AIC
  = chi2_B - chi2_L + 2(k_B - k_L) <= 4 (LCDM not STRONGER).
- G15: data label UNDECIDED (both footings); beside, gamma-hat lies strictly between the law-first and
  screened exclusion lines.

## D10 — `decide +kernel` instead of `decide`

Plain `decide` gets stuck in the elaborator on some scientific `ℚ` literals; `decide +kernel` has the
kernel evaluate the same `Decidable` instance. It is not `native_decide` (no compiler, no
`Lean.ofReduceBool`); the axiom audit prints the standard axioms or fewer for every Part B theorem.
The printed tallies come from `#eval` lines (information; no proof uses them).

## D11 — FRZ1's own tally is 10 / 5 / 2

FRZ1.lean (12-08) predates Carl's 2026-12-10 decision (G0b NO-GO in place of FAILS). The derived card
reads 10 / 4 / 2 + 1 NO-GO, the record's current tally; on the letter of G0b
(`gateCard_letter_canonical`) it reads 10 / 5 / 2, FRZ1's. The difference is the decision, not a number.

## D12 — commits

Each record file is read at the last local commit that touches it. For decision files the sheet cites
the origin commit (first add on origin/main); both are printed in SOURCES.md where they differ.
This lane commits nothing (the coordinating session commits).

## D13 — the T3 source copy is JSON and carries no termination line

`twins/T3_rtg13_carry_Zeasy_inside.json` is the record's `rtg13_carry.json` with one value changed
(written by `build_qw12.py`); JSON cannot carry a trailing text line, so the termination line is in
the files that describe it (`qw12_twins.out`, this file). `qw12_sources.json` and
`QW12_LEAN_CERT_V4_results.json` carry it as a `termination` key.

## D14 — two Part B theorems use a subset of the standard axioms

`#print axioms` reports `[propext, Quot.sound]` for two Part B theorems and the full
`[propext, Classical.choice, Quot.sound]` for the other 43 of the 45 audited; criteria section 4
allows a subset. Both namespace walks: non-standard 0.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
