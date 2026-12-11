# GCW1 FROZEN CRITERIA: the gravity certificate, rebuilt by a second party and shown non-vacuous

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Committed alone, before any GCW1 Lean file, script or build.

## 0. Question

Lane GRAVCERT (local commits fef4f798ba criteria, bbb026dea7 result, d8c5351902 addendum; folder
`deepseek_push/AGENTS_2026_12_10/GRAVCERT/`) reports one master theorem,

    theorem gravity_certified (P : GravPremises) :
        PremiseList P ∧ ClassicalAnchors P ∧ BHChart P ∧ BHObservables P ∧ WeakFieldLaw P ∧ HorizonChart P ∧ Boundary P

a closed implication from one explicit premise structure. Two things a referee asks of such a certificate are not in
that lane:

1. **Reproduction by a second party.** Does the whole chain build from zero compiled files, with only Lean's three
   standard axioms and with every mutant failing, when someone other than its author runs it?
2. **Non-vacuity.** Is `GravPremises` inhabited? If the premise list were contradictory, the master theorem would hold
   for no model and say nothing. The chain under it (FPC1 A16) has `full_chain_nonvacuous`; the certificate itself has
   no such statement.

GCW1 answers both in Lean, in its own folder, editing no file of GRAVCERT, FPC1, BHS1, BHR1, ELV1 or DRV1 and not
`lakefile.toml`.

## 1. R: the rebuild

From an empty output directory outside the repository, every dependency and every GRAVCERT module is compiled from
source in GRAVCERT's own order (its `build_gravecert.sh` is the reference; the lean binary is called directly, one lean
process at a time). R holds if: every module exits 0; `GRAVCERT_Axioms.lean` prints only
`[propext, Classical.choice, Quot.sound]` for every declaration, with no `sorryAx`; the count of declarations equals
GRAVCERT's committed `GRAVCERT_axioms.out` (34); all six GRAVCERT mutants exit non-zero with the error on the planted
line and no import error; the sources contain no `sorry`, no `axiom` declaration and no `native_decide`. The toolchain
(`lean --version`) and the Mathlib revision of the lake manifest are recorded. Nothing may write into the GRAVCERT
folder: a control of theirs that writes into its own folder is run on a scratch copy or skipped, and said.

## 2. W: the statements (file `GCW1.lean`, namespace `GCW1`, importing GRAVCERT unedited)

- **W1, a model on each footing.** `theorem gravPremises_nonempty (f : Footing) : ∃ P : GRAVCERT.GravPremises,
  P.footing = f ∧ P.X = 541 / 100 ∧ 0 < P.Mbh ∧ ...`: a concrete `GravPremises` on the canonical and on the alt
  footing, built on FPC1 A16's own model (the dust + Lambda background of A13 on an interval containing 0, the
  explicit clock, the measured share) with black-hole data and the law's functions.
- **W2, the certificate is non-vacuous.** `theorem gravity_certified_nonvacuous (f : Footing) : ∃ P : GravPremises,
  P.footing = f ∧ (PremiseList P ∧ ClassicalAnchors P ∧ BHChart P ∧ BHObservables P ∧ WeakFieldLaw P ∧ HorizonChart P ∧
  Boundary P)`.
- **W3, the black-hole extension constrains nothing in the chain.** For every `F : FPC1Full.FullPremises`, every
  `Mbh > 0`, `Lam ≥ 0`, `s` with `s ^ 2 = 1`, `muK ≥ 0`, `gam`, and every `W`, `F`, `dF0` with `W 0 = 0`,
  `HasDerivAt W 0 0`, `F 0 = 0`, `HasDerivAt F dF0 0`, there is a `P : GravPremises` with exactly these data over `F`
  (`P.toFullPremises = F` and each field equal).
- **W4, what the one cited premise is.** For every `s`, `M`, `Lam`, `K`: (a) the expression
  `fun m n x => Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K)` satisfies `HilbertVariationAll`;
  (b) any two `ELgrav` that satisfy it agree at every point of `D6 Uall`. So the premise fixes the gravitational
  Euler-Lagrange expression on the chart to the Einstein expression and constrains no other datum.
- **W5, a model with the law on.** A `GravPremises` on each footing whose `F` is the record's law function
  `x ↦ x - log (1 + x)` (BHS1 `lawJ_deriv_zero`), with a proof that this `F` is not the zero function. If the record's
  function does not fit the field's type, `F = id` with `dF0 = 1` is used and the suffix below is printed.

Each statement is proved, never asserted; no `sorry`, no `axiom`, no `native_decide`; `#print axioms` of W1 to W5 and of
`GRAVCERT.gravity_certified` in `GCW1_Axioms.lean`.

## 3. Twins (each must fail to compile, exit non-zero, error on the planted line, imports resolving)

- T1: W1 with `P.X = 542 / 100`.
- T2: W3 without the hypothesis `0 < Mbh`.
- T3: W4(b) with agreement claimed at every point of the chart space, not only on `D6 Uall`.
- T4: W5 with the claim that the law function vanishes at 1.

## 4. Controls

- C1 anchors: SHA-256 of every file of the GRAVCERT folder and of every FPC1, BHS1, BHR1 and ELV1 source the build
  reads, before and after the run: unchanged.
- C2 the rebuild R of section 1.
- C3 GCW1's own build from zero compiled files into the same output directory: exit 0, zero errors; warnings counted.
- C4 axioms: every GCW1 theorem on Lean's three standard axioms only.
- C5 twins T1 to T4 all fail as required.

## 5. Words

- **GRAVITY CERTIFICATE REPRODUCED AND NON-VACUOUS** if R holds, W1 to W5 compile on both footings and C1 to C5 pass.
  Suffix **GENERIC LAW FUNCTION** if W5 used `F = id`. Suffix **LAW-OFF MODEL ONLY** if W5 is not proved and W1 to W4 are.
- **REPRODUCED, NON-VACUITY NOT PROVED** if R holds and W1 or W2 is not proved; the field that blocks is named.
- **PREMISES INCONSISTENT** if Lean proves `GravPremises → False` (or the same on one footing): the certificate would be
  void; reported at once, with the proof.
- **NOT REPRODUCED** if R fails; the failing module, mutant or axiom is printed and nothing else is evaluated.
- **NOT EVALUABLE** if a twin compiles or an anchor changes.

## 6. Compute and files

One lean process at a time, `LEAN_NUM_THREADS=2`, `nice -n 10`; free memory checked before the master module (its peak
on record is 5.9 GB); the lane stops only its own processes. Files in this folder: `GCW1.lean`, `GCW1_Axioms.lean`,
`twins/GCW1_T1.lean` to `GCW1_T4.lean`, `build_gcw1.sh <out dir>` (R, then GCW1, axioms, twins, anchors, from zero),
`gcw1_build.out`, `gcw1_axioms.out`, `gcw1_twins.out`, `gcw1_anchors.out`, `run_gcw1.txt`, `NUM_RESULT.md` (agent);
`VERDICT.md` and `TRUSTED_BASE.md` (lead; the second lists the kernel, the Mathlib revision, the three axioms, every
premise field with its status, and what the certificate does not cover).

## 7. Limits, frozen

- Non-vacuity is consistency: the premise list has a model. It is not evidence that nature satisfies the premises; that
  is the gate card's job, and the card is untouched (4 FAILS, 2 NOT DECIDED and 1 NO-GO stay).
- The certificate stays conditional. It does not derive the action, kappa = 1/2, 5.41 or L*.
- The model's background is A13's dust + Lambda solution with the clock's charge as dust and the stiff remainder
  dropped, as P2 states. The black-hole data are free (W3).
- `HilbertVariationAll` holds for the model by the definition of `ELgrav` (W4). Lean does not derive the Einstein
  expression from the action integral; Carroll (4.66) stays the one cited statement.
- The rows the record has open or narrowed (S2b, S12d, S14b, S18 for the held sector) and the DRV1 counts are not
  moved by this lane.
- A model with the law on (W5) shows the law's function is admissible at the stealth point; it is not a solution with
  a non-zero law field on the chart.
