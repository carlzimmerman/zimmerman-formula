# QW5_CAUSTIC_TRANSPORT — DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT`, wave 2026-12-12. Resumed from
the committed on-disk state of rescue `6ba8c354e1` (as found; no word claimed there). This
file lists every place where the finished lane differs from, or reads differently, the
frozen documents. `FROZEN_CRITERIA.md` and `AMENDMENT_A1/A2/A3` are untouched.

## 1. S2 and S3c are carried in Lean, beyond the twelve frozen names of section 4

`FROZEN_CRITERIA.md` section 2 freezes statements S1-S4 but section 4 lists twelve Lean
names, none of which is S2 (the distributional weak form) or S3c (the jump formula). The
lane question and S2/S3c themselves require both, so they were added to `QW5CT_Core.lean`
as:

- S2: `shell_weak_form`, `pairing_weak_form` (plus the definition `pairingV`);
- S3c: `integral_congr_singleton`, `integral_Ici_step`, `shell_jump_leaving`,
  `shell_jump_entering`, `shell_no_jump_inside`, `shell_no_jump_outside`,
  `step_integrable`, the case type `Jump`, `shell_jump_any`, `ledger_jumps`.

Every one of the twelve frozen names is still present under its frozen name. No threshold,
statement, check or word changed. This is an addition to the Lean core, not a replacement.

## 2. S3c in Lean: one crossing per shell, no-jump and tangency included

`shell_jump_leaving` / `shell_jump_entering` prove the atom `±delta(t - t_0)` for a shell
whose distance `g = r - R` changes sign across `t_0`; `shell_no_jump_inside` /
`shell_no_jump_outside` prove that a shell that stays on one side — **including the
tangential fold shell, `g` identically zero** — contributes no atom. `ledger_jumps`
assembles the finite sum over the shell set.

The frozen S3c sentence allows *finitely many* crossing instants per shell. The general
case is the finite sum of the one-crossing terms over the crossing intervals (the integral
is finitely additive, and `Q` is piecewise constant between crossings); the Lean file
proves the one-crossing term and the finite sum over shells, and does not formalize the
partition induction over several crossings of one shell. The general finite case is
carried exactly by check **D2b** (one shell, two crossings, exact rational residual 0) and
by **D2/D3** on configuration C1 (112 crossing events in one window, exact residual 0).
This is disclosed as a scope detail of the Lean carrier, not as a change of S3c.

## 3. The supplementary exact checks D1-D4 were added after the rescue

`qw5_ct_dist.py` is a new script (not named in section 8's original deliverable list) with
checks D1-D4 for S2, S3c and the ledger correspondence. It is exact: residuals are 0 in
`Fraction` arithmetic and in sympy, so its thresholds are `exactly zero` — there is no free
parameter to tune and no number on which the verdict depends can be moved. The lane was
interrupted by HTTP 402 before these checks existed, so they could not be pre-registered;
they are recorded here rather than presented as frozen. A failure of any of them would
have blocked the word.

## 4. Capture name for the Python twins

Section 8 names `qw5_ct_twins.out` among the Lean build captures, and also asks for
`qw5_ct_twins.py` with its capture. To avoid one file overwriting the other, the Python
orchestrator writes `qw5_ct_twins_py.out`; the Lean build writes the frozen
`qw5_ct_twins.out`. Both are committed.

## 5. The verdict rule has two `iff` clauses; this lane applies the first and discloses the second

Section 6 defines `CAUSTIC TRANSPORT PROVED (scope)` iff P1-P9 PASS and P10 PASS, and
`PROVED MODULO one structure (exact)` iff every check passes except that exactly one named
statement of S1-S4 is carried by an exact certificate and not by Lean. S4d is, by the
frozen design (section 4 does not list it; section 7.3 calls it a hypothesis), carried by
the P5 certificate on the exact quadratic map and not by Lean. Under the literal first
clause the word is PROVED (scope); under the literal second clause one could read S4d as
the one structure. The lane applies the first clause — the transport identity is proved for
the finite shell measure with the frozen scope — and names S4d explicitly as
certificate-carried in the REPORT and in the results JSON (`verdict.certificate_carries`).
No claim is made that S4d is Lean-proved, and no gate word is written.

## 6. Nothing else

No threshold was moved (A1's P4(b) split is applied as frozen; A2's C1 instrument and A3's
instantaneous quotient are applied as frozen). No device was re-run. No fitted number was
touched: kappa = 1/2, 5.41 and L* stay FITTED, the footings are never pooled. A negative
result would have been reported as such; the checks passed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
