# KR23 — full-Jx RMS-matched κ close value, crisp Lean certificate

Lane `closure_2026_12_18/KR23_rms_jx_close_lean`. Charter committed **alone** before this lane's
Lean file, script, outputs or numbers (a scratch algebra check was done pre-charter; no lane
file existed before this commit). Information only; adopts nothing; changes no gate word;
**frozen v3s κ = 1/2 FITTED unchanged; footings never pooled.**

## Question

The full-Jx measure \(p_c(y)\propto y^2(1+y)^c e^{-cy}\) has, by integration by parts, the exact
recurrence
\[
c\,\mathbb E[y^2]=3+4\,\mathbb E[y].
\]
At the RMS-matched point \(\mathbb E[y^2]=1\) this gives
\(\mathbb E[y]=(c-3)/4\) and the TVP Gaussian-dictionary ratio gives the exact identity
\[
\kappa^2=\frac{32}{3\pi(c-3)^2}.
\]
The committed rational enclosure `astra_63_push/day17/rms.py` places the unique root in
\(6.608554<c<6.608555\). Certify the consequence in Lean: `0.5106 < κ < 0.5107`, i.e.
**1/2 < κ < 1/2 + 0.0107**, a close value, not a derivation of frozen v3s.

## Frozen checks (F0–F6)

- **F0** New 16th Lean library `RmsJxKappa` proves four statements:
  `rms_jx_kappa_sq` (exact squared formula), `rms_jx_kappa_pos`,
  `rms_jx_kappa_bracket` (given the rational c bracket and π bounds),
  `rms_jx_close_to_half` (`1/2 < κ ∧ κ-1/2 < 0.011`).
- **F1** `lake build RmsJxKappa` exit 0; `lake env lean RmsJxKappa.lean` exit 0; all
  `#print axioms` lines `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.
- **F2** Captures record the four names; total becomes **98 captured theorems / 16 libraries**
  (94 + 4).
- **F3** Python `kr23_rms_jx_close.py` normal **6/6 PASS** exit 0: S1 recurrence residual,
  S2 exact m=(c-3)/4, S3 numeric κ vs exact formula, S4 q=1 bracket signs at
  6.608554/6.608555, S5 bracket 0.5106<κ<0.5107, S6 Lean capture names.
- **F4** MUTATE (`KAPPA_KR23_MUTATE=1`) changes the recurrence coefficient B from 4 to 3
  (the natural wrong-order substitution); declared **2/6**, exit 1 (S4 and S6 survive;
  S1,S2,S3,S5 fail on computed values; no hand flips).
- **F5** Wording unchanged on frozen v3s and gate words; no number in K9–K22 changes.
- **F6** Installed in `fable_independent_2026/lean_2026` with its own `[[lean_lib]]` entry;
  defaultTargets unchanged.

Verdict: `RMS-JX-CLOSE-LEAN-CERTIFIED`. The recurrence and c bracket are named hypotheses;
the algebra and rational-arithmetic consequence are machine-checked.
