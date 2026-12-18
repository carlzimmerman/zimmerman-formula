# KR23 — full-Jx RMS-matched κ close value, crisp Lean certificate

Lane `closure_2026_12_18/KR23_rms_jx_close_lean`. Charter `FROZEN_CRITERIA.md` committed alone
(`84981e62f7`) before this lane's Lean file/script/output. Information only; adopts nothing;
changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled.**

**Verdict: `RMS-JX-CLOSE-LEAN-CERTIFIED`.**

## Crisp statement

For the full-Jx measure \(p_c(y)\propto y^2(1+y)^c e^{-cy}\), integration by parts gives exactly
\[
c\,\mathbb E[y^2]=3+4\,\mathbb E[y].
\]
At the RMS-matched point \(\mathbb E[y^2]=1\),
\[
\mathbb E[y]=\frac{c-3}{4},\qquad
\kappa^2=\frac{32}{3\pi(c-3)^2}.
\]
The committed rational enclosure `astra_63_push/day17/rms.py` places the unique root in
\[
6.608554<c<6.608555.
\]
With \(3.1415<\pi<3.1416\), the Lean certificate proves
\[
0.5106<\kappa<0.5107,\qquad \frac12<\kappa,\qquad \kappa-\frac12<0.011.
\]
Numerically \(\kappa=0.510629822738\), i.e. \(2.126\%\) above \(1/2\). This is a close value,
not a derivation of frozen v3s.

## Lean certificate: new 16th library `RmsJxKappa`

| theorem | statement |
|---|---|
| `rms_jx_kappa_sq` | from \(c q=3+4m,\ q=1,\ \kappa=\frac{\sqrt{8\pi/3}}{2\pi}\frac{\sqrt q}{m}\): \(\kappa^2=\frac{32}{3\pi(c-3)^2}\) |
| `rms_jx_kappa_pos` | same hypotheses: \(0<\kappa\) |
| `rms_jx_kappa_bracket` | plus \(6.608554<c<6.608555,\ 3.1415<\pi<3.1416\): \(0.5106<\kappa<0.5107\) |
| `rms_jx_close_to_half` | same: \(1/2<\kappa\land \kappa-1/2<0.011\) |

`lake build RmsJxKappa` exit 0 (3149 jobs); `lake env lean RmsJxKappa.lean` exit 0; all four
`#print axioms` lines `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0. With the
existing 15 Kappa libraries the total is **98 captured theorems / 16 libraries**.

## Python checks

`kr23_rms_jx_close.py`: normal **6/6 PASS** exit 0; MUTATE (`KAPPA_KR23_MUTATE=1`, recurrence
coefficient \(B=4\to3\)) **2/6** exit 1 (S4 and S6 survive; S1, S2, S3, S5 fail on computed
values; no hand flips). The script recomputes the moments by quadrature, checks the exact
recurrence, the root bracket signs \(q(6.608554)>1>q(6.608555)\), and the bracket.

## Scope

- The Lean theorems are conditional on the named recurrence (`hrec`) and rational c bracket
  (`hc_lo,hc_hi`); the recurrence is exact integration by parts and the bracket comes from
  `astra_63_push/day17/rms.py`'s rational-arithmetic residual enclosure, not re-proved here.
- No K9–K22 number, gate word or frozen v3s \(\kappa=1/2\) FITTED is changed.
- Files: `FROZEN_CRITERIA.md`, `RmsJxKappa.lean`, `RmsJxKappa_build.out`,
  `RmsJxKappa_axioms.out`, `kr23_rms_jx_close.py`, `.out`, `_MUTATE.out`,
  `kr23_results.json`, `kr23_results_MUTATE.json`, this note; installed copy and 16th
  `[[lean_lib]]` in `fable_independent_2026/lean_2026/lakefile.toml`.
