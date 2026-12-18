# K17 — full Lean certification of the exact K9 \(J_x\) moment integrals

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K17.md` (committed alone
`4e0687015c`) before this script, Lean file or number. Information only; adopts nothing; changes
no gate word. **TVP COMPLETION: \(\kappa=1/2\) DERIVED given TVP-1, TVP-T and the TVP-3 reading;
frozen v3s: \(\kappa=1/2\) FITTED unchanged; footings never pooled.**

## Result

**Verdict: `FULL-JX-MOMENTS-LEAN-CERTIFIED`.**

K9's exact full-\(J_x\) one-point law is
\[
p(y)=\frac{y^2(1+y)^3e^{-3y}}{Z},\qquad y=R/a_0>0,
\]
with
\[
Z=\int_0^\infty y^2(1+y)^3e^{-3y}\,dy=\frac{184}{243},\qquad
I_1=\int_0^\infty y^3(1+y)^3e^{-3y}\,dy=\frac{290}{243},\qquad
I_2=\int_0^\infty y^4(1+y)^3e^{-3y}\,dy=\frac{1712}{729},
\]
and normalised moments \(m_1=I_1/Z=145/92\), \(m_2=I_2/Z=214/69\). K9's values, K9's
\(\kappa_{Jx}=8\sqrt{2461}/(435\sqrt\pi)=0.5147325121477365>1/2\), and every existing theorem
are unchanged. K17 only closes the previously analytic measure-theoretic evaluation in Lean.

## Lean certificate: new 13th library `FullJxMomentsKappa`

`FullJxMomentsKappa.lean` (lane copy identical to `fable_independent_2026/lean_2026/`) proves:

| theorem | statement |
|---|---|
| `full_jx_Z_eq` | \(\int_{\mathrm{Ioi}\,0} y^2(1+y)^3e^{-3y}=184/243\) |
| `full_jx_m1_raw_eq` | \(\int_{\mathrm{Ioi}\,0} y^3(1+y)^3e^{-3y}=290/243\) |
| `full_jx_m2_raw_eq` | \(\int_{\mathrm{Ioi}\,0} y^4(1+y)^3e^{-3y}=1712/729\) |
| `full_jx_m1_eq` | \(I_1/Z=145/92\) |
| `full_jx_m2_eq` | \(I_2/Z=214/69\) |

Private helpers evaluate each monomial \(\int_0^\infty y^n e^{-3y}dy=n!/3^{n+1}\) from
Mathlib's `Real.integral_rpow_mul_exp_neg_mul_Ioi` and Gamma factorial, then split the
four-term polynomial sums using integrability from
`integrableOn_rpow_mul_exp_neg_mul_rpow`. `lake build FullJxMomentsKappa` exits 0 (3444 jobs);
`lake env lean FullJxMomentsKappa.lean` exits 0; each of the five `#print axioms` lines is
`[propext, Classical.choice, Quot.sound]`; `sorryAx` 0. Totals **82 captured theorems / 13
libraries** (five new captured theorems, exactly the five named statements; the private
monomial/integrability/raw-integral helpers are not printed).

## Python checks (`kappa17_full_jx_moments.py`)

Normal **6/6 PASS**, exit 0. MUTATE (`KAPPA17_MUTATE=1`, weight exponent \(3\to2\)) **1/6**,
exit 1: S1–S4 and S6 fail naturally because the mutated integrals/moments/K9 kappa differ; only
S5 (the Lean capture audit) survives. No check is flipped by hand.

| check | normal |
|---|---|
| S1 | \(Z=184/243\) (exact sympy) |
| S2 | \(I_1=290/243\) |
| S3 | \(I_2=1712/729\) |
| S4 | \(m_1=145/92\), \(m_2=214/69\) |
| S5 | Lean file has the five theorems; capture names match; clean axioms |
| S6 | \(\kappa_{Jx}\) from the moments equals \(8\sqrt{2461}/(435\sqrt\pi)\) and \(>1/2\) |

## Scope

- The Lean library certifies the exact measure-theoretic integrals over `Set.Ioi 0`; the
  identification of this law with the frozen v3s scalar remains the K9 derivation.
- No K9/K10/K11/K12/K13/K15 number, theorem, or gate word moves. The TVP completion wording and
  frozen v3s \(\kappa=1/2\) FITTED are unchanged.
- Files: `FROZEN_CRITERIA_K17.md`, `FullJxMomentsKappa.lean`,
  `FullJxMomentsKappa_build.out`, `FullJxMomentsKappa_axioms.out`,
  `kappa17_full_jx_moments.py`, `.out`, `_MUTATE.out`, `kappa17_results.json`,
  `kappa17_results_MUTATE.json`; installed copy and 13th `[[lean_lib]]` in
  `fable_independent_2026/lean_2026/lakefile.toml`; `README.md`, `build.sh` extended.
