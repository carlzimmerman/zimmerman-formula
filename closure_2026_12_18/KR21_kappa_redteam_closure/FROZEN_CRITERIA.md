# KR21 — kappa closure red-team: what actually closes, and the corrected close value

Lane `closure_2026_12_18/KR21_kappa_redteam_closure`. Charter committed **alone**, before any
script, run or number. Information only; adopts nothing; changes no gate word; **frozen v3s
κ = 1/2 FITTED unchanged; footings never pooled**.

## Why this lane exists

The 10-agent red team of 2026-12-18 found that the K18 two-route agreement is exact algebra but
is not independent support, that K11's empirical comparison used a superseded κ measurement,
and that K11's "nearest rival" ranking omitted the `(d,p)=(3,3)` row of K6's own grid. The user
asked for closure: either exact 1/2 or a real computation showing what value follows and how
close it is. This lane independently recomputes the corrected quantities and states the
minimal honest closure.

## Frozen checks (R0–R8)

- **R0 exact K18 algebra / normalisation.** With \(Z=\sqrt{8\pi/3}\) and \(Z_{\rm foot}=2Z\):
  \[
  \frac{a_0}{cH}=\frac{1}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac{1}{2Z}=0.1727470747,\qquad
  \kappa_{\rm TVP}=\frac{\sqrt{8\pi/3}}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac12.
  \]
  The uniform critical sphere has \(g(R_H)=cH/2\); its own coefficient is
  \(\kappa_{\rm sph}=Z/2=1.447206\) unless one defines \(a_0:=g/f\) with \(f=Z\); then
  \(\kappa_{\rm sph}(f)=Z/(2f)=1/2\) iff \(f=Z\). The K18 agreement is a consistency check,
  not independent support.
- **R1 alpha family.** \(a_T=\alpha\,cH/(2\pi)\) with the 3D Gaussian dictionary gives
  \(\kappa=\alpha/2\); \(\alpha=1\) gives 1/2, Unruh \(\alpha=2\pi\) gives \(\pi\).
- **R2 closest 3+1D non-Gaussian rival.** For isotropic generalized Gaussians
  \(p_d(r)\propto r^{d-1}e^{-\lambda r^p}\),
  \(\kappa(d,p)=\kappa_{PT}\sqrt{\Gamma((d+2)/p)\Gamma(d/p)}/\Gamma((d+1)/p)\).
  Check \(\kappa(3,3)=0.4901404620\) (gap \(-0.009859538\), \(-1.972\%\)): closer to 1/2
  than \((3,4)=0.4854918\) (K11's stated d=3 rival) and than \((4,2)=0.4900701\) (K11's
  stated nearest row). \((2,4)=0.500475828\) is the closest anywhere (0.095%) but excluded by 3+1D.
- **R3 full \(J_x\).** \(c=3\): \(\kappa_{Jx}=8\sqrt{2461}/(435\sqrt\pi)=0.5147325121\)
  (\(+2.9465\%\)); rms-matched \(c_*=6.60855434\),
  \(\kappa=0.5106298227\) (\(+2.1260\%\)). The best parameter-free frozen-action value is the
  rms-matched number; exact 1/2 needs the free quadratic TVP sector.
- **R4 corrected empirical comparison.** Verify the record's
  \(\kappa_{\rm meas}=0.530146\pm0.037425\) came from \(0.465\pm0.076\) and
  \(0.551\pm0.043\), both documented as superseded/forbidden in the record. Recompute
  \(z/\chi^2\) for 1/2 and rivals with (a) the allowed BTFR \(0.450\pm0.073\), (b) CFG493
  \(\kappa_\Lambda=0.417\pm0.095\), and (c) the independent SPARC RAR-exp value
  \(0.4791\pm0.0361\) (floor-quadrature 0.060 as reported). State that the sign of
  "Jx closer than 1/2" is not robust and the data do not separate 1/2 from the nearest rivals.
- **R5 minimal honest closure wording.** The note must state: frozen v3s \(\kappa=1/2\)
  FITTED; TVP completion \(\kappa=1/2\) conditional on TVP-1, TVP-T (α=1), TVP-3 moment and
  quantum-expectation readings; K18 is one coefficient/two rewritings; best parameter-free
  frozen-action value 0.510630 (+2.13%), not 1/2; closest 3+1D rival 0.490140 (−1.97%).
- **R6 mutation, natural.** `KAPPA_KR21_MUTATE=1` swaps the rival exponent p=3→4 in the Python
  formula and marks the old superseded κ measurement as accepted; no check is conditionally
  negated or overridden. Declared result: normal **9/9 PASS exit 0**; MUTATE **4/9**, exit 1
  (R2, R4a/b/c, R3 maybe? fixed in script design; declare exact failures in the note).
- **R7 files.** Script `kr21_redteam_closure.py`, outputs normal/MUTATE, JSON results,
  `KR21_REDTEAM_CLOSURE.md`. No existing frozen note or Lean theorem is rewritten.

## Wording

**κ = 1/2 is FITTED in frozen v3s and CONDITIONALLY DERIVED in TVP given TVP-1, TVP-T and the
TVP-3 reading; no gate word moves; footings never pooled.** Verdict to be
`CLOSURE-REDTEAM-CORRECTED`.
