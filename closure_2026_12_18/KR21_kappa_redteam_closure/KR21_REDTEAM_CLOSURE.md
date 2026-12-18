# KR21 — kappa closure red-team: what closes, what does not, and the corrected close value

Lane `closure_2026_12_18/KR21_kappa_redteam_closure`. Charter `FROZEN_CRITERIA.md` committed
alone (`91b63a5615`) before this script, outputs or note. Information only; adopts nothing;
changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled.**

**Verdict: `CLOSURE-REDTEAM-CORRECTED`.**

## 1 · The exact answer to "what is actually 1/2?"

The exact conditional chain is

\[
a_T=\alpha\,\frac{cH_\Lambda}{2\pi}\ \ (\text{TVP-T}:\alpha=1),\qquad
a_0=\sqrt{\frac{3\pi}{8}}\,a_T,\qquad
\kappa=\frac{a_0}{c\sqrt{G\rho_\Lambda}}=\frac{\alpha}{2}.
\]

So **\(\kappa=1/2\iff\alpha=1\)**. The 3D Gaussian ratio is
\(M_2/M_1=\sqrt{3\pi/8}=\pi/Z\), \(Z=\sqrt{8\pi/3}\), so it cancels \(Z\) identically; it does
not by itself fix 1/2. Unruh–KMS matching gives \(\alpha=2\pi\), \(\kappa=\pi\). The residual
choice is a physical normalisation, not a statistical consequence of TVP-1. The hidden
dimensionful stiffness is \(K=16\hbar/(c^2H_\Lambda)\) (for \(E=\tfrac12K|A|^2\)); it is absent
from the K14 DAG's input count.

**K18 correction.** The two K18 expressions are

\[
\frac{a_0}{cH}=\frac{1}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac{1}{2Z}=0.1727470747,
\qquad
\kappa_{\rm TVP}=\frac{\sqrt{8\pi/3}}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac12.
\]

The uniform critical-density sphere at \(R_H=c/H\) has Newtonian surface gravity
\(g(R_H)=cH/2\) and **its own** coefficient
\(\kappa_{\rm sph}=(cH/2)/(c\sqrt{G\rho_\Lambda})=Z/2=1.447202509\), not 1/2. One gets
\(\kappa_{\rm sph}=1/2\) only after defining \(a_0:=g(R_H)/f\) with \(f=Z\), i.e.
\(a_0:=g(R_H)/\sqrt{8\pi/3}\); in general \(\kappa_{\rm sph}(f)=Z/(2f)\). Thus K18's
"two routes" are **one coefficient in two normalisation dresses** — an algebraic consistency
check, not independent support. The phrase "the shared 1/2 is the critical-sphere geometry" is
withdrawn: TVP's 1/2 is the thermal denominator at \(\alpha=1\); the sphere's 1/2 is
\(g(R_H)/cH\). They share the number, not an independent derivation.

## 2 · Corrected closest-rival ranking (K11/K15 fix)

For isotropic generalized Gaussians \(p_d(r)\propto r^{d-1}e^{-\lambda r^p}\),

\[
\kappa(d,p)=\frac{\sqrt{8\pi/3}}{2\pi}
\frac{\sqrt{\Gamma((d+2)/p)\Gamma(d/p)}}{\Gamma((d+1)/p)}.
\]

| candidate | κ | gap from 1/2 | status |
|---|---:|---:|---|
| 3D Gaussian (3,2) | 0.500000000 | 0 | TVP; exact conditional |
| closest anywhere (2,4) | 0.500475828 | +0.0952 % | geometry-excluded |
| **(3,3)** | **0.490140462** | **−1.9719 %** | **closest 3+1D non-Gaussian rival** |
| (3,4) ("p=4" in K11) | 0.485491772 | −2.9016 % | not nearest d=3 |
| (4,2) ("d=4" in K11) | 0.490070129 | −1.9860 % | geometry-excluded, not nearest row |
| P-ME (3,1) | 0.531923041 | +6.3846 % | |
| full Jx c=3 | 0.514732512 | +2.9465 % | exact full-Jx law |
| full Jx rms-matched | 0.510629823 | +2.1260 % | best parameter-free frozen-action value |

K11's "nearest fixed-d=3 rivals p=4 (2.902%) and Jx (2.947%)" and "nearest row overall d=4
Gaussian (1.986%)" are wrong: **(3,3)=0.490140** is closer than all of them and is in K6's
own 36-entry grid. K15's Lean mapping of its ten rows is correct, but the ten-row ladder is
incomplete; the sharpest admissible rival needs \(\sigma(a_0)/a_0\lesssim0.99\%\) to separate
at 2σ, not ~1.5%.

## 3 · Full nonlinear \(J_x\): the real parameter-free computation

- c=3 quadratic matching: \(Z=184/243\), \(\langle y\rangle=145/92\),
  \(\langle y^2\rangle=214/69\), \(\kappa_{Jx}=8\sqrt{2461}/(435\sqrt\pi)=0.5147325121\)
  (+2.9465%).
- rms matching \(E[y^2]=1\): \(c_*=6.608554342\),
  \(\kappa_{Jx,\rm rms}=0.5106298227\) (+2.1260%).
- The full family is strictly decreasing between 0.531923 (c→0⁺) and 0.5 (c→∞), above 1/2 at
  every finite c; exact 1/2 needs the free quadratic TVP-1 sector. Tuned positive counterterms
  restore 1/2 at \(\delta_p^*=0.180722,0.036517,0.009756,0.002918\) (4.87–18.1% of the
  natural coefficient), i.e. codimension-1 tuning.
- Closest natural 3+1D non-Gaussian value is (3,3) at −1.972%; closest full-Jx value is
  rms-matched +2.126%. Both are "close" but neither is exact.

## 4 · Data closure: the K11 error bar was obsolete

`kappa3_checks.py` builds \(0.530146\pm0.037425\) from \(0.465\pm0.076\) and
\(0.551\pm0.043\); the record marks both inputs superseded/forbidden and quotes the allowed
BTFR \(0.450\pm0.073\) (and CFG493 \(0.417\pm0.095\)). Recomputing:

| measurement | \(z(1/2)\) | \(z(Jx,c=3)\) | \(z(Jx,rms)\) | \(z(P-ME)\) |
|---|---:|---:|---:|---:|
| old 0.530146 ± 0.037425 | 0.8055 | 0.4118 | 0.5215 | 0.0475 |
| allowed BTFR 0.450 ± 0.073 | 0.6849 | 0.8867 | 0.8305 | 1.1222 |
| CFG493 0.417 ± 0.095 | 0.8737 | 1.0288 | 0.9856 | 1.2097 |
| SPARC RAR-exp 0.4791 ± 0.060 | 0.3483 | 0.5939 | 0.5255 | 0.8804 |

With the old pair \(J_x\) is closer to the central value than 1/2; with the allowed quote
1/2 is closer. The sign is not robust. No current measurement separates 1/2 from Jx, (3,3)
or P-ME; all are within ~1σ. (Independent SPARC fit quoted in the red team: RAR-exp
κ=0.479±0.060; the three-shape spread 0.12 is 8× the 1/2–Jx gap.)

## 5 · Minimal honest closure and corrections to the record

**Minimal closure:** frozen v3s **κ = 1/2 FITTED**; TVP completion **κ = 1/2 conditional**
(DERIVED-IN-TV) given TVP-1, TVP-T (\(\alpha=1\)), TVP-3 moment reading and the quantum
expectation-value reading; K18 is **one coefficient in two normalisations**, not independent
support; best parameter-free frozen-action value **0.510630 (+2.13%)**, not 1/2; closest
3+1D rival **(3,3) 0.490140 (−1.97%)**.

New red-team items to fix in the next working version (the published v1.11 PDF is deposited
and unchanged):

1. K18 note/README: withdraw "shared 1/2 is the critical-sphere geometry"; state sphere
   \(\kappa=Z/2=1.4472\) without the \(a_0:=g/Z\) footing; fix the symbol collision
   \(Z=\sqrt{8\pi/3}\) vs \(Z_{\rm foot}=2Z\) in the K18 charter.
2. K11/K15: add (3,3) to the rival ladder; correct "nearest rival" and the ~3% precision
   highlight (nearest admissible rival needs ~1.45% at 2σ for p=4, ~0.99% for (3,3)).
3. K11/paper: replace 0.530146±0.037425 with allowed BTFR 0.450±0.073 / CFG493 / SPARC;
   remove "Jx closer than 1/2" and "9/11 within 2σ" claims.
4. K14/OWNER_DECISION: count TVP-3's quantum expectation-value reading as an input (or define
   TVP-3 to include it); add the missing Friedmann→TVP-T DAG edge.
5. Flagship v1.11: stale "Eight libraries are installed" (`paper/kappa_half_flagship_2026.tex:734`)
   and review's L3 attribution (L3 checks only 59/10) need correction in a v1.12 working copy.
6. K16: "single real canonical scalar" is a shape realization only; \(\partial\phi\) has
   acceleration dimensions only if \(\phi\) is a potential, and the thermal variance factor
   is not derived. Keep "realization only".
7. Thermal-gas/new-physics test: \(a=Hv\), \(T_{\rm dS}\) gives \(m=16\hbar H/c^2\)
   exactly, but this is a bijection \( \alpha=1\leftrightarrow m=16m_H\) — not a derivation;
   the gas is physically dead (\(mc^2=32\pi k_BT_{\rm dS}\), abundance \(e^{-32\pi}\), thermal
   wavelength exceeds the horizon). No new equation in the bounded brute-force search fixed
   \(\alpha=1\); the residual freedom is circumference vs radius of the thermal circle.

## 6 · Checks and files

`kr21_redteam_closure.py` normal **9/9 PASS** exit 0; MUTATE (rival exponent 3→4 and old
superseded measurement as primary) **4/9** exit 1 (C2, C5, C6, C7, C8 fail; C0, C1, C3, C4
pass). No number changes to K9/K12/K13/K15/K17/K18 or any gate word.
Files: `FROZEN_CRITERIA.md`, `kr21_redteam_closure.py`, `.out`, `_MUTATE.out`,
`kr21_results.json`, `kr21_results_MUTATE.json`, this note.
