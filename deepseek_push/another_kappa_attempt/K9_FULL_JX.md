# K9 — the exact nonlinear J_x one-point law does not land on κ = 1/2

> **Corrected 26 December 2026.** The measured kappa used here, 0.530146 +- 0.037425, is superseded, and every pull and ranking against it with it. In force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt
> (CFG493): 1/2 lies 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K9.md` committed alone
(`50aa6d0e95`), mutation clarification amendment committed alone before the script
(`6796d53b85`). Script `kappa9_full_jx.py` **8/8 PASS** (exit 0); MUTATE
(`KAPPA9_MUTATE=1`, quartic-truncated wrong-sign cubic) **6/8**, J1 and J2 fail as declared
(exit 1). Lean `FullJxKappa.lean` (3 theorems, installed as an eighth library): build exit 0,
axioms all `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0.

**Verdict: `FULL-JX-NONGAUSSIAN-NE-HALF`.** The exact one-point law of the normalizable full
`J_x` branch gives
$$\kappa_{\rm Jx}=\frac{8\sqrt{2461}}{435\sqrt{\pi}}=0.5147325121477365\ldots,$$
which is $+2.9465\%$ above $1/2$ ($+29{,}465$ ppm relative). Equality to $1/2$ would force
$\pi=630016/189225$ rational. The free quadratic Hamiltonian of TVP-1 is therefore
**load-bearing**: the exact nonlinear `J_x` sector cannot supply $\kappa=1/2$.

## 1 · What was open, and what is fixed here

K5 V9 and K8 R6 left the full nonlinear `J_x(A)` one-point law uncomputed. The frozen v3s
response function is
$$J_x(Y)=\Lambda-2a_0^2\,[y-\ln(1+y)],\qquad y=\sqrt{Y}/a_0,$$
so the normalizable potential branch is
$$V(R):=-J_x(R)+\Lambda=2a_0^2\,[y-\ln(1+y)] = R^2-\frac{2}{3}\frac{R^3}{a_0}
+\frac{1}{2}\frac{R^4}{a_0^2}-\frac{2}{5}\frac{R^5}{a_0^3}+\ldots$$
with positive quadratic term, **negative** cubic (magnitude $2/3$ of quadratic at the rms
$R=a_0$) and positive quartic (magnitude $1/2$), matching the K5 V9 magnitudes and K8's
quartic sign. TVP's free quadratic radial law is
$p_{\rm free}(R)\propto R^2e^{-R^2/(2\sigma^2)}$ with $\sigma=a_0/\sqrt3$. Matching the
quadratic term fixes $\beta=3/(2a_0^2)$, hence
$$p(y)=\frac{1}{Z}\,y^2(1+y)^3e^{-3y},\qquad Z=\frac{184}{243}.$$

## 2 · Exact result

The sympy integrals are elementary because the exponent is integer:
$$Z=\int_0^\infty y^2(1+y)^3e^{-3y}\dd y=\frac{184}{243},\qquad
\langle y\rangle=\frac{145}{92},\qquad
\langle y^2\rangle=\frac{214}{69},$$
so
$$\frac{M_2}{M_1}=\frac{\sqrt{\langle y^2\rangle}}{\langle y\rangle}
=\frac{4\sqrt{14766}}{435}=1.117383274656\ldots,$$
and with $\kappa_{\rm PT}=\sqrt{8\pi/3}/(2\pi)$,
$$\boxed{\kappa_{\rm Jx}=\kappa_{\rm PT}\frac{M_2}{M_1}
=\frac{8\sqrt{2461}}{435\sqrt{\pi}}=0.5147325121477365\ldots}$$
The 50-digit mpmath quadrature reproduces this to $<10^{-12}$. If $\kappa_{\rm Jx}=1/2$, then
squaring gives $\pi=630016/189225=3.329454353\ldots$, a rational contradiction. So the
non-hit is exact, not numerical.

## 3 · The temperature family: interpolating P-ME and Gaussian

For $p_c(y)\propto y^2(1+y)^ce^{-cy}$, $c>0$, the same calculation gives:

| $c$ | $\kappa(c)$ | note |
|---|---|---|
| $0^+$ | $2\sqrt2/(3\sqrt\pi)=0.531923$ | P-ME rival limit ($y^2e^{-cy}$ tail) |
| $1$ | $8\sqrt3/(15\sqrt\pi)=0.521176$ | exact |
| $2$ | $\sqrt{21}/(5\sqrt\pi)=0.517088$ | exact |
| $3$ | $8\sqrt{2461}/(435\sqrt\pi)=0.514733$ | TVP-matched full $J_x$ |
| $100$ | $0.502904$ | large-$c$ approach |
| $10^4$ | $0.500291$ | log-grid endpoint |
| $\infty$ | $1/2$ | free Gaussian $p\propto y^2e^{-cy}$ |

J3 scans 161 log-spaced points $c\in[10^{-4},10^4]$ (50 digits; independent `mp.quad`
spot-checks at $c=0.1,3,100$): $\kappa(c)>1/2$ at every point, decreasing with $c$, no
finite root. The large-$c$ approach is $\kappa(c)-1/2\simeq0.02913/\sqrt c$ (log-log slope
$-0.4994$, $c=10^2$–$10^4$), the cubic first-order tail. The endpoints connect the earlier
P-ME rival ($0.531923$) and the Gaussian ($0.5$); the full nonlinear family never reaches
$1/2$ at finite $c$. (Monotonicity is numerical here; only the c=3 non-hit is an exact
algebraic theorem.)

## 4 · The wrong-sign branch is not normalizable

Taking $+J_x$ as the energy (instead of $-J_x+\Lambda$) gives the weight
$\propto\exp(+3[y-\ln(1+y)])$; its exponent has derivative $g'(y)=3y/(1+y)>0$ and grows
linearly, $g(1,5,10,20,50)=0.92,9.62,22.81,50.87,138.20$, so the partition integral diverges
(truncated values at $L=5,10,15$: $1.30\times10^5$, $2.74\times10^{11}$,
$6.52\times10^{17}$). There is no normalizable Gibbs state on that sign; the only
normalizable full-$J_x$ branch is $V=-J_x+\Lambda$, whose exact law is the one above.

## 5 · What this means for TVP and frozen v3s

- **TVP-1's free quadratic Hamiltonian is not a convenience**; replacing it by the full
  nonlinear $J_x$ branch moves $\kappa$ from $1/2$ to the exact $0.5147325$ (+2.95%). A UV
  completion that keeps exact $\kappa=1/2$ must reduce to the free quadratic sector at
  $R\sim a_0$ (or cancel the cubic/quartic terms).
- **Record comparison (J6).** With the record's $\kappa_{\rm meas}=0.530146\pm0.037425$:
  $z(1/2)=+0.806$ ($\chi^2=0.649$), $z(\kappa_{\rm Jx})=+0.412$ ($\chi^2=0.170$); both are
  consistent, and the exact nonlinear value actually sits closer to the central value
  ($\Delta\chi^2=0.479$). This is not evidence for $J_x$; it is a reminder that current
  data do not pin $\kappa$ below the few-percent level. A $\sim1.5\%$ measurement of $a_0$
  would separate $\kappa_{\rm Jx}$ from $1/2$ at $2\sigma$; a $\sim3\%$ one separates the
  P-ME rival $0.531923$.
- **No gate or record word moves.** Frozen v3s keeps $\kappa=1/2$ FITTED (the v3s action
  contains no $T_{\rm dS}$/$a_T$ coupling); the TVP completion keeps
  $\kappa=1/2$ DERIVED given TVP-1, TVP-T and the TVP-3 reading, with TVP-1's specified free
  quadratic sector now shown to be necessary. Footings are never pooled.

## 6 · Lean certificate

`FullJxKappa.lean` (installed in `fable_independent_2026/lean_2026`, `[[lean_lib]]` entry;
default targets unchanged):
- `full_jx_kappa_sq`: $k_{\rm Jx}^2=157504/(189225\pi)$;
- `full_jx_kappa_ne_half`: $k_{\rm Jx}\ne1/2$ (equality makes $\pi$ rational);
- `full_jx_kappa_gt_half_of_pi_lt`: $k_{\rm Jx}>1/2$ given the elementary bound
  $\pi<630016/189225$.

Lean certifies the algebraic identities, not the measure integral; the integral evaluation
is analytic/sympy plus 50-digit mpmath. All three theorems depend only on
`[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.

## 7 · Files

- `FROZEN_CRITERIA_K9.md` — charter + mutation amendment (`50aa6d0e95`, `6796d53b85`).
- `kappa9_full_jx.py`, `.out`, `_MUTATE.out`, `kappa9_results.json`, `kappa9_results_MUTATE.json`.
- `FullJxKappa.lean`, `FullJxKappa_build.out`, `FullJxKappa_axioms.out`; installed copy in
  `fable_independent_2026/lean_2026/` with its `[[lean_lib]]` entry.
- `build.sh` updated to run K9 normal/MUTATE and the FullJxKappa build/axioms.
