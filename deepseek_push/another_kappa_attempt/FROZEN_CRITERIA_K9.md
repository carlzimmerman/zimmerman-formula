# FROZEN CRITERIA — K9: the exact nonlinear J_x one-point law and the fate of κ = 1/2

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the formal K9 script,
Lean file, note or committed numbers. **Disclosure:** an exploratory sympy integration of the
c = 3 radial weight was run in the terminal before this charter was frozen; it suggested the
closed form recorded below. The criteria below are fixed now and are not tuned to that value.
Original K5–K8 files and the flagship v1.2 are unchanged; this is a new follow-up lane.

## Why this lane

K5 V9 and K8 R6 left one technical step open: TVP's one-point law is the free quadratic
Gaussian, while the frozen v3s action uses the full
$$J_x(Y)=\Lambda-2a_0^2\,[y-\ln(1+y)],\qquad y=\sqrt{Y}/a_0,\qquad R=|\mathbf A|=a_0 y\ \ (\text{static }Y=R^2),$$
whose Taylor series has O(1) cubic and quartic terms at the rms ($2/3$, $1/2$ in magnitude).
K8 bounded the quartic deformation perturbatively. This lane computes the exact nonlinear
one-point law of the normalizable branch and asks whether it still lands on $\kappa=1/2$.

## Definitions fixed by this charter

- Normalizable branch: $V(R):=-J_x(R)+\Lambda=2a_0^2[y-\ln(1+y)]\ge 0$, with positive quadratic
  term $V\sim R^2$, negative cubic $-2R^3/(3a_0)$ and positive quartic $R^4/(2a_0^2)$.
- 3D Gibbs radial law: $p(R)\propto R^2 e^{-\beta V(R)}$, $R\in[0,\infty)$.
- TVP matching fixes $\beta$ by matching the quadratic term to the free TVP Gaussian
  $p_{\rm free}(R)\propto R^2 e^{-R^2/(2\sigma^2)}$ with $\sigma=a_0/\sqrt3$:
  $\beta = 3/(2a_0^2)$, so the exponent is $3[y-\ln(1+y)]$ and
  $$p(y)=\frac{1}{Z} y^2(1+y)^3 e^{-3y},\qquad Z=\int_0^\infty y^2(1+y)^3 e^{-3y}\dd y .$$
- Moments: $m_1=\langle y\rangle$, $m_2=\langle y^2\rangle$, $M_1=a_0 m_1$, $M_2=a_0\sqrt{m_2}$,
  $\kappa_{\rm Jx}=\kappa_{\rm PT} M_2/M_1$ with $\kappa_{\rm PT}=\sqrt{8\pi/3}/(2\pi)$.
- For the temperature-family diagnostic use
  $p_c(y)\propto y^2(1+y)^c e^{-cy}$ with $c>0$; $c=3$ is the TVP-matched member and
  $c\to 0^+$ / $c\to\infty$ are the endpoints.

## Criteria (PASS/FAIL fixed before formal script)

| id | criterion | PASS condition |
|---|---|---|
| J0 | Taylor audit of $V/a_0^2=y^2-\frac23 y^3+\frac12 y^4-\frac25 y^5+\mathcal O(y^6)$ vs K5 V9 magnitudes ($2/3$, $1/2$) | sympy residual 0; coefficients exact; cubic sign negative, quartic positive |
| J1 | exact c=3 Gibbs moments and landing | sympy exact: $Z=184/243$, $m_1=145/92$, $m_2=214/69$, $M_2/M_1=4\sqrt{14766}/435$, $\kappa_{\rm Jx}=8\sqrt{2461}/(435\sqrt{\pi})$; numeric matches to $10^{-12}$ |
| J2 | exact non-hit of 1/2 | $\kappa_{\rm Jx}>0.5$; equality would force $\pi=630016/189225$ rational (contradiction); report exact shift in ppm |
| J3 | temperature family $c\in[10^{-4},10^4]$ (161 log points, 50-digit quadrature) | $\kappa(c)>0.5$ at every point; decreasing with $c$ within numerical tolerance; $c\to0^+$ limit $0.531923$ (P-ME) and $c\to\infty$ limit $0.5$ (Gaussian); no finite root |
| J4 | wrong-sign branch $+J_x$ as energy | partition integral diverges (exponent grows as $3(y-\ln(1+y))\to+\infty$); no normalizable Gibbs state; recorded as no-go |
| J5 | large-$c$ approach | $\kappa(c)-0.5$ positive and scales as $c^{-1/2}$ over $c=10^2$–$10^4$ (fit slope reported; diagnostic only) |
| J6 | record comparison | $\kappa_{\rm meas}=0.530146\pm0.037425$: report $z(0.5)=+0.806$, $z(\kappa_{\rm Jx})=+0.412$, $\Delta\chi^2=0.479$; both consistent; no gate/record word moves |
| J7 | verdict | exact nonlinear J_x branch gives $\kappa=0.5147325\ne1/2$; TVP-1's free quadratic Hamiltonian is load-bearing; frozen v3s unchanged |

## Declared mutation

`KAPPA9_MUTATE=1`: replace the cubic term in the exponent by its negative (wrong cubic sign,
i.e. $3[y+\frac13 y^3-\ln(1+y)]$ behaviour) before integration. Expected: J1 exact rational
moments fail and J2 non-hit value fails; exits 1. If the mutation passes, the checks are not
testing the sign.

## Scope and honesty

The integral/moment evaluation is analytic (sympy) and numerical (mpmath 50 digits); Lean
certifies the exact rational moment identities and the algebraic non-hit $\kappa\ne1/2$ (and
$\kappa>1/2$), not the measure-theoretic integral itself. This lane adds no parameter, adopts
nothing beyond the already-adopted TVP completion, changes no frozen v3s gate word, and never
pools footings.

## Amendment (2026-12-17, before the formal K9 script)

The declared mutation wording above is clarified algebraically and this amendment is committed
alone before the script: `KAPPA9_MUTATE=1` replaces the full potential by the quartic-truncated
**wrong-sign cubic** potential
$$V_{\rm mut}/a_0^2=y^2+\frac{2}{3}y^3+\frac{1}{2}y^4,\qquad
\beta V_{\rm mut}=\frac{3}{2}y^2+y^3+\frac{3}{4}y^4,$$
so the cubic term has the opposite sign from $V=-J_x+\Lambda$ while the quartic term keeps the
integral normalisable. The earlier parenthetical $3[y+\frac13y^3-\ln(1+y)]$ was algebraically
incorrect (it cancels the cubic); the intended test is the wrong-sign cubic above. Expected:
exact rational moments J1 fail, non-hit J2 value fail; exit 1.
