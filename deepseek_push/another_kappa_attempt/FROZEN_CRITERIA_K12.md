# FROZEN CRITERIA — K12: large-c asymptotics and exact integer-c values of the temperature family

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the formal K12 script,
Lean file or committed numbers. **Disclosure:** the rescaled Gaussian-moment series and the
c=1..6 exact values were computed in a terminal exploration before this charter; the criteria
below are fixed now and are not tuned to those numbers. K12 is a mathematical continuation of
K9's temperature family; no new physics parameter is introduced; frozen v3s is untouched.

## Setup

K9's temperature family is
$$p_c(y)\propto y^2(1+y)^c e^{-cy}=y^2\exp\!\big[-c\,h(y)\big],\qquad
h(y)=y-\ln(1+y)=\frac{y^2}{2}-\frac{y^3}{3}+\frac{y^4}{4}-\frac{y^5}{5}+\ldots,$$
with $\kappa(c)=\kappa_{\rm PT}\sqrt{\langle y^2\rangle}/\langle y\rangle$ and
$c>0$. The TVP-matched full $J_x$ law is $c=3$. K9's grid found $\kappa(c)>1/2$ decreasing,
$\kappa(c)-1/2\simeq0.02913/\sqrt c$ for large $c$, and exact values at integer $c$.

Large-$c$ rescaling: $z=\sqrt c\,y$, $\varepsilon=c^{-1/2}$. Then
$$-c\,h(z/\sqrt c)=-\frac{z^2}{2}+\varepsilon\frac{z^3}{3}
-\varepsilon^2\frac{z^4}{4}+\varepsilon^3\frac{z^5}{5}-\ldots,$$
and $\kappa(c)$ has an asymptotic series in $\varepsilon$ from Gaussian moments
$\int_0^\infty z^n e^{-z^2/2}\dd z$.

## Criteria (PASS/FAIL fixed before formal script)

| id | criterion | PASS condition |
|---|---|---|
| C0 | exact integer-c values c=1..6 | sympy moments/κ match the six listed closed forms below to exact rational simplification; each $\kappa_c^2=r_c/\pi$ with rational $r_c$; $4r_c>16/5$ for all six, so equality to 1/2 would force a rational $\pi>16/5$ (contradicting $\pi<16/5$); all six $\kappa_c>1/2$ |
| C1 | monotone sequence c=1..6 | $\kappa_1>\kappa_2>\cdots>\kappa_6>1/2$, report values; compare to K9's c=1,2,3 entries to $10^{-12}$ |
| C2 | asymptotic coefficients A0..A5 | symbolic Gaussian-moment series gives $\kappa(c)=\frac12+\sum_{n=1}^{5}a_n\varepsilon^n+O(\varepsilon^6)$ with $a_1=\sqrt2(16-5\pi)/(8\sqrt\pi)=0.029126449961\ldots$, $a_2=(225\pi^2-666\pi-128)/(144\pi)=0.000796400182\ldots$, $a_3=-0.016589694923\ldots$, $a_4=0.002933832511\ldots$, $a_5=0.013813862233\ldots$; verify sympy exact forms and numeric values |
| C3 | match K9 grid and slope | the 5-term series reproduces K9's $c=100$ value $0.502904$ within $10^{-6}$ and $c=10^4$ value $0.500291$ within $10^{-7}$; log-log slope of $\kappa(c)-1/2$ on $c=10^4$–$10^6$ is within $0.01$ of $-1/2$; $a_1$ agrees with K9's fitted coefficient $0.02913$ to $10^{-5}$ |
| C4 | sign structure | $a_1>0$ (uses $\pi<16/5$); $a_2>0$; $a_3<0$; report signs; the family approaches $1/2$ from above with leading $c^{-1/2}$ |
| C5 | verdict | temperature family has no finite-c root in the tested range; exact integer c=1..6 never hit 1/2; large-c law is $1/2+a_1c^{-1/2}+\cdots$ with $a_1>0$; K9 grid confirmed; no gate word moves; frozen v3s unchanged |
| C6 | Lean boundary | new Lean library `TemperatureKappa` (if installed) proves exact c=1 and c=2 squares/non-hits/conditional $>1/2$ and $a_1>0$; build exit 0, axioms allowed, `sorryAx` 0; if a theorem cannot close it is deleted with named blocker, never `sorry` |

The six exact integer-c forms to verify in C0–C1:
$$\kappa_1=\frac{8\sqrt3}{15\sqrt\pi},\quad
\kappa_2=\frac{\sqrt{21}}{5\sqrt\pi},\quad
\kappa_3=\frac{8\sqrt{2461}}{435\sqrt\pi},\quad
\kappa_4=\frac{4\sqrt{258267}}{2235\sqrt\pi},\quad
\kappa_5=\frac{8\sqrt{4977943}}{19669\sqrt\pi},\quad
\kappa_6=\frac{32\sqrt{312747}}{19755\sqrt\pi}.$$

## Declared mutation

`KAPPA12_MUTATE=1`: omit the cubic term $\varepsilon z^3/3$ from the rescaled exponent
(replace it by 0). Expected: the $c^{-1/2}$ coefficient $a_1$ becomes 0 (or the computed
coefficient no longer equals 0.029126449961), so C2 and C3 fail as declared; exits 1.

## Scope

Exact algebra in sympy + Gaussian moment identities; numerical verification against K9's
50-digit grid; Lean covers the algebraic squares/signs, not the integral definition of the
moments. Information only relative to frozen v3s; footings never pooled.
