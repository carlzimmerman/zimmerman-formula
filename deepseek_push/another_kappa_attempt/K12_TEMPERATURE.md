# K12 — large-c asymptotics and exact integer-c values of the temperature family

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K12.md` committed alone
(`ba9cb2d98d`). Script `kappa12_temperature.py` **7/7 PASS** (exit 0); MUTATE
(`KAPPA12_MUTATE=1`, cubic term $\varepsilon z^3/3$ omitted from the rescaled exponent) **3/7**,
C2/C3/C4/C5 fail as declared (exit 1). New Lean library **`TemperatureKappa`** installed as
the ninth `[[lean_lib]]`: build exit 0; 9 theorems, all axioms
`[propext, Classical.choice, Quot.sound]`; `sorryAx` 0. Totals: **46 theorems / 9 libraries**.

**Verdict: `TEMPERATURE-ASYMPTOTIC`.** The K9 family
$p_c(y)\propto y^2(1+y)^ce^{-cy}$ has the exact large-$c$ expansion
$$\kappa(c)=\frac12+\frac{a_1}{\sqrt c}+\frac{a_2}{c}+\frac{a_3}{c^{3/2}}+\frac{a_4}{c^2}+\frac{a_5}{c^{5/2}}+O(c^{-3}),$$
with
$$a_1=\frac{\sqrt2(16-5\pi)}{8\sqrt\pi}=0.029126449961355\ldots,\qquad
a_2=\frac{225\pi^2-666\pi-128}{144\pi}=0.000796400181794\ldots,$$
$$a_3=-0.016589694922956,\quad a_4=0.002933832511428,\quad a_5=0.013813862232814.$$
The K9 grid coefficient $0.02913$ is exactly $a_1$; the 5-term series reproduces K9's
$c=100$ value $0.502904442$ to $8.7\times10^{-9}$ and $c=10^4$ value $0.500291328$ to
$4.2\times10^{-10}$; the log-log slope on $c=10^4$–$10^6$ is $-0.500041$. The family
approaches $1/2$ **from above** at rate $c^{-1/2}$.

## 1 · Exact integer-c sequence (c = 1..6)

All moments are rational by the polynomial formula
$\int_0^\infty y^n(1+y)^ce^{-cy}\dd y=\sum_{j=0}^c\binom cj(n+j)!/c^{n+j+1}$, so each
$\kappa_c^2=r_c/\pi$ is an exact rational over π. C0 verifies:

| c | $\kappa_c$ | numeric | $r_c$ in $\kappa_c^2=r_c/\pi$ | $4r_c$ |
|---:|---|---:|---|---:|
| 1 | $8\sqrt3/(15\sqrt\pi)$ | 0.521176012696448 | 64/75 | 3.41333 |
| 2 | $\sqrt{21}/(5\sqrt\pi)$ | 0.517088294582641 | 21/25 | 3.36000 |
| 3 | $8\sqrt{2461}/(435\sqrt\pi)$ | 0.514732512147737 | 157504/189225 | 3.32945 |
| 4 | $4\sqrt{258267}/(2235\sqrt\pi)$ | 0.513147227093079 | 1377424/1665075 | 3.30898 |
| 5 | $8\sqrt{4977943}/(19669\sqrt\pi)$ | 0.511985580838738 | 318588352/386869561 | 3.29401 |
| 6 | $32\sqrt{312747}/(19755\sqrt\pi)$ | 0.511086705550076 | 106750976/130086675 | 3.28246 |

For every c=1..6, $4r_c>16/5$: if $\kappa_c=1/2$ then $\kappa_c^2=1/4$ gives $\pi=4r_c$,
a rational $>16/5$, contradicting $\pi<16/5$. So none of these integer-c values hits $1/2$,
exactly. The sequence decreases monotonically to $1/2$. C1 matches K9's c=1,2,3 entries to
$10^{-12}$.

## 2 · Derivation of the large-c series

Set $z=\sqrt c\,y$, $\varepsilon=c^{-1/2}$. The exponent is
$$-c\,h(z/\sqrt c)=-\frac{z^2}{2}+\varepsilon\frac{z^3}{3}
-\varepsilon^2\frac{z^4}{4}+\varepsilon^3\frac{z^5}{5}-\ldots,\qquad
h(y)=y-\ln(1+y).$$
Expanding $\exp(\sum_{k\ge3}(-1)^{k+1}\varepsilon^{k-2}z^k/k)$ and integrating term by term
against $z^2e^{-z^2/2}$ with Gaussian moments gives the five exact coefficients above
(C2 exact sympy checks). The leading $c^{-1/2}$ term is the cubic coefficient
$\varepsilon z^3/3$; omitting it (declared MUTATE) gives $a_1=0$, $a_2=-1/8$ and fails C2–C5.

## 3 · Lean `TemperatureKappa` (9 theorems, 9th library)

Installed in `fable_independent_2026/lean_2026/TemperatureKappa.lean`; `lake build
TemperatureKappa` exit 0, `lake env lean` axioms capture clean, `sorryAx` 0.

- `temp_c1_sq`, `temp_c2_sq`: $k_1^2=64/(75\pi)$, $k_2^2=21/(25\pi)$;
- `temp_c1_ne_half`, `temp_c2_ne_half`: neither equals $1/2$ (via $\pi<16/5$);
- `temp_c1_gt_half`, `temp_c2_gt_half`: both $>1/2$ (using $\pi<16/5$);
- `asymp_A_sq`: $a_1^2=(16-5\pi)^2/(32\pi)$;
- `asymp_A_pos`: $a_1>0$ (unconditional from $3.15<\pi$ bound);
- `asymp_A_ne_zero`: $a_1\ne0$.

The Lean certificate covers the algebraic squares/bounds; the measure integrals defining
$\kappa_c$ and the moment expansion are sympy/Gaussian-moment mathematics, not formalised.

## 4 · Files

- `FROZEN_CRITERIA_K12.md` (`ba9cb2d98d`).
- `kappa12_temperature.py`, `.out`, `_MUTATE.out`, `kappa12_results.json`,
  `kappa12_results_MUTATE.json`.
- `TemperatureKappa.lean`, `TemperatureKappa_build.out`, `TemperatureKappa_axioms.out`;
  installed copy + `[[lean_lib]]` in `fable_independent_2026/lean_2026/lakefile.toml`.
- `build.sh` updated to run K12 normal/MUTATE and the TemperatureKappa build/axioms.

## Addendum 2026-12-17 (K14 Lean closure)

`TemperatureKappa` was extended from 9 to 18 theorems in K14: c=4,5,6 squares
(`κ4²=(1377424/1665075)/π`, `κ5²=(318588352/386869561)/π`, `κ6²=(106750976/130086675)/π`),
conditional `>1/2`, and non-hits (`4r_c>16/5>π`). Together with `FullJxKappa` (c=3), all exact
integer values c=1..6 in this note are Lean-certified for squares, `>1/2` and non-hit. New
`TVPCompletion` library (4 theorems) packages the conditional TVP derivation; totals 59 theorems
/ 10 libraries; build exit 0, clean axioms, sorryAx 0.
