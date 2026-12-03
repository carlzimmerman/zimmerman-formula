# Could one vacuum energy set the galactic scale?

**Equating the work of saturating the polarization to the vacuum energy fails for the exact Form B response.** Its work diverges. A square-root potential has finite work but gives the wrong force exponent. A modified square root can retain the deep galaxy law and finite work, yet a continuous shape freedom survives. The calculation identifies an integral of the force curve that a microscopic theory would have to predict.

## A physical normalization to test

Work in \(c=1\) units with \(K=4\pi G\) and vacuum energy density \(T=\rho_{\rm DE}>0\). Use QX17's local, unscreened constitutive variables \(p=K|P|\), \(g=|A|\) and \(g=K W'(p)\). The ideal spherical law uses \(g_N=g-p\). This analysis varies the polarization potential. It sets aside derivative screening and cold-source contributions in using the spherical relation. It makes no claim about a full halo solution or a stable relativistic completion.

Suppose \(W\) is strictly convex, \(W'(0)=0\), \(p\in[0,D)\), \(0<D<\infty\), and \(g(p)\) is continuous and tends to infinity at \(D\). The inverse \(p(g)\) is then the physical saturation curve, with \(p(\infty)=D\). Consider the added principle
\[
W(D^-)-W(0)=T.
\]
This equates the reversible work per volume \(\int g\,d|P|\) for a local response to a fixed vacuum energy. It is independent of the arbitrary additive constant in \(W\) once the gravitating vacuum is fixed. It would require a separate physical reason why that work equals the total vacuum energy. The constitutive work alone does not specify the stress tensor of a polarized state.

The principle has an exact force test. Integrate the area below the graph of \(g(p)\) vertically or horizontally to obtain
\[
K[W(D^-)-W(0)]=\int_0^D g(p)\,dp=\int_0^\infty[D-p(g)]\,dg .
\]
Both integrals include the possibility \(+\infty\) because their integrands are nonnegative. Every measured partial area in a regime where the local response can be isolated supplies a lower bound. If \(D\) is known independently, a partial area above \(KT\) refutes the principle. An additive shift from other sources of vacuum energy or an uncalibrated relation between \(P\) and the force would weaken the test.

In SI acceleration units the target area is \(4\pi G\rho_{\rm DE}c^2\) for a dark-energy **mass** density. For a response with \(D=a_0=\kappa c\sqrt{G\rho_{\rm DE}}\), define
\[
I=\int_0^\infty\left[1-\frac{p(Du)}{D}\right]du .
\]
Then \(\kappa^2=4\pi/I\). The half requires \(I=16\pi\). If the work is \(\eta T\), the coefficient becomes \(\kappa^2=4\pi\eta/I\). Allowing \(D=\beta a_0\) introduces another factor \(1/\beta^2\) in this formula. Merely writing a potential as \(T f\) leaves the normalization of \(f\) arbitrary. The endpoint difference removes this ambiguity by making \(\eta=1\) a testable hypothesis.

## Two rigid choices

Return to \(c=1\) for the examples below.

1. **Form B.** The exact constitutive curve is \(p(g)=Dg/(D+g)\). The area up to \(g=B\) is \(D^2\log(1+B/D)\), which diverges as \(B\to\infty\). Thus the exact logarithmic potential fails for every positive \(D\). Equating its *prefactor* \(D^2/K\) to \(T\) instead predicts \(\kappa=\sqrt{4\pi}\) under the printed normalization. The prefactor can be changed by rescaling the dimensionless function and is distinct from the work.
2. **Born–Infeld square root.** Take \(W=T[1-\sqrt{1-(p/D)^2}]\). Its work is exactly \(T\). The cancellation \(g_N/g\to0\) at zero requires \(K W''(0)=1\), hence \(D^2=KT\). Inverting \(g=p/\sqrt{1-(p/D)^2}\) gives
   \[
   g_N=g-\frac{g}{\sqrt{1+(g/D)^2}}=\frac{g^3}{2D^2}+O(g^5/D^4).
   \]
   For a point mass this gives \(g\propto r^{-2/3}\) and \(v\propto r^{1/6}\) in the deep regime. There is no constant \(a_0\) in \(g_N\sim g^2/a_0\). More generally a vector potential analytic in \(p^2\) has an odd analytic radial force. With unit slope at zero its local inverse is also odd, which precludes the required quadratic term.

## Constructive test with both force limits

Can a finite square-root endpoint and the desired radial cubic at zero together select the scale? Set \(x=p/D\), prescribe \(W(0)=W'(0)=0\), and choose
\[
K W''(p)=H_t(x)=\frac{1+x/2+t x^2}{(1-x)^{3/2}},\qquad t\ge0 .
\]
The numerator's linear coefficient is fixed by \(H_t'(0)=2\). Indeed \(g=p+p^2/D+O(p^3/D^2)\), so \(g_N=g^2/D+O(g^3/D^2)\) and \(a_0=D\). At the other end \(g/D\sim (3+2t)(1-x)^{-1/2}\), hence \(p\to D\), \(g_N/g\to1\), and \(W(D^-)-W(p)\) vanishes like \(\sqrt{1-x}\). Throughout the open interval \(H_t>1\), so \(p(g)\) and \(g_N(g)\) both increase. The radial and tangential curvatures of \(W\) are positive. These are local static properties.

Integrating twice gives
\[
I_t=\int_0^1 (1-x) H_t(x)\,dx=\frac83+\frac{16t}{15}.
\]
For each \(t\), take \(D^2=KT/I_t\). This enforces exactly the same total work and vacuum energy. The minimal linear numerator (\(t=0\)) predicts \(\kappa=\sqrt{3\pi/2}\simeq2.1708\). The half requires \(t=15\pi-5/2\simeq44.6239\). Choosing that value by inversion fits the half. Even fixing the leading coefficient at the high-field endpoint leaves freedom to add a smooth positive bump to \(H_t\) supported inside \(0<x<1\), changing \(I_t\) while preserving both endpoint expansions of \(H_t\).

## Can finite-field data determine the missing area?

An explicit continuation illustrates the difficulty. For \(0<\epsilon<1\) use the same zero initial data and set
\[
K W''(p)=
\begin{cases}
(1-x)^{-2}, & x\le1-\epsilon,\\
\epsilon^{-1/2}(1-x)^{-3/2}, & x>1-\epsilon .
\end{cases}
\]
The curvatures match at the join, giving a \(C^2\) strictly convex potential. The response is exactly Form B up to \(g/D=\epsilon^{-1}-1\). The integral of \((1-x)KW''\) gives \(-\log\epsilon\) before the join and 2 after it. Thus the work condition gives \(I=2-\log\epsilon\). At the half this requires \(\epsilon=e^{2-16\pi}\simeq1.09\times10^{-21}\). The cutoff would be an additional physical number. This mathematical continuation carries no claim that the effective theory is valid to such fields.

The specific missing input is a law for the full saturation curve or its area, together with the equality of work and gravitating vacuum energy. The low-field exponent, high-field limit and positivity alone admit the family above. A measurement confined to the galaxy regime could constrain \(a_0\) directly while leaving the proposed explanation of its normalization unresolved.

## Sources and checks

QX17 and JSS1 specify the starting action. Register K665 already notes divergent work at saturation. K322 studied an endpoint identity for an acceleration potential. The integral here uses the deficit from a finite polarization ceiling, which removes the asymptotic linear term of the dual potential. K690 and K722 record previous Born–Infeld normalization tests. The examples above are classical constitutive models built for this test.

Analytic self-review at joint-1, base `b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969`. The following checks passed in SymPy 1.14.0 with the substitution \(x=1-u^2\) in the area integral.

```python
import sympy as s
x, u, t = s.symbols('x u t', positive=True)
B = 1 + x/2 + t*x**2
H = B/(1-x)**s.Rational(3,2)
assert H.subs(x,0)==1 and H.diff(x).subs(x,0)==2
I = s.integrate(2*B.subs(x,1-u**2), (u,0,1))
assert s.simplify(I-s.Rational(8,3)-16*t/15)==0
t_half = s.solve(I-16*s.pi,t)[0]
assert t_half==15*s.pi-s.Rational(5,2)
assert s.limit((u-u/s.sqrt(1+u**2))/u**3,u,0)==s.Rational(1,2)
print('kappa at t=0, t at half, splice width at half')
print(*[v.evalf(8) for v in (s.sqrt(3*s.pi/2), t_half, s.exp(2-16*s.pi))])
```

The SHA-256 hashes below cover complete files at the base revision.

| Source | SHA-256 |
|---|---|
| [QX17 §0 and E2](../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) | `dd2a318fbfb01a8449f33448547989ca4074e2ebae6925ffdee9937c951d010b` |
| [JSS1 §0](../../closure_2026_12_03/JSS1_joint_ingredient_screen/MEMBERS.md) | `2d73efb96edc2f9a59f0820db5cd1bb36d29efd44e759bc26f605d616bb53664` |
| [Coefficient register K322, K665, K690 and K722](../../campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv) | `d22c21c0264e7067645cecfbe7f9c12ebdf01e95453128af78e1f6ed0ef03e73` |
| [October endpoint derivation §2](../../sol61_push/breakthrough_search_2026_10_19/normalization/DERIVATION.txt) | `1a66173516c3ac9c3b8abf7a5a845858d5c3f868033f7d0d798224c0aeac3e68` |
