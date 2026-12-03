# Gapless polarization channels and the coefficient of the galaxy law

**A continuum of elementary modes gives the exact Form B interpolation and its cubic response. It leaves the half undetermined.** A common reference energy renders the vacuum finite. At fixed vacuum density the model admits every positive \(\kappa\). Setting the reference scale equal to the response scale predicts \(6.3994\). Setting it equal to the de Sitter expansion rate gives no finite solution. These are results for a proposed classical auxiliary representation and a two-level realization of its local static response.

## The proposed microscopic rule

Use \(c=1\), \(K=4\pi G\), and \(g=|\mathbf A|\) for the clock acceleration in a local orthonormal spatial frame. Give each channel a positive threshold \(t\). Choose an **internal** polar angle \(\theta\) uniform in solid angle on a hemisphere, with \(t=a\tan\theta\), \(a>0\). This yields a normalized number measure
\[
d\nu_a(t)=\sin\theta\,d\theta=\frac{at\,dt}{(a^2+t^2)^{3/2}},\qquad 0<t<\infty.
\]
The relation to \(\theta\) is a model assumption. Integrating over the azimuth and dividing by the hemisphere's area removes the angular normalization. The channel directions do not select a physical spatial axis.

Let \(q>0\) be a coupling and \(N>0\) the weight per unit volume. An elementary channel has two energy levels
\[
q\,[\sqrt{t^2+b^2}\ \pm\sqrt{t^2+g^2}],\qquad b>0.
\]
For instance, take a two-state Hamiltonian with diagonal entries \(\pm qt\), real mixing \(qg\), and add \(q\sqrt{t^2+b^2}\) times the identity. The classical vector version below gives the same ground energy with a coupling linear in \(\mathbf A\). Here \(b\) denotes a reference acceleration. The derivative blend has its own density threshold, written as \(b\) in QX17D. The common reference term is a postulated contribution to the gravitating vacuum. Taking energy *differences* among the two levels cannot determine it.

The ground energy density is
\[
\mathcal E(g)=Nq\int [\sqrt{t^2+b^2}-\sqrt{t^2+g^2}]\,d\nu_a(t).
\]
Each square root separately has a logarithmically divergent mean. Keeping the difference **inside** the integral gives an absolutely convergent energy by rationalizing the numerator. The bare negative ground band alone supplies neither a finite nor a positive vacuum.

## Exact response and its sign

For \(g>0\), substitution \(v=\sqrt{t^2+g^2}\) gives
\[
\int\frac{d\nu_a(t)}{\sqrt{t^2+g^2}}
=a\int_g^\infty\frac{dv}{(v^2+a^2-g^2)^{3/2}}=\frac{1}{a+g}.
\]
At \(g=a\), direct integration gives \(1/(2a)\). At zero, the integral is \(1/a\). The mean ground-state polarization has scaled magnitude
\[
p(g)=-K\mathcal E'(g)=KNq\,\frac{g}{a+g}.
\]
The unscreened local spherical relation is \(g_N=g-p(g)\). The high-field ratio \(g_N/g\to1\) fixes the normalization of \(G\) in this comparison. The condition \(g_N/g\to0\) at zero requires \(KNq=a\). **This is a criticality condition imposed on the model.** Under it,
\[
g_N=\frac{g^2}{a+g},\qquad
\mathcal E(g)=\frac{a^2}{K}[H(b/a)-H(g/a)],\qquad
H(y)=y-\log(1+y).
\]
The response fixes \(a=a_0\) in these units. The local effective static energy including the Newton quadratic term then satisfies
\[
\frac{g^2}{2K}+\mathcal E(g)-\mathcal E(0)
=\frac{g^3}{3Ka}+O(g^4/(Ka^2)).
\]
Its derivative is \(g_N/K\), with positive radial slope \(g(g+2a)/(K(g+a)^2)\) for \(g>0\). Every single channel with \(t>0\) is analytic in \(g^2\) at zero. The continuum extends to zero gap, and termwise integration of the quartic coefficient would require the divergent moment \(\int t^{-3}d\nu_a\). The cubic follows from integrating before expanding.

## Exact embedding with derivative screening

Assign a spatial vector \(\mathbf v_t\), \(|\mathbf v_t|\le1\), to each channel and constrain the aggregate
\[
\mathbf P=Nq\int \mathbf v_t\,d\nu_a(t),\qquad p=K|\mathbf P|<a.
\]
Use the internal energy
\[
U=Nq\int [\sqrt{t^2+b^2}-t\sqrt{1-|\mathbf v_t|^2}]\,d\nu_a(t).
\]
For any auxiliary vector \(\mathbf z\), Cauchy–Schwarz applied to \((t,\mathbf z)\) and \((\sqrt{1-|\mathbf v_t|^2},\mathbf v_t)\) gives
\[
U\ \ge\ \mathcal E(|\mathbf z|)+\mathbf z\cdot\mathbf P .
\]
Equality holds for \(\mathbf v_t=\mathbf z/\sqrt{t^2+|\mathbf z|^2}\). Choose \(\mathbf z\) parallel to \(\mathbf P\) with \(|\mathbf z|=ap/(a-p)\), or zero at \(p=0\). The mean then satisfies the constraint by the exact integral above, and
\[
\min_{\{\mathbf v_t\}\,|\,\mathbf P}U
=\mathcal E(0)+\frac{-ap-a^2\log(1-p/a)}{K}.
\]
Thus a local action term \(\mathbf P\cdot\mathbf A-U\) reproduces the vacuum and QX17 potential after eliminating only the internal modes. The P9 clock and the derivative blend can stay functions of the original fields, since the minimization holds at fixed aggregate \(\mathbf P\). With the blend active, \(\mathbf z\) can differ from \(\mathbf A\).

In this embedding \(Nq\) is a scalar coupling in the action density, with the metric volume element understood. At \(\mathbf P=0\), the term \(-\mathcal E(0)\) gives vacuum stress \(-\mathcal E(0)g_{\mu\nu}\). It replaces the bare vacuum term. An actual conserved population with a volume-dependent \(N\) would require its own pressure and stress calculation. The auxiliary construction alone establishes the static identity. It supplies no independent transport equation, quantum ground state of spacetime, or solution for the cosmological cold charge.

## Absolute normalization

Take the strongest version of the proposal, with this energy supplying *all* of the positive vacuum and with no independent offset. With \(y=b/a\),
\[
\rho_{\rm DE}=\mathcal E(0)=a^2H(y)/K,\qquad
\kappa^2=\frac{4\pi}{H(y)} .
\]
In SI, \(a\) and \(b\) as inverse lengths become accelerations on multiplication by \(c^2\), and \(a_0=\kappa c\sqrt{G\rho_{\rm DE}}\) uses a mass density. The curvature relation here uses only vacuum density. The alternative project convention using total density would introduce an additional density ratio.

| Independent identification | Consequence |
|---|---|
| Equal reference and threshold scales \(b=a\) | \(\kappa=\sqrt{4\pi/(1-\log2)}=6.399409\ldots\) |
| \(b=H_{\rm dS}=\sqrt{\Lambda/3}\) or \(b=\sqrt\Lambda\) | No finite positive solution |
| Variable \(b/a\) | Every \(\kappa>0\) occurs at the same specified \(\rho_{\rm DE}\) |
| Invert the target \(\kappa=1/2\) | \(b/a=54.27785483\ldots\), \(b/H_{\rm dS}=9.37634064\ldots\) |

For the curvature test \(K\rho_{\rm DE}=\Lambda/2\), whereas
\[
a^2H(b/a)=\int_0^b\frac{az}{a+z}\,dz < b^2/2 .
\]
At fixed \(b\) the integral increases strictly from zero to \(b^2/2\) as \(a\) ranges from zero to infinity. Thus an **independently computed** \(b>\sqrt\Lambda\) would select exactly one \(a\). Conversely \(H\) increases from zero to infinity. For any chosen \(a>0\), take \(Nq=a/K\) and \(b=aH^{-1}(K\rho_{\rm DE}/a^2)\). This is an explicit family of the same normalized construction at fixed gravitating vacuum. A shift of the common reference energy by an arbitrary constant further weakens selection.

Allowing \(b\) to vary freely in the action on an unpolarized vacuum would impose \(\partial_b\mathcal E=ab/[K(a+b)]=0\), which admits no positive \(b\). A new equation for the reference band would have to come from additional physics. The table's last row is a target for that equation. Adopting the ratio in that row would insert the half.

## How much of the spectrum could a perfect force measurement identify?

Suppose every elementary splitting has the stated square-root form. The entire force curve then identifies the threshold distribution uniquely among positive finite measures, up to the freely chosen constant reference energy. To see this, absorb the weight into the measure and push it forward by \(t\mapsto t^2=u\). If two spectra agree at every \(g>0\), their signed difference \(\mu\) satisfies
\[
0=\int (u+g^2)^{-1/2}d\mu(u)
=\frac1{\sqrt\pi}\int_0^\infty e^{-g^2 v}v^{-1/2}
        \int e^{-uv}d\mu(u)\,dv .
\]
Finiteness gives absolute integrability. The last Laplace transform is injective here. For instance multiply the integrand density by \(e^{-v}\), map \(e^{-v}\) to the unit interval and use \(g^2=1,2,\dots\) to conclude that every polynomial moment of this finite signed measure vanishes. Polynomial approximation of continuous functions gives the zero measure. The inner transform is continuous for \(v>0\) so vanishes there, and the same argument for \(\mu\) gives \(\mu=0\). Recovering the gapless spectrum in this way still leaves the identity shift of the Hamiltonian free.

There is also a strict limitation on using integer mode counts to set \(y=b/a\). In this reference prescription the exact half needs
\[
y-\log(1+y)=16\pi .
\]
If \(y>0\) were algebraic, the nonzero number \(\log(1+y)-16i\log(-1)=y\) with \(\log(-1)=i\pi\) would be an algebraic-coefficient linear combination of logarithms of nonzero algebraic numbers. Baker's theorem makes such a nonzero number transcendental, a contradiction. Thus **no algebraic ratio of the two scales**, including a ratio of integers or a ratio of nonzero eigenvalues of a finite matrix with algebraic entries, gives an exact half under these assumptions. This is a mathematical constraint on this particular reference-energy construction. An independently derived transcendental ratio, a different subtraction, or a different microscopic model changes the question. [Baker, Linear forms in the logarithms of algebraic numbers (III), Mathematika 14 (1967), publisher's extract](https://www.cambridge.org/core/journals/mathematika/article/abs/linear-forms-in-the-logarithms-of-algebraic-numbers-iii/C3A7D8C6F454E237D6A3FBAD8DBD006D)

## Can relaxation choose the reference?

Another possible closure is to vary \(b\) as an independent local scalar, holding the spectrum, \(Nq\), and ordinary couplings fixed. With only the terms above, its homogeneous static equation would require
\[
0=\partial_b\mathcal E(g)=Nq\,b/(a+b).
\]
The result holds also at fixed aggregate polarization because the minimizing internal configuration is independent of the reference. There is **no positive stationary reference**. If zero is allowed, the minimum has zero vacuum energy. A standard kinetic term for \(b\) does not change the equation at a constant homogeneous solution. To select a positive stationary value requires another \(b\)-dependent interaction, a constraint or a boundary prescription. Adding an independent potential also changes the gravitating energy, so the preceding formula for \(\kappa\) would then need a new derivation including that potential. This rules out a simple dynamical relaxation of the existing subtraction as a source of the half.

## Finite-temperature check

In a two-level medium at common temperature \(T>0\), write \(\tau=k_{\rm B}T/q\) in acceleration units. Thermal detailed balance gives level population difference \(\tanh(\sqrt{t^2+g^2}/\tau)\). The identity shift containing \(b\) cancels from the relative occupations. At the same critical \(Nq\) as above the polarization is
\[
p_T(g)=ag\int\frac{\tanh(\sqrt{t^2+g^2}/\tau)}
                         {\sqrt{t^2+g^2}}\,d\nu_a(t).
\]
There is a residual linear force fraction
\[
\lim_{g\downarrow0}\frac{g-p_T(g)}{g}
=\int_0^\infty\frac{a^2[1-\tanh(t/\tau)]}{(a^2+t^2)^{3/2}}\,dt
\ \sim\ \frac{\tau}{a}\log 2\quad(\tau/a\to0).
\]
Substitute \(t=\tau u\) and use dominated convergence with integrable majorant \(1-\tanh u\). At fixed positive \(\tau\), \(\tanh(\sqrt z/\tau)/\sqrt z\) extends smoothly to \(z=0\) and its derivative is bounded on the positive axis. Even retuning the linear susceptibility leaves \(g_N=O(g^3)\) at zero. At larger \(g\), \(0\le p(g)-p_T(g)\le p(g)[1-\tanh(g/\tau)]\). This gives a conditional small-acceleration turnover to test if the channels are real and thermalized. It leaves \(b\) inaccessible to detailed balance.

## What is established

The model provides an exact positive-weight mode representation of the *shape* at zero temperature. The angular threshold rule, critical susceptibility and common energy subtraction are explicit assumptions. The calculation exposes which scale would have to be predicted independently, and why ordinary thermal population ratios cannot predict it. It addresses the local Form B interaction. The additional curvature-dependent field from joint-1, halo assembly, and the global stability of a dynamical medium remain separate obligations.

## Checks and provenance

Analytic self-review at checkpoint exchange-2, base `7c64062cba3fd30ef0886e9604d2b01b4149268e`. Prior register entries include fermion-sheet, spectral, and bandwidth tests. The calculation here uses a ground-state average of two-level splittings over specified thresholds. Its formulas are derived above. The following independent integral evaluations and inverse check passed with mpmath 1.3.0.

```python
import mpmath as m
m.mp.dps=40
v=lambda x: x/(1+x*x)**m.mpf('1.5')
H=lambda y: y-m.log1p(y)
B=m.findroot(lambda y:H(y)-16*m.pi,(50,60))
assert abs(H(B)-16*m.pi)<m.mpf('1e-36')
for y in map(m.mpf,('0.0001','0.1','1','10','200')):
    grid=sorted(set((0,y,1,m.inf)))
    p=m.quad(lambda x:v(x)*y/m.sqrt(x*x+y*y),grid)
    work=m.quad(lambda x:v(x)*y*y/(m.sqrt(x*x+y*y)+x),grid)
    assert abs(p-y/(1+y))<m.mpf('1e-30')
    assert abs(work-H(y))<m.mpf('1e-30')
print('kappa at equal scales, b/a at half, b/H_dS at half')
for x in (m.sqrt(4*m.pi/H(1)),B,B*m.sqrt(3/(32*m.pi))):
    print(m.nstr(x,12))
```

The first three SHA-256 hashes cover tracked sources checked against the base. The other three identify local joint-1 files.

| Source | SHA-256 |
|---|---|
| [QX17 §0 and E2](../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) | `dd2a318fbfb01a8449f33448547989ca4074e2ebae6925ffdee9937c951d010b` |
| [JSS1 §0](../../closure_2026_12_03/JSS1_joint_ingredient_screen/MEMBERS.md) | `2d73efb96edc2f9a59f0820db5cd1bb36d29efd44e759bc26f605d616bb53664` |
| [Coefficient register K224, K228, K281, K598 and K655](../../campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv) | `d22c21c0264e7067645cecfbe7f9c12ebdf01e95453128af78e1f6ed0ef03e73` |
| [joint-1 coefficient audit](../../closure_2026_12_03/CODEX_joint/coefficient.md) | `4d5ea2b16958a0992d62d75a4d2aea530fd43e435e855e27d39a66e3e4b9361a` |
| [joint-1 work integral](../../closure_2026_12_03/CODEX_joint/normalization.md) | `d055e2292c702c3864574b47a5ce4e83b9172229ea9439235bd6f4d2ef742b46` |
| [joint-1 assessment](../../closure_2026_12_03/CODEX_joint/RESULT.md) | `25db0dfd373a0a2f0f3d810fe6a0fd93772eeaa92100c0ee158f64ab6f66c176` |
