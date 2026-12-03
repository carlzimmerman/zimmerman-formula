# Can the P9 action fix the half in the acceleration law?

**The claim that regular vacuum matching, linear perturbations and Legendre duality fix \(\kappa=1/2\) is refuted.** At fixed vacuum density, every positive \(\kappa\) gives the same geodesic de Sitter solution and the same quadratic action about it. The first difference is cubic in the polarization amplitude. Even allowing the scale itself to vary in the action gives no finite stationary value in a polarized region. The adopted half remains fitted.

This is a classical result for the conditions named above. It applies separately to either calibration and uses no galaxy measurement. The family below varies a coupling in the action for a uniqueness test. The adopted rule 4 already specifies that coupling. Global halo formation, nonlinear stability and the observational viability of other values are outside this result.

## Which action is varied

Use \(c=1\), \(K=4\pi G>0\), \(\rho_{\rm DE}=\Lambda/(8\pi G)>0\) for a cosmological constant, and write \(d=a_0=\kappa\sqrt{\Lambda/(8\pi)}\). In SI the inverse length \(d=a_0/c^2\) obeys the same curvature formula when \(\rho_{\rm DE}\) is a mass density. Fix \(\Lambda,K,\mu_K=10^9\,{\rm Mpc}^{-1},L_*=25\,{\rm pc}\), the blend \(F\) with threshold \(b=\rho_{\rm DE}\), and the matter action. Use QX17 (A), QX17D and JSS1 §0. With the metric volume element understood, the Lagrangian is

\[
\mathcal L_d=\frac{R-2\Lambda+2\mu_K^2(Q-1)^2}{4K}
+P^m A_m-W_d(p)-\gamma_L F(\Pi)+\lambda n^mP_m+\mathcal L_m,
\qquad
W_d(p)=\frac{-dp-d^2\log(1-p/d)}{K}.
\]

Here \(Q=\sqrt{-\nabla\tau\cdot\nabla\tau}\), \(n=-\nabla\tau/Q\), \(A=\nabla_n n\), \(D\) is the spatial derivative on a clock slice, \(\Pi=D_mP^m\), and \(\gamma_L=K L_*^2/2\). Work on the constraint \(n\cdot P=0\) with \(p=K|P|\in[0,d)\). The blend satisfies \(F(0)=F'(0)=F''(0)=0\).

The November 7 summary prints both the acceleration-dependent part of \(J\) and the polarization representation. QX17's operative action, the owner's call for Legendre form and JSS1 resolve the ambiguity. In the polarization representation the vacuum term is \(-\Lambda/(2K)\). Adding the acceleration-dependent part of \(J\) again would count the local response twice.

## A deformation the vacuum cannot see

For any \(s>0\), replace \(d\) by \(sd\) only in \(W\), with the new domain \(0\le p<sd\). In particular \(s=4/5\) takes the adopted half to \(2/5\). The new interaction is a scalar with the same clock shift symmetry and couples to the same metric. On the common domain \(0\le p<\min(d,sd)\),

\[
K W_d(p)=\sum_{j=2}^{\infty}\frac{d^{2-j}p^j}{j}
=\frac{p^2}{2}+\frac{p^3}{3d}+O(p^4).
\]

Thus the difference of actions starts at order \(|P|^3\). Its value and its first two variations, including mixed metric and clock variations, vanish on any background with \(P=0\). One can use a local spatial frame to impose the constraint before varying. The radial cubic is twice continuously differentiable in the vector at zero. Requiring a third continuous vector derivative there would eliminate every finite \(d\), including the adopted one.

**A regular horizon example.** Set \(H=\sqrt{\Lambda/3}\) and use the expanding de Sitter metric
\[
ds^2=-dt^2+|d\mathbf x-H\mathbf x\,dt|^2,\qquad
\tau=t,\quad P=0,\quad\lambda=0.
\]
The substitution \(\mathbf x=e^{Ht}\mathbf y\) gives the flat expanding slicing. The unit lapse gives \(Q=1\), \(A=0\). All first variations of the extra terms vanish, so the vacuum Einstein equation suffices. The metric and clock are smooth at \(|\mathbf x|=1/H\), the horizon of the static observer at the origin in this patch. Both examples have the same curvature and horizon data. This tests regularity across this horizon with a freely falling clock. A clock forced to follow static observers has a different boundary condition.

More generally on homogeneous FLRW slices with comoving \(n\), \(P=0\) and \(Q=Q(t)\), the scale factor \(a_{\rm FLRW}\) and the charge obey \(a_{\rm FLRW}^3\mu_K^2(Q-1)/K=\mathrm{constant}\) by QX17 (E3). The multiplier takes the value fixed by the normal polarization equation. The background equations and their linearizations agree for all \(d\), even at the same nonzero choice of the cold abundance. This equality includes any common degeneracies of the quadratic equations.

## A physical response that changes

The first two radial derivatives satisfy
\[
K W_d'(p)=\frac{dp}{d-p},\qquad K W_d''(p)=\frac{d^2}{(d-p)^2}.
\]
The potential is strictly convex in the spatial vector (the tangential curvature has the sign of \(W_d'(p)/p\)). The radial force runs from zero to infinity. For every \(d>0\) the local Legendre maximum is unique. For \(g=|A|\), alignment and radial maximization give
\[
p=\frac{dg}{d+g},\qquad
\max_P(P\cdot A-W_d)=\frac{dg-d^2\log(1+g/d)}{K}.
\]
The maximum at \(g=0\) is zero, leaving the same independent vacuum offset. Matching that offset or demanding a nonsingular inverse map at finite \(g\) imposes no equation on \(d\).

With the actual blend present the leaf equation uses \(E=(1+\gamma_L F'(\Pi))A+\gamma_L D F'(\Pi)\). The same local inversion holds with \(g=|E|\), where \(E\) itself depends on \(P\). Eliminating \(P\) pointwise from the full derivative action would be invalid. In the unscreened local law the spherical flux is \(g-p=g^2/(d+g)\). The ratio \((g-p)/g\) approaches one at large \(g/d\). At small \(g/d\), \((g-p)/g^2\) approaches \(1/d\). At the same physical \(g=d_{\rm adopted}\), \(p/g\) is \(1/2\) for the adopted coupling and \(4/9\) for \(\kappa=2/5\). The comparison uses the constitutive law alone. The cold charge and a global spherical solution would have to be treated separately to predict a rotation curve at P9.

## Could stationarity supply the missing equation?

Try promoting \(d\) to a variable while keeping the other terms fixed. At fixed \(p<d\), integration of the radial force gives
\[
K\,\partial_d W_d(p)=-\int_0^p \frac{q^2}{(d-q)^2}\,dq.
\]
The expression is strictly negative at \(p>0\). A local auxiliary \(d\) with no further couplings therefore enforces \(p=0\), where \(d\) is undetermined. For a single global variable the action derivative is positive whenever \(p>0\) on a set of positive volume, on a finite integration region with fixed boundary data and \(p\) bounded away from \(d\). Neither variation selects the half. This stationarity test adds a hypothetical equation to the adopted theory.

## What would count as a derivation?

A microscopic calculation or independent nonlinear matching condition would need to predict the dimensionless cubic coefficient expressed as a radial derivative
\[
\sqrt{\frac{\Lambda}{8\pi}}\ K W_d'''(0^+)=\frac{2}{\kappa}.
\]
The required number is **4**. This is an equivalent target, so imposing it as a boundary datum would simply insert the half. A proposed derivation can be checked by applying the deformation above and identifying which independently justified equation fails at \(s=4/5\).

ELM1's elimination used a finite menu, a coupling premise and a measured window. LSR1 located a solid-angle choice in a proposed local derivation. The earlier AeST entry K783 also varied a nonlinear response at fixed vacuum. Here the full logarithmic potential, its dual and the adopted density threshold coexist for every \(s\). The obstruction uses an explicit family and does not depend on the completeness of any menu.

## Verification and source record

Analytic self-review at checkpoint joint-1, base `b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969`. The following six exact checks passed in SymPy 1.14.0. The inequalities and horizon argument are proved above.

```python
import sympy as s
p, d, g = s.symbols('p d g', positive=True)
w = -d*p-d**2*s.log(1-p/d)
q = d*g/(d+g)
assert s.simplify(w.diff(p)-d*p/(d-p)) == 0
assert s.simplify(w.diff(p,2)-d**2/(d-p)**2) == 0
assert s.simplify(w.diff(p,d)+p**2/(d-p)**2) == 0
assert s.simplify(w.diff(p,3).subs(p,0)-2/d) == 0
assert s.simplify(q*g-w.subs(p,q)-d*g+d**2*s.log(1+g/d)) == 0
assert s.simplify(g-q-g**2/(d+g)) == 0
print('Six exact identities checked.')
```

SHA-256 digests below cover the complete source files at the base revision. Each matched the working copy.

| Source | SHA-256 |
|---|---|
| [QX17 §§0–2 and FRW row](../../closure_2026_11_06/QX17_covariant_field_equations/RESULT.md) | `dd2a318fbfb01a8449f33448547989ca4074e2ebae6925ffdee9937c951d010b` |
| [QX17D R2 and disclosures](../../closure_2026_11_07/QX17D_blend_field_equations/RESULT.md) | `db6707c4dcc961ecd70e8d8ae454213184cdb5c07a9c3442be8a7f1067870147` |
| [Blend decision, lines 11–19 and 53](../../closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md) | `fd2e099dfafcb3a0cbb3d393bc365b608b1a64342547da825c9062a1f14113d8` |
| [P9 decision, lines 15–19](../../closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md) | `6c6a89c1327ff76e1824d1a2e182d66d415e3a52a72debff4d4e02aa12ad255f` |
| [JSS1 §0](../../closure_2026_12_03/JSS1_joint_ingredient_screen/MEMBERS.md) | `2d73efb96edc2f9a59f0820db5cd1bb36d29efd44e759bc26f605d616bb53664` |
| [ELM1 elimination table](../../closure_2026_12_01/ELM1_elimination_to_kappa/RESULT.md) | `745fc1044a729e94c42723929b3711f0d3555edd980624c997b6cf8c764d62e2` |
| [LSR1 rows D1–D8](../../closure_2026_12_02/LSR1_local_steradian_law/RESULT.md) | `e9f01a3ae9f3431af2250ecaf67e5a3e62b9dd51417ab05cfd1dfa646281fc11` |
| [Coefficient register K783](../../campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv) | `d22c21c0264e7067645cecfbe7f9c12ebdf01e95453128af78e1f6ed0ef03e73` |
| [November 7 summary, lines 15–25](../../closure_2026_11_07/FINAL_THEORY_2026_11_07.md) | `bf27e5960d484c64ff1122e7cc4af44b7a6380ba4aa687ddb7e70f99566ad752` |
| [Form B rules 1–6](../../closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md) | `e4f225d46190c5dd28e719cb45899707af9df58ab771cdc0924e083494d926a8` |
