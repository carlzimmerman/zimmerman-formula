# A one-frequency test across two galactic annuli

At \(m=10^{-20}\) eV the saturated clock law cannot sustain a single standing wave with continuous above-cosmic amplitude and the assigned outer charge in **116/191 canonical and 124/196 alternate** present-day Rule 6 layouts. These are model cells. The result is local and independent of the vacuum pole, the escape speed and the normalization of the lapse. On the remaining layouts the selected radial gap has insufficient circular work for this test. An unrestricted change below the cosmic amplitude leaves two distinct possibilities to examine: unresolved dilute troughs for an averaged density law, and a very high proper phase rate for an exact charge-density law. [Replay](check.py) · [All cells, checks and input hashes](results.json)

## Frequency split

Assume a static spherical metric with increasing lapse \(N(r)\), areal radius \(r\), radial metric coefficient \(B\), and the independently aligned unit frame. A regular stationary harmonic with no net radial phase flux has real signed amplitude \(f\), \(Y=f^2\), proper frequency \(Q=|\Omega|/N\), and positive proper phase charge \(I=YQ[1+\alpha F'(s)]\). Here \(s=Q^2/q(Y)^2-1\), \(F(s)=\sqrt{1+s^2}-1\), and \(\alpha=.05e^{-Y_s/Y}\). Charge differences are measured using \(4\pi Br^2dr\) and \(\rho/\rho_{\rm cos}=I/I_0\), with \(I_0=Y_{\rm cos}q_0\). The genuine radial amplitude equation is
\[
  (Nr^2f'/B)' +m^2NBr^2 Df=0,\qquad D=(Q^2-q^2)C(Y,s).
\]
On \(Y\ge Y_{\rm cos}\), the unchanged D0 law gives \(q_0=q(Y_{\rm cos})\le q\le q_s=1+\lambda_D^{-1/2}\) and \(C\ge c_0=0.9499\). Below that amplitude allow arbitrary positive smooth \(q\), retaining the stated action and \(\alpha\). Only the charge bracket \(.95\le I/(YQ)\le1.05\) is used there. [Action, amplitude variation, conserved current and metric conventions](../../standing_wave/RESULT.md)

Take annuli \([a,b]\) and \([c,d]\), with \(a<b<c<d\), \(b_0\le B\le b_1\). Let
\[
 \Delta=\ln[N(c)q_0/(N(b)q_s)],\qquad
 \Omega_*=\sqrt{N(c)q_0N(b)q_s}.
\]
The observed or assigned circular work gives \(c_{\rm light}^2\ln[N(c)/N(b)]=\int_b^c v_c^2d\ln r\) for a static spherical circular-speed curve. If \(\Delta>0\), one of the following statements applies to every nonzero Killing frequency.

* **Higher frequency.** For \(|\Omega|\ge\Omega_*\), \(D\ge d_+=c_0q_s^2(e^\Delta-1)\) wherever \(Y\ge Y_{\rm cos}\) in the inner annulus. Every connected radial interval lying entirely above this amplitude has width at most
  \[
    L_+=\frac{\pi}{m\sqrt{d_+}\,b_0[N(a)/N(b)](a/b)^2}.
  \]
  Indeed, with \(d\xi=Bdr/(Nr^2)\) the oscillator coefficient is \(A=m^2N^2r^4D\). For \(k=mN(a)a^2\sqrt{d_+}\), the unwrapped phase \(\operatorname{atan2}(kf,f_\xi)\) increases at rate \(k\cos^2\theta+(A/k)\sin^2\theta\ge k\). An interval longer than \(L_+\) would contain a zero. A zero already lies below the amplitude cutoff. With an arbitrary dilute law, this proves a mandatory *dip below the cutoff*, without establishing a zero in every such interval.
* **Lower frequency.** For \(|\Omega|\le\Omega_*\), \(Q\le q_0 e^{-\Delta/2}\) throughout the outer annulus and \(D\le-d_-=-c_0q_0^2(1-e^{-\Delta})\) wherever the amplitude is high. Let a middle shell of Euclidean volume \(V_m\) require positive charge \(M_m\), in rest-mass units. Some point there has \(Y/Y_{\rm cos}\ge M_m/(1.05 b_1 V_m\rho_{\rm cos})\). If this exceeds unity, choose the direction from that point in which \(|f|\) has nonnegative initial derivative. On the entire path in that direction, \(|f|_{\xi\xi}\ge m^2N(c)^2c^4d_- |f|\) in the high sector. Convexity prevents exit from that sector. If both candidate flanks start at least \(\delta r\) away, the chosen flank satisfies
  \[
   \frac{M_{\rm flank}}{C_{\rm tot}}\ge
   \frac{M_m}{C_{\rm tot}}\frac{b_0 V_{\rm min}}{b_1V_m}
   \frac{.95}{1.05}\frac{N(c)}{N(d)}
   \cosh^2\!\big[m\sqrt{d_-}\, b_0 (N(c)/N(d))(c/d)^2\delta r\big].
  \]
  Here \(V_{\rm min}\) is the smaller candidate flank volume. The hyperbolic-sine Green kernel gives the comparison for either derivative sign. The absolute \(\Omega\) cancels in the charge ratio. The argument allows nodes elsewhere, arbitrary central structure and either continuation outside the annulus.

## Native scale and observational comparison

Set \((a,b,c,d)/R_3=(.35,.55,.75,.95)\), use middle shell \([.83,.87]R_3\), flanks \([.75,.77]R_3\) and \([.93,.95]R_3\), and \((b_0,b_1)=(.99,1.01)\). Then \(\delta r=.06R_3\). The stock law gives \(C(r)=M_b[\sqrt{1/4+(r/r_M)^2}-1/2]\), \(M_m=C(.87R_3)-C(.83R_3)\), \(C_{\rm tot}=C(R_3)\). The circular calculation also includes the native diffuse baryons. Direct quadrature of the archive's force reproduces each analytic interval work. [Rule 6 layout](../../../../../../closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py) · [Native cell data](../../../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json)

| At \(\log_{10}(M_b/M_\odot)\simeq10.46\) | Canonical | Alternate |
|---|---:|---:|
| \(R_3\), kpc | 75.26 | 75.23 |
| Gap work, (km/s)² | 7,351 | 7,934 |
| Saturated headroom \(c_{\rm light}^2\ln(q_s/q_0)\), (km/s)² | 597.35 | 597.11 |
| Maximum continuous high-amplitude inner width, pc | 18.75 | 17.99 |
| Lower bound on \(\log_{10}(M_{\rm flank}/C_{\rm tot})\) on lower-frequency branch | 1,008.87 | 1,051.21 |
| Necessary mass ceiling with inner coverage and outer shell charge, eV | \(2.41\times10^{-23}\) | \(2.31\times10^{-23}\) |

For the Milky Way take \([8,10]\) and \([16,20]\) kpc, with a 1.2 kpc minimum distance from any seed in \([17.6,18.4]\) kpc to either outer flank \([16,16.4]\) or \([19.6,20]\) kpc. The central 10–16 kpc works are 23,305, 22,991 and 23,760 (km/s)² for the project DR4, Eilers and Ou curves. The respective higher-frequency width limits are 6.47, 6.52 and 6.41 pc, while the lower-frequency hyperbolic arguments are 583, 579 and 588. For project DR4 the weakest stressed width limit is 6.93 pc and the weakest argument is 544. These measurements determine the work and require an independently supplied charge seed and cap to test the outer branch. They do not measure Noether charge. The spherical interpretation and the shared data and systematics of the curves carry over. The replay uses the archived errors and common speed normalization for DR4 and the existing ±5% coherent plus asymmetric-bin stress for the published curves. [Curve and uncertainty conventions](../../standing_wave/RESULT.md) · [Eilers et al.](https://arxiv.org/abs/1810.09466) · [Ou et al.](https://arxiv.org/abs/2303.12838)

## What a positive charge law requires

For an **exact cumulative law at every radius**, the specified proper density is \(\rho=C'(r)/(4\pi Br^2)\). On the inner annulus it is at least \(\rho_l=M_b/[4\pi b_1r_M^2 b\sqrt{1/4+(b/r_M)^2}]\). A dip to \(Y<Y_{\rm cos}\) thus requires
\[
 Q(a)>\frac{q_0\rho_l}{1.05\rho_{\rm cos}}.
\]
This lower bound is **5,740/6,320** near \(\log M_b=10.46\) and at least **4,130/4,331** across the passing cells. At the dip, the same bound applies to local \(Q(r)\). A near-rest wave therefore cannot supply the exact cold law. The positive canonical phase-time kinetic term alone is \(YQ^2/2\ge QI/2.1\) in the common normalization. Turning that term into a bound on the full gravitating energy would require control of the other contributions. If local proper frequency is allowed to be arbitrarily large, positive measured charge by itself never guarantees \(Y\ge Y_{\rm cos}\). No extreme-frequency self-consistent galaxy has been constructed here.

An **assigned mass in finitely many shells** does not give the pointwise floor. Rapid excursions below \(Y_{\rm cos}\) can end a high-amplitude interval while preserving the sign of \(f\). A positive smooth function with arbitrarily high mean can have arbitrarily low troughs. This logical example by itself supplies no solution of the field equations.

A sufficient extra condition closes that issue for many isolated repairs. Assume a regular center, a nodeless \(f>0\) tending to zero, \(N'\ge0\) throughout the galaxy and exterior, and \(I_Y|_Q\ge0\) throughout the values traversed (or simply the corresponding ordering of \(I\) on each excursion). Then **\(f\) is nonincreasing**. In proper radial distance \(\ell\), let \(T=f_\ell^2/(2m^2)\) and \(p_w=T+L(Y,Q)\), with \(L_Q=I\). The amplitude equation gives
\[
 (p_w)_\ell=-4T r_\ell/r-(N_\ell/N)(2T+QI).
\]
If \(f\) ever rises, select a preceding minimum \(Y_*\) with \(f_\ell=0\), including a regular center. As \(f\to0\), the excursion eventually returns to \(Y_*\). Between the two endpoints,
\[
 [p_w-L(Y_*,Q)]_\ell=-4T r_\ell/r-(N_\ell/N)[2T+Q(I(Y,Q)-I(Y_*,Q))]\le0.
\]
It starts at zero, loses strictly on any nonconstant segment, and at the return equals \(T\ge0\), a contradiction. Thus a single above-cosmic amplitude in the outer middle shell ensures inner coverage. Using only its assigned charge, the same dichotomy requires \(Q(a)>q_0 M_m/(1.05 b_1V_m\rho_{\rm cos})\) for such a nodeless solution. Near \(\log M_b=10.46\) the respective thresholds exceed **2,407/2,649**. Over all passing layouts they exceed **1,735/1,818**.

The extra monotonicity can be checked directly. With \(t=Y_s/Y\), \(H=\sqrt{1+s^2}\) and \(e=Yq'/q\),
\[
 \frac{I_Y}{Q}=1+\alpha(1+t)s/H-2\alpha e(1+s)/H^3.
\]
In particular \(e\le6\) suffices everywhere, since \(\alpha(1+t)\le.05\) and \((1+s)/H^3\le\sqrt2\). This includes the native high sector and all decreasing dilute laws. Smoothness of an otherwise arbitrary repair allows steeper rises: at \(s=0,\alpha=.049,e=40\), the expression equals \(-2.92\). Geometric regularity, an isolated boundary and charge monotonicity must be checked before applying the coarse-shell corollary. The two-annulus comparison itself has none of these global prerequisites.
