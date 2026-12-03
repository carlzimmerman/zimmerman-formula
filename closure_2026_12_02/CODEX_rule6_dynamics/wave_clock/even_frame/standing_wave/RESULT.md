# A standing charged wave at a galaxy's third radius

At \(m=10^{-20}\) eV, a single isolated harmonic of the orientation-even action cannot store the requested positive wave charge across the outer part of any of the **191 canonical or 196 alternate** present-day XJ1 galaxies under a shallow exterior gravitational potential. In fact, supplying just **0.1%** of the nominal charge in \(0.95R_3<r<R_3\) makes the charge in \(0.80R_3<r<0.85R_3\) exceed the whole ball's allowance. The result permits nodes, arbitrary central depths and backreaction consistent with the stated exterior metric. No desired amplitude profile is inserted into the wave equation. [Numerical replay](check.py) · [Results and input hashes](results.json)

A different boundary condition gives a different result. Fixing the circular cosmological phase rate at 20 kpc in a stationary Milky Way model forces at least **617 radial zeros** between 8 and 12 kpc on the archived DR4 central curve. A highly excited or time-dependent field can have different local and averaged observables. Neither number is an observation of the wave.

## Standing equations from the action

Take \(c=\hbar=1\), the areal metric \(-N^2dt^2+B^2dr^2+r^2d\Omega_2^2\), the independently varied unit frame \(u=N^{-1}\partial_t\), and its native stationary radial polarization. Write \(\Psi=f(r)e^{-im\Omega t}\), \(Y=f^2\), \(Q=\Omega/N\) and \(q(Y)=\sqrt{2V'(Y)}\). Fix positive orientation by complex conjugation. On this branch the spatial phase invariant vanishes, and the local, normalized wave Lagrangian is

\[
 2K\mathcal L_w=-\frac{f'^2}{2m^2B^2}+L(Y,Q),\qquad
 L=YQ^2/2-V(Y)+\alpha Yq^2 F(s)/2,\quad s=Q^2/q^2-1,
\]

where \(K=4\pi G\), \(F(s)=\sqrt{1+s^2}-1\), and \(\alpha=0.05 e^{-Y_s/Y}\). The proper Noether density in these normalized units is \(I=L_Q=YQ[1+\alpha F'(s)]\). Its physical mass density is obtained by the same conversion that maps the fitted \(I_0\) to \(\rho_{\rm cos}\), and its volume element is \(4\pi B r^2dr\). Polarization contributes to gravity and carries no independent phase charge. An improved local current would require counting its corresponding surface term consistently. [Orientation-even action](../RESULT.md) · [Native D0 amplitude potential](../../covariant/RESULT.md)

One can initially allow a radial phase \(\tau=\Omega t+\chi(r)\). Write \(z=-\nabla\tau\cdot\nabla\tau/q^2\), \(s_p=|D_u\tau|^2/q^2\) and \(H(z,s_p)=F(z-1)-\epsilon g(z)l(s_p)\) in the uncontracted action. The exact radial phase first integral is \(4\pi NBr^2 j^r={\rm const}\), where \(j^r=-Y[1+\alpha(H_z-H_{s_p})]\chi'/B^2\). The coefficient is positive since \(|F'|\le1\), \(|g'|\le16\), \(0\le g,l\le1\) and \(l'\ge0\). A regular source-free center, or a standing no-flux exterior, gives \(\chi'=0\) wherever \(Y>0\). Thus \(NQ=\Omega\) is exact and a real signed \(f\) can cross nodes. The static projection of the independently varied frame equation holds with zero spatial wave momentum. The polarization force remains \((1+\Gamma F_P')A+\Gamma (F_P')'/B=\mathcal W_P\), \(A=N'/(NB)\), \(\Pi=(r^2P)'/(Br^2)\). Here \(F_P\) denotes the native divergence stiffness. Its forces on the wave enter through the metric under these assumptions. [Frame and polarization variations](../../frame_action/RESULT.md) · [Frame-coupling bounds](../AUDIT.md)

Set \(p=Nr^2/B\), \(h=NBr^2\), \(e=Yq'/q\), \(t=Y_s/Y\), and \(H_s=\sqrt{1+s^2}\). Independent variation of the real amplitude gives

\[
(pf')'+m^2h Df=0,\quad
D=2L_Y\big|_Q=(Q^2-q^2)\left[1+\alpha\left((1+t+2e)\frac{s}{1+H_s}
-2e\frac{1+s}{H_s}\right)\right].
\]

The expression extends continuously to \(s=0\) and to a Cartesian node. The bracket lies in **(0.9499, 1.0501)** for all \(Y>0,s\ge-1\) on either D0 footing. Indeed \(0\le e<1/\sqrt{\lambda_D}<0.00018\), \(\alpha(1+t)\le0.05\), \(|s|/(1+H_s)<1\) and \((1+s)/H_s\le\sqrt2\). These signs hold even when amplitude gradients are large. The calculation differentiates the original Lagrangian independently at 70 points with 60-digit arithmetic. For an isolated regular solution integration by parts also gives \(\int p f'^2dr=m^2\int hD f^2dr\) when the surface term vanishes. More locally, with \(d\ell=Bdr\), \(T=f_\ell^2/(2m^2)\), the wave radial pressure obeys \((T+L)_\ell=-4Tr_\ell/r-(N_\ell/N)(2T+QI)\). A smooth solution cannot end at finite radius with both \(f=f'=0\) unless it vanishes identically, by radial ODE uniqueness at positive radius. [Same-action fixed-rate amplitude derivative](../../cosmology/even/RESULT.md)

## Which boundary sets the rate?

For an isolated bound state assume an asymptotically flat, vacuum wave tail, \(N_\infty=B_\infty=1\), \(f\to0\), with finite gradient and mass energy. In the usual finite-mass asymptotics \(N'=O(r^{-2}),\ B'=O(r^{-2})\). Then \(|\Omega|\le1\), including a possible marginal case. To see this, set \(d\xi=Bdr/N\), \(y=rf\). In the tail

\[
y_{\xi\xi}+[k^2+g]y=0,\quad k^2=m^2(\Omega^2-N^2),\quad
g=m^2N^2[D-(Q^2-1)]-r_{\xi\xi}/r .
\]

Since \(q-1=O(Y)\) and \(\alpha\) vanishes exponentially, \(g\) and \((k^2)_\xi\) are integrable. For \(|\Omega|>1\), \(k^2\) is bounded above and away from zero in the far tail. The energy \(E_y=y_\xi^2+k^2y^2\) satisfies \(|(\ln E_y)_\xi|\le |(k^2)_\xi|/k^2+|g|/k\). Its positive value thus stays bounded below for a nontrivial solution, contradicting finite \(\int(y_\xi^2+y^2)d\xi\). A sharp field cutoff is unnecessary. The familiar free massive tail has the same continuum threshold. [Spherical Einstein–Klein–Gordon construction](https://arxiv.org/pdf/2106.01740)

At any global maximum of \(|f|>0\), \(D\ge0\) and hence \(q(Y_{\max})\le |\Omega|/N_{\min}\). For an everywhere-shallow regular galaxy with escape to infinity at most 1,000 km/s this caps its **actual** positive charge density at \(2.90\times10^{-4}\rho_{\rm cos}\) on either footing. The D0 maximum-principle threshold to reach \(Y_{\rm cos}\) anywhere is \(v_{\rm esc}\ge c\sqrt{1-q_{\rm cos}^{-2}}=5617.8/5616.7\) km/s. A central compact object can invalidate the global minimum-lapse premise. The following comparison needs no information about the central potential.

## Charge on two exterior shells

Let \(R=R_3\) and \(N_0=\sqrt{1-(1000\,{\rm km/s}/c)^2}\). Assume \(N\ge N_0\) from \(0.8R\) to infinity, with \(N\le1\) and \(b_0=0.99\le B\le b_1=1.01\) on \([0.8R,R]\). The 1,000 km/s ceiling is a deliberately specified **escape to infinity** in the static metric. It is not a measured escape speed for all 387 layouts. For scale, the record's Form B calculation from 30 kpc gives 490/507 km/s to infinity and 376/394 km/s to 300 kpc. The project explicitly kept those quantities out of the registered DR4 score. A force measurement over a finite interval alone does not supply an absolute lapse. [Escape-speed definitions and decision](../../../../../prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md)

Write \(C=C(R)\) for the ball's allowed wave charge and \(M_o\) for the required wave charge on \([0.95R,R]\), both in rest mass units. Let \(V_o,V_i\) be the Euclidean shell volumes for \([0.95R,R]\) and \([0.80R,0.85R]\); \(B\) is included separately. Since \(I\le1.05Y|\Omega|/N\le1.05Y/N_0\), at some \(r_c\) in the outer shell

\[
Y(r_c)/Y_{\rm cos}\ge \frac{M_o}{\rho_{\rm cos} b_1 V_o}\frac{N_0 q_{\rm cos}}{1.05},\qquad I_0=Y_{\rm cos}q_{\rm cos}.
\]

If this exceeds one, \(D\le-d\) everywhere in the exterior where \(|f|\ge\sqrt{Y_{\rm cos}}\), with \(d=0.9499(q_{\rm cos}^2-N_0^{-2})>0\). On such a component \((p|f|')'\ge m^2 h d |f|>0\). An exterior component reaching \(r_c\) must extend inward to \(0.80R\), since a detached component would have an interior maximum. Its outward derivative is negative wherever it exceeds the threshold, since it must ultimately fall to the vacuum. These statements allow nodes in the rest of the solution.

On the inward coordinate \(d\zeta=-dr/p\), \(|f|_{\zeta\zeta}\ge m^2N^2r^4d |f|\). Its value and nonnegative inward derivative at \(r_c\) give \(|f(r)|\ge |f(r_c)|\cosh H_*\) everywhere on the inner shell, with \(H_*=m\sqrt d\, b_0 N_0(0.80)^2(0.10)R\). This follows by integrating the constant-coefficient comparison with its nonnegative hyperbolic-sine kernel. In choosing \(r_c\), take a point where the **physical charge density** is at least the proper-volume mean. Since \(.95 Y|\Omega|/N\le I\le1.05 Y|\Omega|/N\), the unknown eigenfrequency cancels in the ratio:

\[
\frac{M_i}{C}\ \ge\ \frac{M_o}{C}\frac{V_i}{V_o}\frac{b_0}{b_1}
\frac{0.95}{1.05}N_0\cosh^2 H_* .
\]

Use \(C(r)=M_b[\sqrt{1/4+(r/r_M)^2}-1/2]\) only to read the required outer shell amount \(M_o=C(R)-C(.95R)\) and the cap \(C(R)\). No field density or force is fitted inside either shell. All rates, the fitted cosmic rest density, the native radii and \(r_M\) use their own footing. The code verifies the edge mass independently against the archive. [Native uncapped model cells](../../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json) · [D0 calibration](../../../../../closure_2026_11_08/KR1_running_k_mass/kr1.json)

| Present-day footing | Cells excluded | Minimum outer \(Y(r_c)/Y_{\rm cos}\) bound | Minimum lower bound on \(\log_{10}(M_i/C)\) | Largest mass allowed by this necessary inequality |
|---|---:|---:|---:|---:|
| Canonical | 191/191 | 1,319.52 | 5,126.98 | \(4.073\times10^{-24}\) eV |
| Alternate | 196/196 | 1,383.11 | 5,125.86 | \(4.074\times10^{-24}\) eV |

The weakest cases have \(R_3\simeq3.316\) kpc. Near \(M_b=10^{10}M_\odot\), \(R_3\simeq53\) kpc, and the necessary mass ceilings tighten to \(2.536/2.539\times10^{-25}\) eV. Taking \(M_o\) only one thousandth of its nominal value still clears the outer amplitude threshold in every cell and subtracts only three from each logarithmic excess. The inequality bounds the physical mass-equivalent **Noether stock** in a single harmonic. Gravity from polarization or another distribution of phase-space modes can affect circular speeds without supplying this shell's charge. The redshift-zero rows are model cells on two calibrations, with no associated statistical detection count.

## A specified cosmological trace

A nonzero, constant-amplitude exterior that is also static and spatially uniform requires \(D=0\), hence \(|Q|=q(Y)\). An expanding FLRW exterior has no global static Killing frequency; its homogeneous orbit need not be exactly circular. For a local diagnostic impose \(Q(20\,{\rm kpc})=q_{\rm cos}\), without an isolated exterior or any restriction on \(\Omega\) relative to one. Put \(W_{ab}=\int_a^b v_c^2d\ln r=c^2\ln(N_b/N_a)\) on a static spherical galaxy, and set \(q_s=1+\lambda_D^{-1/2}\), \(W_0=c^2\ln(q_s/q_{\rm cos})\). Since \(q(Y)\le q_s\), throughout 8–12 kpc the force satisfies

\[
D\ge d_+=0.9499 q_s^2\,\mathrm{expm1}\!left[2(W_{12,20}-W_0)/c^2\right]>0 .
\]

On \(d\zeta=dr/p\), \(f_{\zeta\zeta}+m^2N^2r^4Df=0\). Choose \(k=mN_8(8\,{\rm kpc})^2\sqrt{d_+}\). Its continuous phase \(\theta=\operatorname{atan2}(kf,f_\zeta)\) has \(\theta_\zeta=k\cos^2\theta+(m^2N^2r^4D/k)\sin^2\theta\ge k\). A nontrivial wave consequently has at least \(\lceil m\sqrt{d_+}\,0.99(N_8/N_{12})(8/12)^2(4\,{\rm kpc})/\pi\rceil-1\) zeros strictly inside the interval. They are zeros of the wave charge, while individual gradient-energy terms can remain nonzero. This phase comparison requires \(B\ge0.99\) there and positive measured circular speeds. It uses no perturbative expansion in amplitude gradients.

| Circular curve | \(W_{12,20}\), (km/s)² | Guaranteed interior zeros at \(10^{-20}\) eV | Stress range of the lower bound |
|---|---:|---:|---:|
| Eilers et al. | 23,714 | 612 | 577–647 |
| Ou et al. | 24,513 | 622 | 587–658 |
| Project DR4 | 24,096 | 617 | 576–655 |

The integer bounds agree on the two footings. The DR4 central curve requires \(m\le1.620\times10^{-23}\) eV for a nodeless mode under this trace condition. For the published curves the deterministic stress moves every speed coherently by ±5% and adds or subtracts its own asymmetric error. For DR4 each work uses its propagated measurement variance, the archived diagonal per-bin errors and the 3% common speed normalization. The table takes the worst two-work rectangle of ±2 marginal standard deviations. It is neither a simultaneous confidence interval nor an upper bound on the actual node count. The curves share data or methods, and the spherical interpretation is conditional for the Milky Way disk. [Input conventions and systematic tests](../../../family_clock/PHASE.md) · [Eilers et al., Table 1](https://arxiv.org/pdf/1810.09466) · [Ou et al., Table 1](https://arxiv.org/pdf/2303.12838) · [Project DR4 curve](../../../../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json)

Run `python3 -B check.py` in this directory. Independent spherical linear-equation integrations recover nine exact oscillatory zeros within \(2.7\times10^{-14}\) in scaled radius and the growing hyperbolic solution within \(6.1\times10^{-13}\) relative. These results exclude a stationary construction under specified boundaries. They leave time-dependent capture, multiple frequencies, coarse-graining, and selection of the third material fold open. [Verified replay manifest](manifest.json)
