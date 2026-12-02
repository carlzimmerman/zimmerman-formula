# A conserved-flux test for a radial conversion front

A timelike, zero-thickness front cannot carry nonzero clock charge directly from a pure free-falling clock into a time-independent polarized clock if both bulk phases obey the unchanged action, the scalar clock is continuous, and the surface stores no charge or stress-energy. This local obstruction holds at every front speed below light speed. It tests a proposed formation mechanism. The adopted XJ1 profile by itself prescribes two mass functions and leaves their field velocities and stresses unspecified.

For a shrinking transition with a polarized inner face and pure falling exterior, the two integral constraints require a negative surface charge or an energy cost that diverges as inverse proper volume. The derivation covers time-dependent layers and both signs of the polarization divergence. [Thin-layer charge and energy bound](THIN_LAYER.md).

## Radial action equations

Use signature $(-+++)$, $c=1$, $K=4\pi G$. The starting action and equations are QX17 (A), (E1)–(E5) at revision `c5c38532f1`. Write `n` for the future unit clock normal and `s` for the outward unit radial vector on the clock slice. The polarization has signed radial component $P_s$ and magnitude $p=|P_s|$. The scalar $Q=\sqrt{-\partial\tau\cdot\partial\tau}$ is positive, $\partial_\mu\tau=-Q n_\mu$, $A_s=-s(\ln Q)$, and $\Pi=D_iP^i$. Use $\gamma=\gamma_L$, $b=1+\gamma F'(\Pi)$, $S=b/Q$, and $d=K W'(Kp)p$. The physical $W$ has $d>0$ whenever $0<Kp<a_0$. These definitions work for the adopted smooth blend as well as the one-sided quadratic in QX17.

The radial and normal polarization equations and the clock current are

$$
 Qs(S)=K W'(Kp)\operatorname{sgn}P_s,\qquad
 Qn(S)=\lambda,\qquad J^\mu=\rho n^\mu-\lambda P_s s^\mu/Q .
$$

Here $n(S)$ and $s(S)$ denote directional derivatives. These signs use QX17's multiplier and current **together**. A change of off-shell multiplier convention requires the corresponding change in the expression for the current. For $p=0$ the constitutive force vector has its continuous zero limit. With $p_d=\mu_K^2(Q-1)^2/(2K)$ and $\rho_d=\mu_K^2(Q-1)/K$, QX17's comoving charge satisfies

$$
 \rho=\rho_d+\nabla_\mu(b P^\mu)/Q
     =\rho_d+(b\Pi+d)/Q .
$$

Indeed $\nabla_\mu P^\mu=\Pi+P_s A_s$ and contraction of the radial polarization equation with $P_s$ gives $bP_s A_s+\gamma P_s s(F')=d$. The on-shell comoving radial energy flux vanishes. The comoving energy and radial stress are

$$
 e=Q\rho_d-p_d+W+\Pi+\gamma F,\qquad
 p_r=p_d-W+\gamma(\Pi F'-F).
$$

For the radial stress, the $W$ anisotropy contributes $+d$. The acceleration and gradient pieces give $-P_s A_s-\gamma P_s[s(F')+F'A_s]=-d$, leaving the result above. For $\Pi F'=2F$ this reproduces QX17B's radial stress. The clock-frame identities give the defect

$$
                          e+p_r-Q\rho=-d .
$$

Restoring SI units as in QX17B, $e,p_r,W,\gamma F,d$ are energy densities, the term $\Pi$ in the energy is $c^2\Pi$, the charge term in the defect is $Qc^2\rho$ if $\rho$ is in mass units, and $b=1+\gamma F'/c^2$. The velocities below are measured in units of $c$.

## Timelike surface

Let $U$ be a unit future time tangent and $m$ the common outward unit normal to the surface, both in the radial spacetime two-plane. In its rest frame $n=\Gamma(U+v m)$, $s=\Gamma(m+vU)$. A continuous, piecewise differentiable clock with a differentiable trace has a unique tangential derivative $B=U(\tau)=Q\Gamma$. Clock gradients can jump. Assume finite one-sided bulk fluxes that define weak distributions, no sheet of clock current or stress-energy, and a continuous metric with locally bounded connection. Integrating the separate current and stress conservation laws across the surface gives common normal charge flux $j=J\cdot m$, energy flux $f=-T(m,U)$, and radial momentum flux $T(m,m)$. Standard minimally coupled matter obeys its own conservation equation. Bounded connection terms have vanishing pillbox integrals. A junction action, a singular surface stress, or independent concentrated flux would change these conditions and requires its own field solution. These conditions are necessary for bulk matching. A solution involving products of singular clock derivatives must also define those products.

For radial states with vanishing comoving energy flux,

$$
 j=\Gamma(\rho v-\lambda P_s/Q),\quad
 f=(e+p_r)\Gamma^2v,\quad
 T(m,m)=p_r+(e+p_r)\Gamma^2v^2 .
$$

* In an open exterior region with $P=0$, the polarization current contribution vanishes, $j_o=\rho_o\Gamma_o v_o$ and $e_o+p_{r,o}=Q_o\rho_o$. This holds for the quadratic dust sector even when its finite pressure is retained. Consequently $f_o=Bj_o$.
* In the stationary interior take $n(Q)=n(F')=0$, as for $\tau=Ct$ with constant $C$, a static metric and a time-independent polarization. Then $\lambda_i=0$, $j_i=\rho_i\Gamma_i v_i$ and $f_i-Bj_i=-\Gamma_i^2 v_i d_i$.
* If $j\ne0$, finite bulk density implies $v_i\ne0$. Any nonzero interior polarization gives $d_i>0$. The two traces disagree on $f-Bj$. This argument needs no division by charge density and already fails before imposing normal momentum balance. It applies instantaneously to accelerating surfaces and allows unequal clock normals. Defining the field equations at a singular clock requires additional control.
* If $j=0$ and each advected density is positive, both velocities vanish. Then $Q_i=Q_o$, both dust pressures agree for the unchanged constant $\mu_K$, and normal momentum balance additionally requires $W_i=\gamma(\Pi_i F'_i-F_i)$. Such an interface carries zero through-flow at that event. Previously deposited charge would require a separate history.

## Time-dependent interior and mixed phases

For general radial bulk traces the defect equals

$$
 f-Bj=\Gamma^2\bigl[\lambda P_s-vd\bigr]=B P_s U(S).
$$

The last equality follows from $U=\Gamma(n-vs)$. A pure exterior therefore requires $P_{s,i}U(S_i)=0$ on a matched interior face. A mixed exterior obeys the more general requirement $[P_sU(S)]=0$, together with current and normal momentum balance. These are boundary conditions for a potential solution. An evolving $\lambda P_s/Q$, finite-width conversion, nonradial stress, surface concentrations, a previously assembled halo, and coarse-graining across a caustic require separate calculations. In particular a standing velocity field with time-dependent clock normalization may have $\lambda\ne0$.

The pillbox conditions concern the complete QX17 current and Hilbert stress. Integrations by parts on smooth bulk patches leave interface terms when the traces differ. Any resulting surface current has its own tangential divergence in the pillbox balance and must be included in the counted charge. In a regular metric minimally coupled matter and the clock obey separate covariant stress balance. Gravity can redirect energy over a finite distance and time. It supplies no delta-function impulse to this source-free pillbox when the connection and bulk stresses are bounded.

## Continuous-clock test of the prescribed density edge

There is a separate constraint when $\tau$ is $C^1$, $Q>0$, the metric is regular, and the timelike spherical edge intersects a leaf transversely. Assume piecewise regular bounded traces, locally sub-saturation polarization, finite bulk $\Pi$ without a surface measure, and the same fixed $\mu_K$. Integrating $D_iP^i=\Pi$ across the edge on a leaf forces the radial $P_s$ to be continuous. Integrating $s(b/Q)=K W'\operatorname{sgn}(P_s)/Q$ does the same for $b/Q$. The right hand side is bounded locally. Continuous $Q$ and positive $\gamma$ then give continuous $F'(\Pi)$. On a face with $\Pi>0$, strict monotonicity of $F'$ in the positive branch forces the two traces of $\Pi$ to agree. The adopted AC21 blend has $F''>0$ there and $F'=0$ for $\Pi\le0$. The comoving charge and energy just derived are consequently continuous. At a standing inner trace this constrains the physical weak-field cold density of the adopted halo. For a regular lab observer comoving at that trace, finite bulk $T,J$ and the continuity of $n$ give the same conclusion. A thin resolved layer can have steep continuous gradients, even if an idealized cumulative formula has distinct slopes.

In four native zero-redshift XJ1 galaxy bins, $h=\rho_{\rm law}(R_3^-)/(t\rho_{\rm ref}(R_3^+))$ is different from unity. The following values use the actual library's mass bins and $t$. Values of $\Pi/\rho_{\rm DE}$ and $\gamma F/W$ use the nominal Newtonian static law face $P_s=M_{\rm law}(<R)/(4\pi R^2)$, the QX17B lengths, and the quadratic branch there. They illustrate the singular-edge and zero-flux traction tests at the target layout. They do not measure a time-dependent bulk solution.

| Calibration | $\log_{10}(M_b/M_\odot)$ | $R_3$ (kpc) | $h$ | $\Pi/\rho_{\rm DE}$ | $\gamma F/W$ | $d/(Q\rho c^2)$ |
|---|---:|---:|---:|---:|---:|---:|
| Canonical | 9.396821 | 33.1450 | 1.523220 | 1085.66 | 2.184e-7 | 6.197e-8 |
| Canonical | 10.462329 | 75.2614 | 0.950211 | 717.65 | 4.273e-8 | 2.114e-7 |
| Alternate | 9.396699 | 33.1361 | 1.743588 | 817.57 | 2.429e-7 | 6.811e-8 |
| Alternate | 10.462206 | 75.2341 | 1.069463 | 540.58 | 4.751e-8 | 2.324e-7 |

For positive nonzero advected charge flux magnitude, $|f_i-Bj_i|/(B|j_i|)=d_i/(Q_i\rho_i)$ in geometric units. The last column evaluates this fraction on the nominal $\mu_K=0$ law face with SI rest energies. Its scale is around one part in ten million of the rest-energy flux. A leading rest-mass-only continuity calculation loses precisely this constraint.

## Checks and sources

Run `python3 -B closure_2026_12_02/CODEX_rule6_dynamics/junction/check.py` for the exact contractions and the stress-sign control. Run `python3 -B closure_2026_12_02/CODEX_rule6_dynamics/junction/native_edges.py` for the four native rows. The native script verifies interior mass at the join, exterior mass at turnaround, and slopes against a tenfold step change. The earlier workspace review tabulated the same density ratios with analytic derivatives. The input hashes, software versions, completed run status, and validation checks for this calculation are in [the verification manifest](verification/manifest.json). [Numerical and symbolic output](verification/stdout.txt). The checks are exploratory and deterministic. The flux obstruction follows from the identities and trace hypotheses for any such interface.

* `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md`, equations (A), (E2)–(E6).
* `closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md`, sections 1–2, including the radial stress and on-shell vanishing momentum density.
* `closure_2026_11_28/OUT1_outlet_in_the_action/out1_derive.py`, the general-$F$ covariant stress and multiplier conventions. OUT1 previously tested outlets and surface work on specific moving skins.
* `action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/FROZEN_CRITERIA.md`, the positive-branch construction, and `form.json`, its positive coefficients.
* `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py`, the mass construction. `reviews/claude_closure_review_2026_11_29/rule6/junction_check.py` is an earlier local cross-check, outside the starting commit.
