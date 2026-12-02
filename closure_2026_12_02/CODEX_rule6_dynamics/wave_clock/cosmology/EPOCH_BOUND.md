# A mass bound from two epochs, allowing every initial phase

For the homogeneous canonical D0 complex wave in flat, expanding general relativity, the project's nucleosynthesis and recombination abundance requirements together imply **$m\ge1.0799\times10^{-21}$ eV** on the canonical calibration (**$1.0797\times10^{-21}$ eV** on the alternate, rounded down). This bound applies to arbitrary initial amplitude, velocity and phase at fixed positive cosmological charge. In particular it excludes the previously simulated galactic wave mass $7.5975\times10^{-23}$ eV even though that mass passed the archived linear half-response test. A separate oscillator bound raises the threshold in the tested range. There are explicit homogeneous trajectories at $10^{-20}$ eV that pass both epoch requirements. [Native gates B1b and C1](../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Independent bound and coupled evolution](background/RESULT.md) · [Numerical coefficients](epochs.json)

## Common hypotheses

Use $c=\hbar=1$, energies in $8\pi G\rho$ units, $Y=|\psi|^2$, and the canonical homogeneous wave $E=|\dot\psi|^2/(2m^2)+V(Y)$. Let $q(Y)=\sqrt{2V'(Y)}$ be the algebraic D0 frequency, $q_s=1+1/\sqrt\lambda$. Then $1\le q\le q_s$, $V\ge Y/2$, and $0\le K_D=YV'-V\le K_{\max}=2\mu^2/\lambda$. The last identity follows from $K_D=2\mu^2(1-1/\sqrt{1+\lambda x^2})/\lambda$ in the native parameter $x$. Choose the positive comoving charge $I_0$ so that $|\operatorname{Im}\psi^*\dot\psi|/m=I_0/a^3=:I$. Radiation, pressureless baryons and a nonnegative constant $\Lambda$ supply the other sources. Isotropy sets the native spatial polarization to zero. [Amplitude potential](../covariant/RESULT.md) · [D0 fit](../../../../closure_2026_11_08/KR1_running_k_mass/kr1.json)

Write $R=R_0/a^4$, $b=b_0/a^3$ and $H_R=\sqrt{R_0/3}$. Define $a_B$ by the archived 0.1 MeV prescription and $a_f=1/1101$. Passing requires $E_B\le E_B^+=I_B+0.067R_B$ and $E_f\le E_f^+=1.001 I_f$. At the early epoch rotate the two real field components so the instantaneous velocity lies on the real axis. The perpendicular component $y$ has $\dot y_B=0$ and, by choice of sign, $y_B\ge F_B=I_B/\sqrt{2E_B^+}$. The canonical $F_B$ is $1.2572\times10^7$ Mpc$^{-1}$. At recombination $|\psi_f|\le F_f=\sqrt{2E_f^+}=10.386$ Mpc$^{-1}$. Friedmann positivity gives $|d\psi/d\log a|\le\sqrt6 m$. The triangle inequality alone yields $m\ge(F_B-F_f)/(\sqrt6\log(a_f/a_B))$, **$2.5512\times10^{-24}$ eV** canonical.

## A bound while the early field is almost frozen

The perpendicular component obeys $(a^3\dot y)^{\cdot}=-a^3 m^2q(Y)^2y$. As long as $y>0$ it decreases from $y_B$. With $U=a/a_B$ and $H\ge H_R/a^2$, two integrations give

$$
y_B-y(a)\le y_B\frac{m^2q_s^2 a_B^4}{H_R^2}
\int_1^U x^4(1/x-1/U)\,dx
=y_B\frac{m^2q_s^2 a_B^4}{H_R^2}(U^4/20-1/4+1/(5U)).
$$

The final bracket is at most $U^4/20$. Take $a_s^2=cH_R/m$ with $c=3$. Up to $a_s$, the fractional upper bound is at most $1-L$, where $L=1-q_s^2c^2/20=0.54984$. A first zero before $a_s$ would contradict $L>0$. Consequently $|\psi_s|\ge L F_B$. This argument uses an inequality for the actual expansion. Scalar domination at or before nucleosynthesis does not invalidate it.

## A bound integrating back from recombination

Let $D=\operatorname{Re}(\psi^*\dot\psi)/m$, $u=a^3$, $s=3H/(2m)$ and $J=u(E+sD)$. The algebraic inequality $|D|\le E$ follows from $V\ge Y/2$. The scalar equation and energy conservation give

$$
\dot J=u(\dot s D-3H K_D),\qquad
\frac{d}{dt}[(1-s)J+K_{\max}u]
=u\{-\dot s[E+(2s-1)D]+3H[K_{\max}-(1-s)K_D]\}.
$$

The null energy condition gives $\dot H\le0$. For $0\le s\le1$ both terms on the right are nonnegative, and $(1-s)^2 u E\le (1-s)J\le u E$. Hence for any early point within that interval, $(1-s)^2a^3 E\le Z$, where $Z=a_f^3(E_f^++K_{\max})$. No averaging over the scalar oscillations enters this bound. [Formal derivative, sign and endpoint implications](../../EpochClock.lean)

To extend this estimate back to $a_s$, choose $h=0.35$ and $d=1-3h/2$. Initially at recombination $H_f<h m$ in the mass range below. If $H$ first equaled $hm$ going back before reaching $a_s$, the established envelope gives $E\le Z/(d^2a^3)$. Since $a\ge a_s$, the Friedmann equation there would give

$$
(H/m)^2\le c^{-2}+\frac{b_0+Z/d^2}{3(cH_R)^{3/2}\sqrt m}+\frac{\Lambda}{3m^2}<h^2.
$$

The last strict inequality holds above $7.045\times10^{-25}$ eV canonical, with $\Lambda$ conservatively replaced by $3H_0^2$. This rules out the first crossing. It yields $|\psi_s|\le\sqrt{2Z/a_s^3}/d$. Combining the two bounds gives

$$
m\ \ge\ cH_R\left(\frac{L^2F_B^2d^2}{2Z}\right)^{2/3}.
$$

Throughout the excluded mass interval $a_B<a_s<a_f$. The simpler excursion bound already excludes all smaller masses up to the lower end of the interval. This establishes the stated necessary bound for the canonical complex wave across all positive masses. Each calibration uses its own fitted densities. The numbers 3 and 0.35 only choose an interval for this proof. The tests do not use them as parameters of the clock action. [Constants, overlap checks and replay](epochs.py)

## An exactly soluble radiation comparison

With prescribed pure radiation expansion and the saturated harmonic potential $V=q_s^2Y/2$, let $x=mq_st$. A real basis for the two field components is $x^{-1/4}J_{1/4}(x)$ and $x^{-1/4}Y_{1/4}(x)$. Write $A$ for the matrix of these functions and their $x$ derivatives in rows. Its determinant is $2/(\pi x^{3/2})$. Then $G=(\pi/2)x^{3/2}A^T A$ has determinant one. Normalize the real Gram matrix $S$ of the two complex solution coefficients to determinant one using the conserved charge. The instantaneous energy divided by $q_s I$ is $\mathrm{tr}(SG)/2$, and the late-time value is $\mathrm{tr}(S)/2$. [Bessel Wronskian](https://dlmf.nist.gov/10.5.E2) · [Derivative identity](https://dlmf.nist.gov/10.6.E2)

If the late ratio is at most $r\ge1$, put $r_0=\mathrm{tr}(G)/2$. The minimum instantaneous ratio is $\cosh[\max(0,\operatorname{acosh}r_0-\operatorname{acosh}r)]$. This follows by orienting the longer coefficient ellipse axis along the smaller eigenvalue of $G$ and then choosing its stretch up to the allowed limit. With $r=1.001/q_s$, the radiation model crosses the BBN ceiling at **$5.4531\times10^{-21}$ eV** canonical. The unique circular late state crosses at **$5.6027\times10^{-21}$ eV**. These are conditional radiation-background results; early scalar domination invalidates using the prescribed scale factor there. The coupled circular calculation gives **$5.6036\times10^{-21}$ eV**. [Numerical comparison](epochs.json) · [Self-gravitating trajectories](background/RESULT.md) · [Earlier charged-scalar cosmology](https://doi.org/10.1103/PhysRevD.89.083536)

## When the phase couples to an independent frame

The charge and the energy must be varied again if the phase has an additional derivative coupling. For the compensated interaction in the independent-frame study put $b=\beta Y$, with $0\le b\le1$ and nonnegative unconstrained static energy $U=V-bYq^2/2$. Its homogeneous fixed-charge energy is

$$
E=\dot f^2/(2m^2)+I^2/[2Y(1+b)]+bq I/(1+b)+Yq^2/[2(1+b)]-K_D,\quad f=\sqrt Y .
$$

For $I>0$ this gives $Y\le4(E+K_{\max})$. Also $I=(1+b)Y\dot\tau-bYq>0$ implies $I^2\le4YE$ when $U\ge0$. Since the radial kinetic energy remains positive, the same Friedmann excursion argument gives the less restrictive necessary bound

$$
m\ge\frac{I_B/(2\sqrt{E_B^+})-2\sqrt{E_f^++K_{\max}}}{\sqrt6\log(a_f/a_B)}.
$$

It is **$1.80\times10^{-24}$ eV** on either calibration, still above the earlier turnaround half-growth mass. The stronger $10^{-21}$ eV analytic bound above uses the canonical Cartesian field equation and should not be transferred to an amended action. The different charge law must also be used in any halo calculation. [Compensated frame action](../frame_action/RESULT.md) · [Two fixed-charge inequalities in Lean](../../EpochClock.lean)
