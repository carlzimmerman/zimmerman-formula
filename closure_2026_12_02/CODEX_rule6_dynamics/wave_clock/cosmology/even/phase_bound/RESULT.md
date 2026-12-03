# Two cosmological epochs exclude an isolated standing-wave galaxy on this branch

At its fitted positive mean charge, the orientation-even action needs **$m>5.70\times10^{-23}$ eV for every regular homogeneous initial amplitude, radial velocity and phase** that meets the archived nucleosynthesis expansion and recombination abundance limits. The most permissive isolated, single-frequency galaxy with the required outer-shell charge needs $m<4.08\times10^{-24}$ eV. The intervals are disjoint on each calibration. This conclusion is independent of the initial state chosen in the reaction-network calculation. The cosmology assumes flat expanding general relativity with conserved radiation, baryons, nonnegative $\Lambda$ and the original frame. The galaxy assumes a static spherical, normal-aligned exterior, finite isolated wave energy, and an escape speed to infinity at most 1,000 km/s beyond $0.8R_3$. [Galaxy proof and 387 cells](../../../even_frame/standing_wave/RESULT.md) · [Frozen cosmology criteria](../../../../../../closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md) · [Numerical bounds](results.json)

## Forward from the early abundance limit

Use natural units and absorb $8\pi G$ into energies. Let $f=\sqrt Y$, $I=I_0/a^3$, $T=\dot f^2/(2m^2)$, $E=T+U$, $U=IQ-L$ and $q_s=1+1/\sqrt\lambda$. The true homogeneous phase rate $Q$ optimizes the charge Legendre transform. Write $R=R_0/a^4$ and $H_R=\sqrt{R_0/3}$. The two gates imply $E_B\le E_B^+=I_B+0.067 R_B$ at the repository's $a_B$ and $E_f\le E_f^+=1.001 I_f$ at $a_f=1/1101$. Bounding the phase Lagrangian by $(1.05)YQ^2/2-c_0Y$ before its Legendre transform gives
\[
 E\ge T+c_0 f^2+\frac{I^2}{2(1.05)f^2},\qquad c_0=(1-0.05q_s^2)/2 .
\]
Consequently $f_B\ge F_B=I_B/\sqrt{2(1.05)E_B^+}$, $f_f\le F_f=\sqrt{E_f^+/c_0}$ and $|df/d\ln a|\le\sqrt6\,m$ by Friedmann positivity. The last inequality between the endpoints alone excludes $m\le2.4\times10^{-24}$ eV on either calibration. [Action and coercivity](../RESULT.md)

The radial equation is $(a^3\dot f)^{\cdot}=a^3 m^2 Df$. Variation at fixed phase rate gives $D=(Q^2-q^2)C$ with $0.9499<C<1.0501$, hence $D\ge-1.0501q_s^2$. Positive charge and finite energy keep $f>0$. Choose a scale $a_s^2=cH_R/m$. Take a maximum $f_M$ on $[a_B,a_s]$. If it occurs at $a_s$, the estimate below is immediate. At an interior maximum $\dot f=0$. At an initial maximum the incoming speed is at most $m\sqrt{2E_B^+}$. After the maximum, integrate the radial equation twice using $H\ge H_R/a^2$ and $f\le f_M$. Initial inward motion costs at most $m\sqrt{2E_B^+}a_B^2/H_R$ in amplitude. The force costs at most
\[
 \frac{1.0501q_s^2m^2 f_M}{H_R^2}
 \int_0^{a_s}\!\frac{da}{a^2}\int_0^a b^4\,db
 =\frac{1.0501q_s^2 c^2}{20}f_M .
\]
Extending the positive integration kernel down to zero enlarges this upper bound. With $L_c=1-1.0501q_s^2c^2/20$ and $\kappa=\sqrt{2E_B^+}a_B^2/H_R$, both choices below have $L_c>0$, giving $f_s\ge L_cF_B-\kappa m$. The proof allows either sign of initial radial velocity and arbitrarily many extrema. [Exact force and sign](../../../even_frame/standing_wave/RESULT.md)

**Independent bound using excursion alone.** From $a_s$ to $a_f$, $f_s\le F_f+\sqrt6m\ln(a_f/a_s)$. For $c=0.75$ the lower bound exceeds this upper bound throughout $2.4\times10^{-24}\le m\le4.65\times10^{-24}$ eV. The upper bound rises with mass throughout this interval and the lower bound falls. At the upper end the mismatch still exceeds $2.0\times10^4$ Mpc$^{-1}$ on both calibrations. This argument already excludes every isolated galaxy cell.

## Backward from recombination

Write $K=YV'-V\in[0,K_{\max}]$, $\delta=q_s-1$, $Y_s=2\mu^2/\sqrt\lambda$, $K_{\max}=\delta Y_s$, $s_Q=Q^2/q^2-1$, $\alpha=.05\exp(-Y_s/Y)$ and $e=Yq'/q$. For $F(s)=\sqrt{1+s^2}-1$, the homogeneity defect in the virial identity obeys
\[
 R_v=L-YL_Y=K-\frac{\alpha Yq^2}{2}
 \left[\frac{Y_s}{Y}F+2e\{F-(1+s_Q)F'\}\right]\le1.13K_{\max}.
\]
The first bracketed term is nonnegative. The second uses $|F-(1+s_Q)F'|\le1+\sqrt2$. In D0 let $I_D=Yq$, $d=Y_s/I_D$ and $h=\sqrt{1+d^2}$. Then $I_D\,dq/dI_D=\delta d^2/h^3$ and $e=(I_D\,dq/dI_D)/(q-I_D\,dq/dI_D)$. Since $q\ge1$ and $d/h^3\le1$, $Ye\le\delta Y_s/(1-\delta)$. The resulting coefficient is below 1.121 on each calibration. The one-sided bound permits $R_v<0$.

Set $u=a^3$, $B_v=\sqrt{2c_0}f\dot f/m$, $s=3H/(2m\sqrt{2c_0})$, and $J=u(E+sB_v)$. Coercivity gives $|B_v|\le E$. Energy conservation and the radial equation give $\dot J=u(\dot s B_v-3H R_v)$. The null energy condition gives $\dot s\le0$. For $s\in[0,1]$, $W=(1-s)J+1.13K_{\max}u$ obeys
\[
 \dot W=u[-\dot s(E+(2s-1)B_v)+3H(1.13K_{\max}-(1-s)R_v)]\ge0.
\]
Thus $(1-s)^2a^3E\le Z=a_f^3(E_f^++1.13K_{\max})$ as long as $s\le1$ on the interval to recombination.

Choose $c=3$, $h_0=0.35$, $d_0=1-3h_0/(2\sqrt{2c_0})$. At recombination $H_f/m<h_0$ for $m\ge2.4\times10^{-24}$ eV. At a putative first crossing of $H=h_0m$ going backward above $a_s$, the envelope and Friedmann would require
\[
 h_0^2\le c^{-2}+\frac{b_0+Z/d_0^2}{3(cH_R)^{3/2}\sqrt m}+\frac{\Lambda^+}{3m^2},
\]
where $\Lambda^+=3H_0^2$. The right side is smaller by more than 0.00486 at the lower end of the mass interval and decreases thereafter. Thus $f_s\le\sqrt{Z/(c_0a_s^3)}/d_0$. At $m=5.70\times10^{-23}$ eV the forward lower bound still exceeds this upper bound by $1.36\times10^4$ and $1.12\times10^4$ Mpc$^{-1}$ on the respective calibrations. Reducing $m$ within the interval increases the discrepancy. Combining this with the direct initial excursion covers every positive mass through the quoted floor. [Earlier canonical virial argument](../../EPOCH_BOUND.md)

The replay reads the fitted decimals directly, checks inequalities with 55-digit interval arithmetic, and repeats them with 60-digit point arithmetic. From this directory run **python3 -B check.py --out replay.json**. The galaxy shell ceilings come from their separate calculation. [Calculation](check.py) · [Element abundances](../../nuclei/RESULT.md)

In the regulated frame, a homogeneous isotropic solution with vanishing polarization has $G_{\rm cos}/G_{\rm measured}=\gamma=0.99999998$. At **fixed physical densities, charge, thresholds and upper bound on the cosmological constant**, redo the calculation with $H_R\mapsto\sqrt\gamma H_R$ and $\sqrt6\mapsto\sqrt{6/\gamma}$ in the excursion speed. Keeping the original matter numerators in the two Friedmann upper bounds is conservative since $\gamma<1$. The two incompatibility intervals persist. The static wave equation is unchanged for any metric satisfying the shell hypotheses. The calculation assumes these hypotheses and supplies no galaxy solution or cosmological parameter refit for the regulated action. Time-dependent infall and a cosmological exterior can change the shell argument. [Regulated action and gravitational constants](../../../even_frame/vacuum_modes/RESULT.md)
