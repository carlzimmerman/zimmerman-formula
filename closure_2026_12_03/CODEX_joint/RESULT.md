# Form B after Gaia DR4 — joint theory test

**Full closure remains open.** A finite additional gravity response has a viable spherical lensing shape and a locally stable weak-field realization. It fails to produce the required inner cold profile in the collapse tested here. The adopted theory and the new field both leave the coefficient \(\kappa\) free.

The target is one theory that fixes \(a_0=\tfrac12 c\sqrt{G\rho_{\rm DE}}\) independently of galaxy fits, evolves halos from cosmological initial data and predicts both rotation and lensing from the same physical metric with stable dynamics. The starting point is [the six rules](../../closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md), [P9](../OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md), [the charge obstruction](../JSS1_joint_ingredient_screen/RESULT.md) and [the post-release tests](../CLOSING_STATEMENT.md). This is exploratory work. The new equations are proposed extensions. The record's two calibration choices are tested separately. Its alternative uses total density in setting the scale. [Density conventions](../../closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md)

## What the equations explain

A nonlinear scalar sourced by enclosed baryons adds an effective halo. Its response depends on the local curvature of the field's level surfaces. In spherical symmetry the additional enclosed gravitational mass is
\[
M_\chi(<r)=\sqrt{\frac{M_b(<r)\,a_0}{G}}\left[(b+D)\arctan\frac{r}{b+D}-b\arctan\frac{r}{b}\right],
\quad b=250\,{\rm kpc}\left(\frac{M_b(<r)}{5\times10^{10}M_\odot}\right)^{1/6},\quad D=1.43\,{\rm Mpc}.
\]
It gives finite total effective mass for a finite isolated baryon mass and nonnegative effective density for an increasing baryon inventory. The extra gravitational mass at the fiducial source is about 260–286 times the baryonic mass integrated to infinity. Treating it as extra material on top of the host would break the fixed material budget. The shape is encoded through an inverse variational construction. [Static field and conditional relaxation](field.md)

Making the direction field an independent unit vector gives first-derivative equations with positive linear perturbation energy and tunable subluminal speeds on regular spherical annuli with fixed sources. This result includes angular perturbations. The proof requires bounded coefficients and a boundary condition. The center, overlapping sources, metric backreaction and cosmological evolution remain outside it. [Direction-field equations and proof](direction.md)

## Where the joint test succeeds and fails

| Question | Result |
|---|---|
| Can the adopted action fix ½? | Every positive scale preserves its geodesic vacuum and quadratic response. The first distinguishing term is cubic. A proposed equality of saturation work and vacuum energy diverges for Form B. [Action](coefficient.md) · [Work integral](normalization.md) |
| Can moving the existing host mass fix galaxy lensing? | At fixed ISO1 environment and stack, any positive host distribution gives \(\chi^2\ge112.95\) against a 73.683 cutoff. [Projection bound](galaxy/RESULT.md) |
| Can one added profile fit both lensing scales? | Central galaxy \(\chi^2=73.614/73.635\) including exterior neighbors and offset hosts. Maximum absolute cluster residual \(1.901/1.836\) standard errors with the measured extended gas model. [Joint fit](scaling/RESULT.md) · [Full cluster replay](cluster/response.md) |
| Can it fit by acting only on light? | A finite positive-total-mass additional source with separately conserved stress, radial null energy condition and zero change to orbital gravity is excluded under static spherical weak-field Einstein equations. [Stress constraint](cluster/tension.md) |
| Can the field generate the right host? | An equilibrium can be built by prescribing the orbital angular momenta. Live radial collapse with instantaneous or delayed response falls short at 30 kpc. At fixed saved masses, no coefficient yields exact agreement at 10 and 30 kpc. [Formation and bound](formation.md) · [Orbit construction](orbits.md) |

**The lensing fit uses the project's existing host profiles.** Two lengths and the exponent were selected after inspecting the data. The galaxy comparisons use a linear sum over exterior neighbor responses, an approximation for a nonlinear field. The alternative environment fails. The tiny margin against the original 48-point cutoff is a descriptive comparison with a threshold fixed for another model. An illustrative three-parameter adjustment would erase it. The 120 cluster comparisons reuse the same sample. Outer galaxy bins are sensitive to imperfect isolation. [Brouwer et al., Figure 3 and Appendix A](https://arxiv.org/pdf/2106.11677)

**The formation test evolves a different, live host.** It starts with the earlier conditioned early-host launch and the same imposed 90% gas capture. The successful lensing geometry produces an inward force 17–24% too small at 30 kpc on the three instantaneous settings. The new scalar's universal force ceiling makes the missing force too large to supply at fixed material inventory. The material at the center must be redistributed and the enclosed stock at 30 kpc increased if one keeps the saved baryon profiles and geometry. The extensions have yet to derive the third-caustic rule or meet the remaining frozen tests of Form B.

## Scientific decision

The useful result is a **conditional target for an extended gravitational field**. There is a sharp reason to insist on a common formation and lensing calculation. At fixed effective geometry, changing the scalar source or coefficient alone cannot bring the simulated inner inventory onto the law. The next discriminating formation calculation would need to evolve angular momentum and dissipation in the cold sector, retain the actual host mass loss or gain, and project those same objects and their neighbors. The existing radial sheets cannot represent torques. A microscopic normalization would separately have to fix the cubic response at fixed vacuum energy. The regular vacuum, duality, the local positivity bounds and the fit do not do so.

## Evidence and review

Checkpoint joint-1, 2026-12-03. Base revision b53f9e57cfe7e4ca6d2c9b61e909580d5bab6969, assessment revision 10600e4a4da6209847d885421cb75aa6fc026193. The workspace had other edits and concurrent commits. Fifteen completed numerical manifests validated against the recorded file hashes. Their principal project inputs were compared with the base where tracked. The dynamic cluster grader has further transitive dependencies. The code, contracts, results and manifests are under this directory. Reproduction commands are in the linked reports.

The proofs of the field Hessians and the force bound received independent algebraic checks within this investigation. The force separator at 0.4 is checked with rational arithmetic on all 22 relevant saved inventories. An independent shell projection changed the cluster residuals by at most \(1.5\times10^{-5}\) standard errors. This constitutes internal analytic and numerical review. External replication and independent observational validation remain open.

