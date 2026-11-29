# SLR2a AMENDMENT A2 (POST HOC: written after the first K5 run had been read)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.

**What was seen first.** The first K5 run (kept as `first_run/slr2a_k5_first.out`) gave, for FERMI and F3C, H12-halo
pass sets that include every threshold below log10 xi ~ -12, besides a window near log10 xi -2 to +0.6 on reading J.

**The defect.** FROZEN_CRITERIA section 3 defines the edge shell as the place "where rho_halo falls from its r_c value
to 0" and implements it as a sweep of u from u(r_c) down to 1e-12 u(r_c). For small thresholds u(r_c) is huge (1e41 at
log10 xi = -40), so the sweep stops at u ~ 1e29 and never enters any gate's convex band: the halo's fall to zero is not
sampled. The low-xi passes are an artefact of the sweep floor, not of the physics the text names.

**Change.** The edge sweep runs from u(r_c) down to min(1e-12 u(r_c), 1e-10) (log spaced, 200 points above 1e-12 u(r_c)
as before, plus 200 points from there to 1e-10 when that is lower). Nothing else changes: no threshold, line, reading,
gate, mass or radius. The as-frozen run stays on disk and is quoted beside the amended one.

**Reported additions (post hoc, sets no label).** For gates whose J0 screen passes W1 and H12: (i) H5 closed-form bound
on the linear growth change, |dD/D| <= (k_phys,max / mu)^2 with k_phys,max = 0.2 h/Mpc x 3401 (the gated term enters the
linear charge equation only through K rho_d k^2 / (mu^2 + beta k^2), beta >= 0 when S''(0) <= 0, so it is bounded by the
ungated term); (ii) H10 by PIK2's row 7, mu^2 S(u_Sun) <= 6223^2 per Mpc^2, u_Sun from the law's phantom of a 5e10 Msun
point at 8 kpc; (iii) the label carries FRAGILE when a bracket reading (J10, J200, I0) has no passing threshold, as
FROZEN_CRITERIA section 7 already says.
