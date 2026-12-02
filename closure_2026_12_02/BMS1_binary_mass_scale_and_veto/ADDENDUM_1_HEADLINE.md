# BMS1 Addendum 1 (frozen before any BMS1 DR4 data): Part A's headline, before/after separation in sigma

Written 2026-12-02 at the owner's request (relayed by the coordinating session: report BMS1 as how much it sharpens
the main wide-binary test, as a before/after separation in sigma, per footing, frozen before DR4 data). Committed
alone, before the BMS1 DR4 query and before any DR4 wide-binary fit line is read. It adds a reported number; it
changes no rule of FROZEN_CRITERIA.md. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
Adopts nothing.

## H1. The separation between form B and Newton / LCDM (the asked-for number)

Form B's registered wide-binary prediction is gamma = 1.000 on both footings (CQ2's sealed v3s prediction, the 11-05
rows, owner decision 2026-11-15: "Both predict gamma = 1.000, a Newtonian binary"). LCDM / Newton also predicts
gamma = 1. So

  S_B = |gamma_B - gamma_Newton| / sigma_tot = 0 / sigma_tot = 0 sigma, BEFORE and AFTER, canonical and alt,

whatever the mass calibration does to sigma_tot. Stated in advance as the headline: **the main wide-binary test does
not separate form B from Newton / LCDM, and no mass calibration can make it do so.** The test can only exclude form B
from above (a measured boost). BMS1 sharpens that exclusion power, not a discrimination.

## H2. What BMS1 can sharpen: the reach above gamma = 1 (information)

S_X = (gamma_X - 1) / sigma_tot, per footing, for gamma_X in:
- Arm A's floor (Amendment 10; the law-first anchor of the D2 rows): 1.1614 canonical, 1.1917 alt;
- the no-verdict edge 1.23 (both);
- the conventional-MOND benchmark 1.33 (both; not the framework).

- BEFORE: sigma_tot,before = sqrt(sigma_fit^2 + sigma_sys^2), sigma_sys = the 0.020 floor of sigma_sys(b), sigma_fit
  = the DR3 local build's 0.05500 canonical / 0.05125 alt (VET1 K1). When the release session commits DR4's sigma_fit
  and sigma_sys(b), the same lines are reprinted with them (labelled DR4), nothing else changed.
- AFTER: sigma_tot,after = sqrt(sigma_fit^2 + sigma_sys^2 + sigma_mass^2), sigma_mass = sqrt(Delta^2 + sigma_Delta^2),
  Delta = the sub-grid gamma-hat shift of the central r(M_G) (A5), sigma_Delta its spread over the 20 draws, per footing.
- Sharpening factor F = S_X,after / S_X,before = sigma_tot,before / sigma_tot,after. Named in advance: F <= 1 by
  construction. The chain's mass relation carries no explicit sigma_sys entry today (its 5 % per-pair calibration
  lives inside the model MC), so an independent dynamical calibration can only confirm the assumed scale (F = 1 to the
  printed precision) or reveal a term (F < 1) and a shift Delta of the registered gamma-hat. F > 1 would need the
  calibration to replace a counted term; there is none to replace. If Delta is used as a correction (owner decision
  only), the shifted gamma-hat is printed beside the registered one, never instead of it.
- Also printed: the number of sigma by which a measured gamma-hat equal to Newton would exclude each gamma_X, before
  and after (the same S_X), and whether sigma_mass is below 10 % of sigma_tot,before ("mass scale not a limiting term").

## H3. Next routes if the A1 query is awkward (owner: do not stop at NOT EVALUABLE)

In order, each logged in DEPARTURES.md if used: (1) if `nss_masses` dynamical rows are < 30 systems in the window,
widen the window only in distance (parallax > 2 mas) and G (< 19), printed as a variant; (2) masses from
`nss_two_body_orbit` SB2 + astrometric orbits computed directly (Thiele-Innes semi-major axis, period, parallax,
mass ratio from K1/K2) with the same A3-A5 rules; (3) the published DR4 mass-luminosity relation if its table is public,
compared with the chain's cubic on the sample's M_G grid as r(M_G) = M_DR4-MLR(M_G) / M_chain(M_G) with its own stated
errors. Each route's number is printed with its route name; none is pooled with another.
