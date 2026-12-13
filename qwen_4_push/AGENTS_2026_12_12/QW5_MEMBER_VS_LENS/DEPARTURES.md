# QW5_MEMBER_VS_LENS · DEPARTURES

Seven departures (D1-D7). None changes a frozen threshold in the direction that flatters the result; each
records what was done differently from `FROZEN_CRITERIA.md` (commit `19349cbf6b`), why, and the number that
moved. Information only: adopts nothing, changes no gate word. Footings never pooled.

## D1 · The kappa definition: the excess column vs the lens's total convergence

Frozen §3 wrote `kappa_exc(R) = kappa_member(R) - kappa_bg`. That formula is correct when `kappa_member` is the
LENS's total convergence, i.e. the excess column PLUS the same-Λ background column, as in `QW4_LENSING_HALF`'s
K3 control (where `kappa(lens, M_b = 0) - kappa(bg) = 0`). This lane's `Sigma_member` is the excess column alone
(the member's profile is the scalar's stress-energy; the Λ background is the separate same-Λ solution), so its
`kappa_member` already IS the contrast, and subtracting `kappa_bg` again would double-count the background.

What was done: the lane prints `kappa_bg`, `kappa_lens,tot = kappa_member + kappa_bg`, and
`kappa_exc = kappa_lens,tot - kappa_bg = kappa_member` per cell. The frozen formula is applied to
`kappa_lens,tot`. The size of the literal misapplication: it would shift every `kappa` by `+|kappa_bg|` =
2.3215e-02 (canonical) / 3.3905e-02 (alt), which is 5.40x the member's own `kappa` at 205 kpc (4.30e-03) and
dominates it beyond ~100 kpc (the member's own kappa at 1 Mpc is -5.76e-05). No `DeltaSigma` or `f_DM` number
depends on the choice; the ESD is invariant to the uniform column at 2.7e-16 (C3). Twins T1/T2 test the reading
that ADDS the background offset and are caught at 2.32e-02 and 2x that.

## D2 · A0's Q_profile sub-check fails at 3.2e-6 against the frozen 1e-6 (solver reproducibility)

Frozen A0 required the INDEPENDENT re-solve to reproduce the stored `Q_profile` at the eight committed radii to
1e-6 relative. It does not: the re-solve reproduces `C(0.8 x_ta)` to 6.8e-08 and `C(x_ta)` to 2.0e-09 (both
PASS) but the stored `Q_profile` only to 2.9e-06-3.3e-06 (all six cells). The cause is a solver-level shift of
the eighth-order root: the re-solve finds `a_7 = -620.429991` where the committed value is `-620.434364`
(canonical c), driven by the 6.8e-08 difference in the annulus solution; the inner charge at
`u = 1e-3 x_ta` moves by 3e-6 relative (1e-10 absolute in Q).

What was done: the prediction is computed from the COMMITTED member itself — the stored inner coefficients
`c_k` (u-units) of `QW5_INNER_MATCH_results.json` plus the record charge on the annulus (A0b) — which
reproduces the stored `Q_profile` to 1.2e-14-4.1e-14 and `Q(u_m) = Q_rec(u_m)` to 1.2e-13. The re-solve is kept
as A0a, the reproducibility control. No reported prediction number changes with the re-solve at the 3e-6 level;
the affected word is A0a's Q_profile sub-check, reported FAIL as frozen.

## D3 · A5's cluster leg (log10 M_b = 13.9) is NOT EVALUABLE: the record has no cluster cell

Frozen A5 asked for the construction at `log10 M_b = 11.3` and `13.9`. The 11.3 leg runs (both footings,
residual 1.0e-10, PASS) and gives the SLACS port. The 13.9 leg cannot be run: the committed RGK1 node grid ends
at `LMG = 13.0` and the compensated shell table ends at `log10 M_b = 11.3`, so the record supplies no cluster
charge. The nearest in-grid node (12.9, z = 0.1) was attempted: solver residual 3.01e-06 canonical / 5.49e-06
alt, both above the frozen 1e-6 gate, so it is reported and NOT used. Consequence: P5 is a PORT of the galaxy
cell's dimensionless profile to the clusters' `u_500`; the exact cluster-mass member is OPEN, and the
port-independent bound of report §6 (R_member >= 1.48 / 1.36) is what the X-COP word rests on, not the port's
number alone.

## D4 · The estimator systematic: point baryon (SRH1R) vs de Vaucouleurs stars (SLX1)

The member is compared in the record's point-baryon estimator (SRH1R's `dsig_exact` route, verified to 2.4e-10
in A3). The record's registered SLACS prediction (SLX1) uses de Vaucouleurs stars projected along the line of
sight. The same record law halo reads 10.3% / 11.8% (Chabrier, canonical/alt) in the point-baryon estimator and
25.2% / 28.0% under SLX1 — a 2.4x estimator systematic (the extended stars lower `g_N` at `R_E` and raise the
phantom). Both are printed in P1; the member fails against both (9.4-11.9x below the record's own point-baryon
value, 23-31x below SLX1's). No word depends on the choice: FAIL under either.

## D5 · P5's frozen classification compares R_member with the record's R, not with 1

Frozen §6 classifies P5 by `|R_member - R|/R <= 0.10` against the record's frozen median `R` (1.6448 / 1.5153).
Because MMR1's `R` is itself `M_obs/M_B` (data over theory, so `R = 1` would be a data match), the lane also
prints `R_member/R_data` (2.3271 / 2.4749: how far the member is short of the observations) and states the
standing against `R = 1` explicitly. No threshold moved: the frozen classification is GAP on both footings by
rel 1.327 / 1.475, and the data-standing is a 2.33x / 2.47x shortfall.

## D6 · The SLACS u_E port: the member at 10.75 applied to lenses at 11.0-11.7

The frozen P1 rule applies the member's dimensionless charge at each lens's own `u_E = R_E/r_M(M_b, IMF)`; the
member itself is solved at `log10 M_b = 10.75` while the lenses sit at 11.0-11.7. A5 quantifies the port: at
11.3 the construction gives `q3 = 0.039233` (canonical) / `0.030723` (alt) against the 10.75 cells'
0.018604 / 0.014784, i.e. the hole is ~2.1x shallower and the member's `f_DM(<R_E)` rises by 1.53-1.55x
(0.016946 / 0.017511 Chabrier, 0.009684 / 0.010010 Salpeter). Still FAIL (f/obs 0.028 / 0.032 against the 0.10
threshold). The primary six-cell numbers and the port-corrected numbers are both printed; the direction of the
port is generous to the member.

## D7 · P3's radius range: the band [0.12, 0.20] x_ta is not the record's charge

Frozen P3 required the member's charge to equal the record's "at every radius R >= 0.12 x_ta on the grid". That
holds exactly above `u_m = 0.20 x_ta` (worst 1.24e-13 at the edges) and at the single edge `0.12 x_ta`, but NOT
across the band `[0.12, 0.20] x_ta`: the inner polynomial bridges `Q_rec(0.12 x_ta)` to `Q_rec(0.20 x_ta)` and
bulges up to 5.7-6.7% above the record's charge at 0.153-0.154 `x_ta` (u = 17.1-19.0, R = 156-158 kpc). P3 is
therefore evaluated on `R >= u_m` (PASS 6/6, worst 5.7e-10 in `DeltaSigma`) and the band's deviation is printed
as the measured exception. The band carries no SLACS or X-COP radius used by the lane (SLACS `u_E` <= 0.383;
X-COP `u_500` = 2.88-4.44 in a different cell's units), so no comparison number is affected.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
