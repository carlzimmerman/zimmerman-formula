# TAE1 FROZEN CRITERIA: is the hard edge at turnaround what keeps KiDS G11a short beyond 0.5 Mpc?

Committed alone, before any script or number of this lane. The owner typed "test the hard edge at turnaround next" in
this session's chat on 2026-12-03, after CRL1 (origin 512073be37) named the edge as an untested lever.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, nothing else. Cold dark energy is a
gravitating field component, never a particle. No new download. Adopts nothing.

**Not blind.**
- I know ISO1's and CRL1's grades. CRL1's twin found that halving the two-halo exclusion radius moves 0.5-1.1 Mpc by
  only 0.009 dex.
- So I expect a soft edge to move G1M and G3M by a few hundredths of a dex at most. That expectation is written here so
  the result can be read against it.

## 1. Where the edge sits (read from the code)

On ISO1's G11a harness (`ISO1_g11a_isolation_selection/iso1_g11a.py` `build()`; isolated W10 lenses, W 230 recount,
rule 6's layout, variant c, counted-once fix), the edge at turnaround enters in three places:

1. **The lens's own layout stops at r_ta.**
   - `rgk1_layout_eval.M3`: C_R(x) = X m_nfw(min(x, x_ta) / x_s) / m_t, so the cold density is zero for x > x_ta.
   - Every lens node used here is mode 1, where the cold mass outside x_set is C_in + t [C_R(x) - C_R(x_set)].
   - The record says X M_b is the whole turnaround halo's cold charge (FBR1 A2, SRH1 line 4).
2. **The correlated term starts at r_ta.** CRL1's S = s_P9 (1 - f_cnt) a2 is zero inside r_ex. KRR1 sets
   r_ex = x_ta r_M from the RRG1 rows, at the bin's median mass.
3. **Neighbours inside r_ta carry baryons only** (the counted-once fix in a1).

Items 1 and 2 are the hard edge this lane tests. Item 3 is left as ISO1 has it in every reading.

## 2. Densities (physical, per lens, at the bin's z)

- **rho_own(r):** the density of the lens's rule 6 layout as the harness uses it, M_b (1 + E.M3(p, r / r_M)). Zero
  beyond r_ta = x_ta r_M of that lens's own node.
- **rho_own,c(r): the layout continued past r_ta by its own reference shape.** It is the same E.M3 with the min(x, x_ta)
  removed: x_ta is set to a value far beyond the grid in a copy of the node, keeping m_t and CRs.
  - Mode 1 gives an NFW tail, falling as r^-3 far out.
  - For r <= r_ta it equals rho_own exactly.
- **rho_2h(r) = s_P9 (1 - f_cnt) b rho_m(z) xi_lin(r (1 + z)):**
  - CRL1's correlated term, as a 3D density;
  - KRR1's tabulated xi_lin at P9's pinned amplitude, s_P9 = (0.8271 / sigma8_EH)^2;
  - KRR1's Tinker bias per bin (PROVISIONAL);
  - f_cnt per bin and footing taken from CRL1's `crl1.json` (0 / 0 / 0.020 / 0.059).

## 3. Readings (per footing, CENTRAL corner, KRR1's grade and pass rule)

Each reading replaces the lens's own base by the stack, over the bin's (M_gal, type) histogram as `lens_stack` does, of
the ESD of rho_reading(r). The model is base_reading + a1 + c_F host, with a1 and the host term unchanged.

| reading | rho_reading(r) | role |
|---|---|---|
| **H** | CRL1's reading M, as recorded: ISO1 base + a1 + S_M + c_F host, with KRR1's per-bin r_ex | reproduction |
| **E(lambda)** | rho_own,c(r) for r <= lambda r_ta, plus rho_2h(r) for r > lambda r_ta, with r_ta per lens. lambda in {0.5, 0.75, 1, 1.5, 2, 3, 5} | the hard edge moved (information). E(1) is H on the density route, with each lens's own r_ta |
| **SOFT** (primary) | max(rho_own,c(r), rho_2h(r)) at every r | no edge anywhere: the lens's own matter holds where it is denser, the correlated matter where that is denser (Hayashi & White 2008, MNRAS 388, 2). No free parameter |
| **SUM** (ceiling) | rho_own,c(r) + rho_2h(r) at every r | every edge removed and both summed. This counts the matter twice. Because Delta Sigma is not monotone in density, it is a generous reading, not a strict bound |

**Mass budget,** per bin at the bin's CENTRAL median mass, for SOFT, SUM and each E(lambda):
- **beyond r_ta:** the mass the reading adds over the lens's own truncated layout, inside CRL1's cylinder (R <= R_h,
  |l| <= 230 / (1 + z) Mpc, r > r_ta). It is printed against the linear two-halo mass in the same region, M_2h,lin.
- **inside r_ta:** the mass added or removed, printed against the lens's own share M_b (1 + C(x_ta)).

## 4. Words (per footing)

| word | when |
|---|---|
| THE HARD EDGE WAS THE GAP: G11a PASSES WITH A SOFT EDGE | SOFT PASSES |
| A SOFT EDGE IS NOT ENOUGH | SOFT FAILS, and SUM or some E(lambda) PASSES. The passing readings are named with their budget |
| G11a FAILS WITH ANY EDGE | SOFT, SUM and every E(lambda) FAIL |

Annotations:
- "(ABOVE THE LINEAR CORRELATED MASS by X %)" is added when a passing reading adds more than M_2h,lin beyond r_ta in any
  bin.
- "(OVERSHOOTS at <group>)" is added if a passing reading puts any group at 0.5-2.7 Mpc more than 2 sigma above the data.
- The shift of SOFT from E(1) at G1M and G3M is always reported. If it is below 0.005 dex in both groups, the result
  adds: "the edge does not reach the data".

Information only:
- SOFT and SUM in the favourable-like corner as CRL1 has it ("top", c_F 0.024).
- SOFT with the bias x 0.8 and x 1.2.

## 5. Checks (each must pass, or every word reads NO VERDICT)

1. **KA-H:** CRL1's route reproduces CRL1's reading M chi^2 exactly (1e-9 relative), on both footings.
2. **KA-off:** the density route with the added density set to zero reproduces ISO1's CENTRAL chi^2 exactly
   (199.1117588282 / 195.8266541520, 1e-9 relative).
3. **Continuation identity:** M_own,c = M_own for every r <= r_ta, at every lens node used, to 1e-12 relative.
4. **Second route for the correlated piece:** the density route's ESD of rho_2h with KRR1's per-bin r_ex must agree with
   KRR1's `esd_2h` to 3 % at every R in 0.5-2.7 Mpc, for each bin and footing.
5. **Known answer for the continued shape:** the density route's ESD of an untruncated NFW (the reference shape with no
   edge, no baryons) must agree with Wright & Brainerd's closed form (KRR1's `wb`) to 1 % at 0.1-2.7 Mpc.
6. **Twin T-bite:** E(3) must move G3M from E(1) by more than 0.005 dex on each footing. Otherwise the edge machinery does
   not reach the data, and the word is NO VERDICT.
7. **Twin T-plant, noisy:** synthetic data = the SOFT model plus one draw from the covariance (seed 20261203). The
   amplitude of (SOFT - E(1)), fitted on it, must come back within 3 sigma of 1, and sigma is reported.

## 6. Conduct

- **Compute:** nice 17, at most two processes, BLAS threads 1.
- **Logs:** redacted of local paths before commit.
- **Reuse:** ISO1, CRL1, KRR1 and RGK1 are read-only (exec'd or imported).
- **Missing input:** if a needed input is gone, the lane stops and says so. No download.
- **Second look:** an independent subagent (Opus) reviews the script against ISO1, CRL1 and KRR1 before the result is
  written. Every departure goes in DEPARTURES.md.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
