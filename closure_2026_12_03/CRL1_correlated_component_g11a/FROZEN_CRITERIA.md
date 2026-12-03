# CRL1 FROZEN CRITERIA: does form B's own correlated matter close the KiDS gap beyond 0.5 Mpc?

Committed alone, before any script or number of this lane. The request came from the coordinating session on
2026-12-03, while the owner is away ("keep swinging"). It follows OSK1's reading (origin 994bed817a): the 1-3 Mpc KiDS
signal points to correlated mass around the lenses, not to mass in each halo's outskirts.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, nothing else. Cold dark energy is a
gravitating field component, never a particle. No new download. Adopts nothing.

**Not blind.**
- I know ISO1's grades.
- I know KRR1's two-halo term a2 (`closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py` lines 192-237). It uses an
  EH no-wiggle linear spectrum from form B's own CMB-primary fit (QX15), sigma8 0.8450 / 0.8448, with Tinker bias from
  an LCDM abundance-matching proxy and exclusion inside x_ta r_M.
- a2 was graded only in KRR1's FAVOURABLE corner, in place of the counted neighbours a1 and together with T1. It never
  sat on top of a1 in the CENTRAL corner. A search of the record found no lane that adds a1 + a2.
- KRR1's README line 56 says a2 does little at 0.5-1 Mpc.

## 1. What is added, and the double-counting rule (stated before any number)

**The harness** is ISO1's current G11a reading (`ISO1_g11a_isolation_selection/iso1_g11a.py` `build()`):
- isolated W10 lenses and the W 230 neighbour recount;
- rule 6's layout;
- FBR1 A2's counted-once fix;
- variant c, sup R6cX;
- m = 1 (no OSK1 multiplier).

KRR1's `components()` gives per bin, on the CENTRAL inputs, base, a1, a2 and host. Nothing in it is edited.

**The correlated component S**, added to the CENTRAL corner: model = base + a1 + S + c_F host, with

    S = s_P9 (1 - f_cnt) a2

- **s_P9 = (0.8271 / sigma8_EH)^2.** P9's own linear amplitude is CO2's pinned sigma8 0.8271, the value STF2 C4 carries
  for P9 on both footings. KRR1's EH spectrum has sigma8_EH 0.8450 / 0.8448 from A_s; s_P9 rescales it. The shape is
  form B's own (QX15's omega_b, omega_d, n_s, h).
- **a2's bias** is KRR1's per-bin Tinker value, used as-is. It is an LCDM-processed proxy, so it is marked PROVISIONAL.
- **f_cnt, the double-counting rule.** a2 counts all matter correlated with the lens outside r_ex = x_ta r_M,
  including the halos of the neighbours a1 already counts. So the part a1 already carries is removed by mass:
  - **Neighbour mass:** M_a1 = the mass in a1's excess neighbours whose projected separation lies in [r_ex, R_h]. Each
    neighbour carries its full mass, baryons plus its layout's cold mass to its own turnaround (KRR1's `nb_M3list`
    function evaluated at 100 Mpc). The counts NCNT, the class masses MJ x 10^dnb and the CENTRAL dnb are as KRR1's
    CENTRAL corner uses them.
  - **Two-halo mass:** M_2h = b rho_m(z) Int xi_lin dV, over the same cylinder as the counts (projected R <= R_h, line
    of sight |l| <= 230 / (1 + z) Mpc physical), with r > r_ex. xi_lin is KRR1's tabulated one, at s_P9 amplitude.
  - **The fraction:** f_cnt = min(1, max(0, M_a1 / M_2h)), one number per bin and footing.
- **Isolation is not applied to S.** a2 is the unconditioned two-halo term. Selecting isolated lenses can only lower the
  correlated matter around them, so S is generous on that count. Every reading below inherits that generosity, which
  is stated rather than modelled.

**Mass budget,** reported per bin and footing:
- the total counted around the lens out to R_h = the lens's own share M_b(1 + C(x_ta)) + M_a1 + M_S, where
  M_S = (1 - f_cnt) M_2h;
- against what the background holds = the lens's share + M_2h.

By construction the primary reading never counts more than M_2h. The upper bound U (below) overcounts by M_a1, and that
overcount is printed.

## 2. Readings and words (per footing; KRR1's grade and pass rule)

- **U, the upper bound:** f_cnt = 0, so S = s_P9 a2 on top of a1. This counts the neighbours twice and ignores
  isolation.
- **M, primary:** f_cnt as above.
- **Each reading's word:** PASSES or FAILS by KRR1's rule on the CENTRAL corner (every group within 2 sigma of A = 1,
  and p >= 0.01 with n degrees of freedom; nothing is fitted). Group log A at 0.5-1.1 and 1.3-2.7 Mpc is reported
  with sigma.
- **Information only:**
  - sigma8 at KRR1's unpinned 0.8450 / 0.8448;
  - bias x 0.8 and x 1.2;
  - the UNCORRECTED and FAVOURABLE corners with S added the same way.

**Lane word, per footing:**

| word | when |
|---|---|
| THE CORRELATED COMPONENT CLOSES G11a | M PASSES |
| G11a FAILS WITH THE CORRELATED COMPONENT | M FAILS and U PASSES |
| G11a FAILS EVEN AT THE UPPER BOUND | U FAILS. The word then holds for every overlap rule and every isolation treatment, since both only lower S. |

If any group at 0.5-2.7 Mpc reads data below the model by more than 2 sigma, the word carries "(OVERSHOOTS at <group>)".

## 3. Checks (each must pass, or the word is NO VERDICT)

- **KA-off:** S = 0 reproduces ISO1's CENTRAL chi^2 exactly (199.1117588282 / 195.8266541520, 1e-9 relative).
- **Second route for a2:** the projected two-halo ESD by a Hankel transform, Delta Sigma(R) = b rho_m Int k P(k)
  J2(k R) dk / (2 pi), with no exclusion. It must agree with KRR1's `esd_2h` at r_ex -> 1e-4 Mpc to 3 % at every R in
  0.5-2.7 Mpc, for each bin and footing.
- **Second route for M_2h:** the cylinder integral recomputed on a second grid (twice the points in each direction) must
  agree to 1 %.
- **Twin T-plant:** synthetic data = ISO1's CENTRAL model + 1.0 x (s_P9 a2), noiseless. A linear fit of the amplitude
  of s_P9 a2 on it must recover 1.0 to 1e-6, and U on the planted data must read PASSES.
- **Twin T-bite:** halving r_ex must move the 0.5-1.1 Mpc group's log A under U by more than 0.005 dex. If it does not,
  the term is reported as not reaching the data and the word reads NO VERDICT.

## 4. Conduct

- **Compute:** nice 17, at most two processes, BLAS threads 1.
- **Logs:** redacted of local paths before commit.
- **Reuse:** KRR1, ISO1 and QX15 are read-only (exec'd or imported).
- **Missing input:** if a needed input is no longer on disk, the lane stops there and says so. No download.
- **Second look:** an independent subagent (Opus) reviews the script against KRR1 before the result is written.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
