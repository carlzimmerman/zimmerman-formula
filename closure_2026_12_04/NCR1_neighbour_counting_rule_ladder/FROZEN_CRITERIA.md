# NCR1 frozen criteria: which counted-once reading for neighbours do KiDS's isolation-ladder data follow?

- **Committed alone,** before any script of this lane and before any number it forms.
- **Asked for by the owner in this session's chat:** "keep pushing the theory forward" (2026-12-04). Under the owner's
  standing word of 11-02, search lanes are launched without asking.
- **POST HOC and not blind.** The ladder's data and A2's readings on it are public in the record (ISO1, KSY1, KSI1). KSY1
  noted that under A2 the host-free model moves the wrong way. This lane reopens FBR1 AMENDMENT A2. The owner's standing
  word of 11-04 allows a test lane to reopen frozen items, and their word of 12-03 is "i would like our theory to follow
  the data".
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Rule 6 and P9
  stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. No download. Adopts nothing.
- G11a's frozen word (FAILS / FAILS) is not changed by this lane. Any change of convention is the owner's dated decision.

## 1. The question

**What A2 did.** FBR1 AMENDMENT A2 (93731f679c) gives every excess neighbour at projected separation s < r_ta(lens) its
baryons only, as a point mass. Its premise is that the lens's reference layout, cold mass X M_b to x_ta, "is the whole
cold charge of the lens's turnaround sphere, satellites and neighbours inside it included". Every G11a reading since
(ISO1, CRL1, TAE1, KSY1, KSI1, KSI2) uses this convention.

**Why that premise can be questioned.** The harness feeds the layout the lens galaxy's own M_b, so its cold mass is X
times the lens's baryons alone. Under rule 2 ("one conserved charge", X = 5.41 units per unit of baryons) and rule 5 ("A
halo is made of the charge its region brought"), the neighbours' baryons brought X M_b,nbr of their own. A2's fix
removes that charge from the model.

**Two charge-conserving readings**, both fixed here, with no free parameter:
- **R1, own layouts:** every excess neighbour, at every s, carries its own rule-6 layout. This is KRR1's original a1
  line, verbatim: `a1 = nb_esd(NCNT[...], nb_M3list(...))`.
- **R2, the region's share:** neighbours at s < r_ta(lens) keep their baryons as point masses, as in A2. Their cold
  charge, X times their excess baryons there, joins the lens's system share. It is laid out in the lens's reference
  shape: zero inside the settled radius, then the shape that rule 6's junction uses outside it.
  - Mode 1: (C_R(x) - C_R(x_set)) / (X - C_R(x_set)) for x_set < x, capped at 1 at x_ta.
  - Mode 0: C_R(min(x, x_ta)) / X.
  - Mode 2: min(x, x_ta) / x_ta.
  - Rule 6 says: "Outside R_3 the rest of the system's share keeps the reference layout's shape."
  - The node is the bin's CENTRAL lens mass, the same node that sets r_ta.
- **R0 = A2,** the frozen convention, is graded beside them.

All three use the same excess counts, the same corners and the same harness. They differ only in the a1 term. Negative
excess counts, a deficit from the selection, enter every reading linearly with their sign. Nothing is floored or
clipped.

**Why the isolation ladder decides it.** KSY1's four nested lens sets have very different excess neighbour baryons
inside r_ta (ISO1 / FBR1: from about -5.7 to +0.6 times the lens's M_b, by set and bin). Each set's lensing profile was
re-measured from its own lenses (KSY1's staging). A counting reading that is right should track how the data change
across the sets. A reading that is wrong leaves a residual that depends on the environment.

## 2. Inputs (all on disk; nothing re-measured)

- **Harness:** ISO1's `build(nb_path, mask)` (`closure_2026_12_03/ISO1_g11a_isolation_selection/iso1_g11a.py`), exec'd
  read-only up to its `OLD_NB = os.path.join(` line, as KSY1 does. The only addition is a switch in its `nb_esd_ex`
  closure for R1 and R2.
- **Sets and counts, exactly as KSY1:**
  - W10: all 181,477 lenses, `iso1_nb_iso.npz`;
  - f20 and f30: `cfg96_isoflags.npz`, with `iso1_nb_f20.npz` and `iso1_nb_f30.npz`;
  - HF: `hostfree.npz` dmin >= 230, with `sls1_nb.npz`.
- **Data:**
  - KSY1's per-lens R-binned sums, `real_research/data/lensing_rar/ksy1_perlens_R.npz`.
  - KSY1's frozen ratio form: D_S = B21 x ESD_rec,S / ESD_rec,W10, with covariance C_B21 (x) s s^T, where
    s = sigma_jk(S) / sigma_jk(W10).
  - KSY1's additive form (its D2) is the fragility check.
- **Corner:** CENTRAL, R6cX (variant c), k = 3, as ISO1 and KSY1. Variants m and p are information, on W10 only.

## 3. Statistics

- **Level.** Per set, rule and footing: the G1M (0.50-1.10 Mpc) log A = log10 (data / model), by KRR1's grade.
- **The ladder statistic (primary).**
  - For each rule and footing, Delta_S = log A_G1M(S) - log A_G1M(W10) for S in f20, f30, HF. Each set has its own
    model under that rule.
  - The 3 x 3 covariance of (Delta_f20, Delta_f30, Delta_HF) comes from KSY1's 50-patch leave-one-out replicates, with
    the models held fixed. It uses the (n - 1) / n jackknife factor and the Hartlap factor (50 - 3 - 2) / (50 - 1).
  - chi^2_lad = Delta^T C^-1 Delta, on 3 degrees of freedom.
  - A rule **FOLLOWS THE LADDER** if p(chi^2_lad) >= 0.01. Otherwise it **MISSES THE LADDER**.
  - If a replicate's log A is undefined (A <= 0), the linear A is used in its place for that set, for every rule, and
    this is reported.
- **G11a on B21's own data (W10) under each rule.** By KRR1's logic: CENTRAL passes, PASSES; else FAVOURABLE passes,
  NOT DECIDED; else FAILS. Variants c / m / p; FRAGILE if they differ.
- **Information, not graded:**
  - the G3M (1.30-2.70 Mpc) ladder, in the additive form only (the ratio form is not defined at G3M; KSY1 D2);
  - each set's full KRR1 grade under each rule;
  - the excess neighbour M_b inside r_ta per set and bin;
  - R2's added cold mass as a fraction of the lens's own X M_b.

## 4. Words (per footing)

**Each rule:** FOLLOWS or MISSES THE LADDER (ratio form). If the additive form gives the other answer for that rule, it
is marked FRAGILE.

**Power.** It is read from the planted twins (section 5). For a charge-conserving rule R_x:
- the comparison R_x against R0 has power if, with data planted from R_x's models, R0 MISSES THE LADDER;
- if it does not, the comparison has NO POWER.

**Lane word**, in this order:
1. Neither R1-against-R0 nor R2-against-R0 has power: **NO POWER**.
2. R1 or R2 follows (only those with power), and R0 misses: **THE LADDER FOLLOWS A CHARGE-CONSERVING READING**, naming
   R1, R2 or both.
3. R0 follows, and no rule with power follows: **THE LADDER FOLLOWS A2**.
4. R0 and at least one of R1 / R2 follow: **MORE THAN ONE READING FOLLOWS** (no discrimination).
5. Nothing follows: **NO COUNTING READING FOLLOWS THE LADDER**. On the record's other evidence, that would leave
   isolation leakage (KSY1, KSI1) as the reading of the gap.

**Recommendation.** Exactly one charge-conserving reading follows on both footings, with power, and not FRAGILE: the
lane recommends to the owner that it replace A2's convention in G11a's harness, and reports G11a on W10 under it. No
recommendation in any other case. A recommendation is not an adoption.

## 5. Checks (any failure means NO VERDICT; the would-be words are printed beside it)

- **KA-R0.** On both footings, R0's builds must reproduce:
  - ISO1's W10 CENTRAL chi^2 (199.1117588282 / 195.8266541520) to 1e-9 relative;
  - KSY1's T4 Delta_G1M for f20, f30 and HF (`ksy1.json`) to 1e-9.
- **KA-R1.** R1's code with FBR1's old inputs must reproduce `fbr1_g11a.json`'s R6c CENTRAL chi^2 (546.7336303534 /
  548.9640197838) to 1e-9 relative. Those inputs are W10's mass bins with `sls1_nb.npz`, the "zero exclusion" of A2's
  own reproduction. This shows R1 is KRR1's original a1.
- **KA-R2:**
  - (a) With the inside excess forced to zero, R2's model equals R0's exactly, on every set and footing.
  - (b) R2's added cold mass at r >= r_ta equals X times the inside excess M_b to 1e-9 relative, and is 0 at
    r <= r_set.
  - (c) Second route: for every bin on W10 and both footings, the added term's ESD at the G1M radii is recomputed by an
    independent projection. It differs from the harness's `esd_at` and must agree to 1 % of the largest |ESD| in G1M.
    The independent projection integrates the 3D density along the line of sight, then forms Sigma-bar minus Sigma.
- **Null twin.** Random subsets of W10 the sizes of f20, f30 and HF (93,020, 57,265, 40,667; seed 20261204), each
  graded with W10's own model (so the models are equal across rungs). For each rule, the null ladder must give
  p(chi^2_lad) >= 0.01.
- **Planted twins (bite and power).** For each rule R_x in R0, R1 and R2:
  - The data ratio r_S = ESD_rec,S / ESD_rec,W10 is replaced by R_x's model ratio M_S / M_W10, for S in f20, f30 and
    HF.
  - Each replicate keeps its own deviation, r_S^k - r_S, added to that model ratio.
  - The planted rule must FOLLOW THE LADDER (bite). The other rules' readings on the planted data give the power used
    in section 4.
  - A planted rule that does not follow its own ladder is a failed check.

## 6. Review and compute

- **Review.** An independent Opus subagent, at medium effort, reads the script against these criteria and against
  ISO1 / KSY1. Its findings are departures, numbered D1... in `DEPARTURES.md`.
- **Compute.** One process at nice 17, BLAS threads 1. At most 12 harness builds (4 sets x 3 rules), plus W10's
  variants.
- **Outputs:**
  - `ncr1.py` -> `ncr1.out` / `ncr1.json`;
  - the log `run_ncr1.txt`, with local paths removed;
  - `RESULT.md`.
