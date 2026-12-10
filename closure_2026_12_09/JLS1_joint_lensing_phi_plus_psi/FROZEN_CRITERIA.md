# JLS1 frozen criteria: one action, its phi and psi, both shears (G11a and G13a) from phi + psi with one parameter set

2026-12-09. Committed alone, before any JLS1 script or candidate number. kappa = 1/2 and 5.41 FITTED. Footings
(canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. The law is nu = 1/2 + sqrt(1/4 + 1/y). Cold dark energy
is a gravitating field component. **Adopts nothing; changes no gate word.** No network; no raw data committed.

Carl's decision (typed in chat, 2026-12-09): "Yes, do both". It approves the outside audit's next milestone: take one
candidate action, solve its two metric potentials, and predict galaxy-galaxy shear (G11a) and cluster outer shear (G13a)
from phi + psi with ONE parameter set, using each candidate's own distances.

## 0. What was read and run before this file

Read: `deepseek_push/BREAKTHROUGH_CONDITIONS_2026_12_09.md`; the MUT2 erratum and `audit_astra_2026_12_09/` (conformal
cancellation, the scalar-stress bound <= 6e-6, the KiDS pair regrade); WEB1, RAW11, RAW13, RAW13b; FBR1's
`fbr1_g11a_audit.out`; KRR1 `krr1.py` (grader, `esd_at`, `nb_esd`, `components`, `assemble`); MASTER_CHARGE `mc_g13a.py`
and `mc_g11a.py`; MUT2 `mut2_charge.py` (`yukawa_g13`, `grade_yukawa_g13`); V3W README (W3: lensing = dynamics);
PD1 `pd1.out`; FRZ1 CLOSURE_SHEET.

Run, record numbers only (no candidate evaluated): the G11a harness (EFG1 prefix as WEB1 loads it, rule 6 at P9, R6cX,
CENTRAL, a1, c_F 0.013) reproduces chi^2 319.0076962027 / 316.8995892535 (about 3 min to load, about 1 min per
footing); per group CENTRAL logA (nsig) canonical G100 +0.036 (+1.4), G200 +0.028 (+1.1), G300 +0.052 (+2.0),
**G1M +0.142 (+6.2), G3M -0.316 (-8.6)**. Rule-6 turnaround radii r_ta 0.39 / 0.58 / 0.85 / 1.24 / 1.83 Mpc at
log M_b 9.5 / 10 / 10.5 / 11 / 11.5. `mc_g13a.py --baseline` reproduces ZN4: G-OUT-M3 Z +4.408 / +4.074 (h 0.672 /
0.686), G-MID-T3 +2.170 / +2.536; M3 clusters n 109, median r_ta 7.85 Mpc.

Consequence fixed here, before any candidate: in the record's G11a grader the model is SHORT at 0.5-1.1 Mpc and TOO
HIGH at 1.3-2.7 Mpc. Any candidate that adds positive lensing mass at every radius moves G1M toward the data and G3M
away from it. Only a profile that adds at 0.5-1.1 Mpc and removes at 1.3-2.7 Mpc can pass that grader.

## 1. Formalism (one for every candidate)

Static weak field, ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2. Each body's two potentials are written as equivalent
enclosed masses, M_phi(r) = r^2 Phi'(r) / G and M_psi(r) = r^2 Psi'(r) / G. Form B without slip (G5) has
M_phi = M_psi = M3 (the record's lensing mass: rule-6 layout for galaxies, S1 = 6.41 x baryons for clusters).

- **Dynamics** (rotation curves, binaries, Pal 4, the Solar System) read M_phi.
- **Light** reads the null potential: M_L = (M_phi + M_psi) / 2. **Every shear in this lane is computed from M_L and
  nothing else** (the MUT2 erratum's rule).
- A candidate is a pair (Delta M_phi, Delta M_psi) per body, solved from its action in the quasi-static, linearized
  limit (valid while |Phi|, |Psi| << 1 and the perturbation is linear in the source; at 0.03-3 Mpc around galaxies
  and clusters |Phi| <= 1e-5). The record's law and rule 6 are kept untouched; the candidate adds on top.
- **Distances.** Each row uses the record's own distances for its cosmology: G11a the harness's (KRR1, z per bin);
  G13a ZN4's per-cluster D_M(z, h) at h 0.672 / 0.686. No candidate here changes the background expansion H(z)
  (stated per candidate below; if one did, its distances would be recomputed and the row regraded on them).

## 2. Candidates and their actions

(a) **Form B as is (control).** S = the record's action. Delta M_phi = Delta M_psi = 0.

(b) **MUT1's best member (11/4/2/0).** Form B plus the field-switched body screen. The screen acts on the law inside a
body-keyed edge at about 0.06 pc and a step at tens of pc. At 0.03-3 Mpc around galaxies and clusters its potentials
equal form B's, so Delta M_phi = Delta M_psi = 0. Checked against MUT1's own card values for G11a and G13a where
they are on disk; if MUT1's card differs from the record on either row, its number is printed and used.

(c) **Disformal coupling.** Matter and light couple to g~_mn = g_mn + B(chi) d_m chi d_n chi / M^4 (or to the khronon,
g~_mn = g_mn + B u_m u_n). Gravitational waves travel on g_mn.
- In the static limit only g~_00 is shifted, so Delta M_phi = D x K(r) and Delta M_psi = 0. Light gets half,
  Delta M_L = D K / 2; dynamics get all of it.
- K is the kernel family of (d), so the same shapes serve both.
- Hard bound from GW170817's Shapiro test: -2.6e-7 <= gamma_GW - gamma_EM <= 1.2e-6 (LIGO-Virgo, Fermi, INTEGRAL
  2017, ApJL 848, L13; through the Milky Way's potential beyond 100 kpc). Photons see the boost and gravitational waves
  do not, so 2 Delta M_L / M <= 2.6e-7 averaged over the kernel at 0.1-1 Mpc. That fixes D_max.
- The cosmological branch (chi-dot != 0) shifts c_gamma / c_GW by B chi-dot^2, bounded at 1e-15 (G4's line).
- The lensing word is graded at D_max. The amplitude that would be needed is printed as information.

(d) **Gravitational slip.**
- (d1) **The khronon / aether sector's own slip.** The record computes form B's slip as <= 5.9e-15 (V3W, G5). A
  generalized aether coupling's slip is bounded by its couplings: c_13 (beta) <= 1e-15 from c_T (G4); alpha1, alpha2 from
  G9. Taken generously, |eta - 1| <= 1e-4. Graded at a slip of 1e-4 with the (d2) kernel shapes.
- (d2) **Slip envelope (phenomenological, quasi-static).** Psi = Phi + eps (Phi_N - Phi_Yuk). Phi_Yuk is the Yukawa
  potential of range r_s sourced by the same mass, so in Fourier space Psi / Phi = 1 + eps m^2 / (k^2 + m^2), m = 1 / r_s.
  Then Delta M_phi = 0, Delta M_psi = 2 eps A_rs[M], Delta M_L = eps A_rs[M], where A_rs is the anti-Yukawa
  transform of the body's mass profile. It is computed exactly for spherical shells:
  - Delta M_L(r) = eps [ M(r) - sum_s dm_s K(r, s) ];
  - K = sinh(ms)/(ms) (1 + mr) e^{-mr} for s < r;
  - K = -e^{-ms} (mr cosh(mr) - sinh(mr)) / (ms) for s > r.

  This is an effective quasi-static functional, not a covariant action. G0a, G4, G8 and G9 read **NOT GRADED** for
  (d2), and the card says so.
  - Parameters: eps in [0, 1]; r_s in {0.03, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3} Mpc. One universal range,
    not keyed to the object.
  - Dynamics untouched, so G10a, G1, G2 and Pal 4 are unchanged identically (Delta M_phi = 0).

(e) **Real extra lensing mass-energy in the cold sector outside galaxies.**
- (e1) **The charge's own pressure / stress.** A static component with p = w rho, w < 0, in hydrostatic balance has
  rho proportional to exp(-(1 + w) Phi / (w c^2)). With |Phi| / c^2 <= 1e-5 it is uniform to 1e-5, and a uniform
  sheet has Delta Sigma = 0. Graded numerically as a uniform-density Delta M (Delta Sigma must be 0 to 1e-6 of the
  record's model at every graded radius). The scalar's own gradient stress is the audit's bound, <= 6e-6 relative.
- (e2) **Cold redistribution (w = 0, the record's cold component, moved, not created).** Around every body (lens,
  neighbour, host and cluster) a lobe of extra cold mass is placed at uniform density in [x1, x2] and the same mass is
  removed at uniform density in [x2, xc]. Lobe mass = A x 5.41 x M_b. Delta M_phi = Delta M_psi = Delta M (real mass,
  no slip). Two keys, each one universal parameter set:
  - key T: x = r / r_ta, each object's own rule-6 turnaround radius (galaxies: the harness's rule-6 table; clusters:
    `baryons_record`'s r_ta per h). M_b is the baryons inside r_ta.
    - x1 in {0.05, 0.1, 0.2, 0.3, 0.5};
    - x2 in {0.3, 0.5, 0.75, 1.0, 1.5} with x2 > x1;
    - xc / x2 in {1.5, 2, 3}.
  - key L: x = r in Mpc.
    - x1 in {0.2, 0.5, 1.0};
    - x2 in {0.75, 1.0, 1.5, 2.0, 3.0} with x2 > x1;
    - xc - x2 in {1, 2} Mpc.
  - **Feasibility (hard):** the deficit never exceeds the cold density available, so the cold density stays >= 0. That
    gives A <= A_max(shape), the minimum over the four G11a bins' lens-mass histograms (CENTRAL shifts) and the 109
    clusters on each h.
    - Galaxies: available = the rule-6 layout's cold density inside r_ta and the mean cold density 5.41 rho_b(z)
      beyond.
    - Clusters: S1's cold density (5.41 x baryons) plus the mean cold density.
    - Neighbours are left out of the feasibility minimum (stated).
  - **Rule 6:** a shape with xc <= 1 (key T) keeps each region's budget (5.41 x its baryons inside r_ta), so it is
    rule-6 consistent. xc > 1 draws cold mass from beyond r_ta into the region, so it EXCEEDS rule 6's budget, and the
    card prints "rule 6 broken by +A x (lobe share inside r_ta)". Rule 5 (the cosmic share) holds by construction:
    the net is 0 per object.
  - This is a statement about the cold component's layout (its state), not a new term in the action. Its words carry
    that label.

(f) **Combined.** (d2) + (e2): Delta M_L = eps A_rs[M] + A Delta M_e2, Delta M_phi = A Delta M_e2. One (r_s, eps,
e2 shape, A) per footing, used on both samples.

## 3. How the rows are computed

- **G11a (deciding: the record's grader).**
  - The harness's `M3_formB` is patched to return the candidate's M_L, i.e. rule 6's M3 + Delta M_L, for every body
    the harness builds (lens stack, neighbours outside r_ta, host). The harness's own `components` and
    `assemble(a="a1", cF=0.013)` are used, and the record's `grade` (KRR1).
  - The row passes if every group has |A - 1| <= 2 sigma and p >= 0.01.
  - The ESD is linear in Delta M, so each shape's unit response is computed once per footing and the amplitude is
    scanned (checked by the linearity control).
- **G11a (information): the auditor's pair-weighted regrade** (RAW11 D8 reweighted, K1000, pair-weighted, per footing).
  Its model is not on disk, so the candidate's change is transferred group by group:
  - f_g = (m C^-1 Delta m) / (m C^-1 m) on the record's CENTRAL model m and the B21 covariance C, restricted to
    group g;
  - A_g -> A_g / (1 + f_g), sigma_g -> sigma_g / (1 + f_g);
  - every group |A - 1| <= 2 sigma reads PASSES (information). chi^2 is not recomputed.
- **G13a (deciding: ZN4's cell G-OUT-M3, line |Z| <= 2).**
  - Each M3 cluster's Delta M_L (kg on `mc_g13a.RG`) goes through `mc_g13a.dsig_M` with its own offset, z and h.
  - Banded as `yukawa_g13`: R = 1 + dU / base on bins 6-7, Z = (meas - pred R) / s.
  - G-MID-T3 is printed beside it; it does not decide the row, as on record.
  - Footings: canonical <-> h 0.672, alt <-> h 0.686 (the CLOSURE_SHEET's order, +4.41 / +4.07).
- **Side rows at each candidate's best point:**
  - **G10a (PD1 faithful grade).** If Delta M_phi = 0 inside every SPARC galaxy's R_last, the grade is unchanged
    identically (rms 0.0563 / 0.0558, line 0.0660). This is checked by max |Delta M_phi(r <= 100 kpc)| / M3 per
    lens-mass node and, for (e2), x1 r_ta(M_b) > 100 kpc at the smallest SPARC-like mass (log M_b 8). Otherwise PD1's
    `sparc()` is rerun with the patched mass, or the row reads NOT GRADED with the reason.
  - **G1 / G3 (Cassini, PPN).** The Sun's Delta M_phi / M and Delta M_L / M at 1-30 AU. Must stay below
    gamma - 1 <= 2.3e-5 and the record's G1 line (Delta Q2 well below 5.2e-27 s^-2).
  - **G5 (slip).** The theory slip s = Delta M_L / M_phi - 1 averaged over 30-310 kpc for a log M_b 10.7 lens, against
    W3's data lines: D1 KiDS isolated A = 1.129 +- 0.206 / 1.035 +- 0.187 and D2 GH1 0.974 +- 0.248 / 0.890 +- 0.227.
    It PASSES if |A / (1 + s) - 1| <= 2 sigma on D1 and D2.
  - **G14 (CMB) and growth.**
    - The primary-CMB likelihood is unchanged by every candidate here (none changes the early universe or the cosmic
      share).
    - The CMB-lensing line is the record's: Planck lensing 0.993 +- 0.024 of form B's prediction. A candidate that
      multiplies the linear-scale lensing potential by (1 + eps_lin) at k = 0.05 / Mpc (for (d2),
      eps m^2 / (k^2 + m^2)) reads G14 FAILS if |0.993 - (1 + eps_lin)| > 2 x 0.024.
    - Growth (KiDS-Legacy's preferred sigma8 0.788 +- 0.012 against form B's 0.812) is printed as information.
  - **G7.** Unchanged (no particle dark matter is added; (c) and (d2) add a field with no relic density).
  - **G2, Pal 4 (G6), G16.** Unchanged identically when Delta M_phi = 0 on the Milky Way inside 100 kpc. Otherwise
    the shift at 0.06 pc and 100 kpc is printed.
  - **G4, G8, G9, G0a.** (c): G4 as its bound above. (d2): NOT GRADED (no covariant action). (e2): unchanged (no new
    term).

## 4. Search and "best point"

- **Per footing.** Over each candidate's allowed region (hard bounds only: (c) D <= D_max, (d1) slip <= 1e-4, (e2)
  A <= A_max), rank parameter points:
  1. by the number of the two deciding rows passing (2 > 1 > 0);
  2. then by the larger of the two row distances, d11 = max over groups |nsig| / 2 and d13 = |Z_out| / 2.
- The best point is reported with its full side-row card.
- Also reported: the best point that keeps every passing row passing, and whether one parameter set works on both
  footings.
- Amplitude grids:
  - eps in steps of 0.005 on [0, 1];
  - A in 200 steps on [0, A_max] (and on [0, 3] if A_max > 3).

## 5. Words (per candidate, per footing)

- **CLOSES G11a AND G13a**: both deciding rows pass at one parameter set.
- **CLOSES ONE**: exactly one passes (named).
- **MOVES**: neither passes, but some G11a group's logA moves >= 0.02 dex (KRR1's MU1 line) or G13a's Z_out moves
  >= 0.2. The direction is stated (toward or away from the data).
- **DOES NOT MOVE**: neither.
- A word reached by breaking a passing row is printed as "<word>, BREAKS <row>". The card counts that row as FAILS.
- **Card:** 17 rows on the base the candidate stands on. (a), (c)-(f) on form B: 10/5/2. (c)-(f) are also shown on
  MUT1's member (11/4/2), since none of them touches G2's rows (checked).
- Any failed control makes every word of the affected row NOT EVALUABLE.

## 6. Controls

- **K0:** zero perturbation reproduces the record: G11a chi^2 319.0076962027 / 316.8995892535 (rel <= 1e-9); G13a
  Z_out +4.408133798720584 / +4.073680705868256 (|dZ| <= 1e-9).
- **K1 (the auditor's cancellation):** MUT2's best chameleon (beta 1.2247, m 0.4 / Mpc, unscreened, its point-shell
  Yukawa kernel verbatim) entered as a conformal pair, Delta M_phi = +Y and Delta M_psi = -Y.
  - Must give Delta M_L = 0 exactly and reproduce K0's Z to <= 1e-12.
  - The same Y read as dynamics (phi only) must reproduce the audit's +0.5205 / +0.3811 to <= 1e-3. That proves this
    lane's G13a path is MUT2's.
- **K2 (planted lensing mass):**
  - (i) Planted (d2) slip eps_true 0.2, r_s 0.5 Mpc. Synthetic data = record model + response on both rows. The fitted
    eps (GLS over the G11a graded points; Z = 0 on G13a) must recover 0.2 within 1e-3.
  - (ii) A point mass of 1e11 M_sun added at every lens centre. The base stack's ESD change must equal
    sum_w M / (pi R^2) / 1e12 within 1 % at 0.1-2.7 Mpc.
- **K3 (e1 uniform):** a uniform-density Delta M must give |Delta ESD| <= 1e-6 of the record model at every graded
  radius.
- **Linearity:** the response at amplitude 2 equals 2 x the unit response (rel <= 1e-9), on one (d2) and one (e2)
  shape.
- **MUTATE:** the lensing combination mutated to phi only (M_L := M_phi) on K1 must move Z_out by >= 1 (the test can
  see the cancellation). Lean mutant: one tally entry flipped, so exit 1.
- **Lean:** the word arithmetic and the card tallies, certified (main exit 0, mutant exit 1). It certifies bookkeeping
  only.

## 7. By-hand guess (written before any number)

- (a) and (b) reproduce the record: G11a FAILS, G13a FAILS.
- (c) DOES NOT MOVE at D_max. The needed amplitude is excluded by GW170817's Shapiro test by about six orders of
  magnitude (the known "dark matter emulator" failure).
- (d1) DOES NOT MOVE.
- (d2) closes G13a at eps about 0.3 (r_s about 0.3 Mpc), but cannot pass the record's G11a grader: G1M rises by about
  0.08 dex, still outside, and G3M goes further out. MOVES on G11a. It would pass both in the auditor's regrade
  (information). It BREAKS G14's CMB-lensing line (0.993 against 1.3) by about 12 sigma.
- (e1) DOES NOT MOVE.
- (e2) can close G13a alone inside feasibility. It cannot remove the 0.32 dex G3M excess, because the deficit is capped
  by the mean cold density. So CLOSES ONE (G13a), and only with xc > 1 (rule 6 broken).
- (f) no better than (e2) on the record grader.

So the guess is: no candidate closes G11a AND G13a on the record's graders, and the best is CLOSES ONE (G13a).

## 8. Compute and hygiene

- Background driver, nice 15, preemptible: one JSON per (shape, footing); SIGTERM saves and exits; resume skips done
  work.
- Threads capped.
- Disk watchdog keyed only on free disk: it pauses workers (SIGSTOP) below 15 GB free and RESUMES them (SIGCONT) above
  17 GB. It never keys on swap. It logs every pause and resume.
- No raw data committed. No home paths, user names or mail addresses. Explicit-path commits; replay push onto
  origin/main; history never rewritten.
