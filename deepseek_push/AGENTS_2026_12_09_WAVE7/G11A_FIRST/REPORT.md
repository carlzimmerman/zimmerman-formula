# G11A_FIRST — the 0.5–1.1 Mpc KiDS lensing from the charge profile and the self-gravity band-pass

2026-12-09. Lane G11A_FIRST of WAVE7. **Adopts nothing; changes no gate word; no network.**
kappa = 1/2 and 5.41 are FITTED; footings canonical (a0 = 9.3603e-11 m s^-2) and alt (1.1312e-10) are
never pooled. The parent re-runs `g11a_first.py` and recompiles `G11A.lean`.

**Lane word: G11a stays FAILS.** The full charge sector of form B — the modulus's own halo continued to
its charge cap, plus the two-halo charge integral, both normalised by 5.41 per baryon with no free
factor — closes 54–78 % of the 0.5–1.1 Mpc shortfall (63 % on the deciding canonical footing).
On the record's deciding footing it leaves **+0.052 dex (+2.49 sigma)** where the line is 2 sigma; on alt it reaches **+0.030 (+1.48 sigma)**. The
one profile that would close the group is the point-charge ceiling, and the same profile puts the
0.08–0.45 Mpc groups at −0.93 dex (**−119 sigma**) with chi^2 17,832/48: excluded. The row also fails
independently at 1.3–2.7 Mpc and on the overall chi^2 (214.6/48, p 6e-23; the pass line is
chi^2 <= 73.7/48). This is a lane word, not a gate word.

## 1. What was computed

The committed chain, read-only, from the files it lives in:

- **Grader.** KRR1's harness as ISO1 executes it: B21's Fig-3 isolated-lens stack, 4 mass bins x 15 radii,
  the 48 graded points (0.08–2.7 Mpc) and KRR1's covariance; rule 6's layout (RGK1's `rgk1_layout.npz`,
  mode 1, X = 59.486 canonical / 59.503 alt); FBR1 A2's counted-once neighbour fix; CENTRAL corrections.
- **Two baselines, both reproduced exactly.**
  - **B1 = FBR1 A2's neighbour counts** (`sls1_nb.npz`): the CLOSURE_SHEET's deciding numbers.
    canonical chi^2 **319.007696**, 0.5–1.1 Mpc **+0.142 dex (+6.16 sigma)**, 1.3–2.7 Mpc −0.316
    (−8.59 sigma); alt 316.899589 / +0.139 (+6.04) / −0.317 (−8.64). Reproduced to 0 / 5.3e-14.
  - **B2 = ISO1's isolation-conditioned counts** (`iso1_nb_iso.npz`): canonical chi^2 **199.111759**,
    0.5–1.1 **+0.185 (+7.47)**, 1.3–2.7 **+0.273 (+6.38)**; alt 195.826654 / +0.181 (+7.36) / +0.272
    (+6.37). Reproduced to 0 / 3.0e-14. These are the numbers the ledger quotes beside **LCDM 8954**.
- **Data.** `real_research/data/lensing_rar/brouwer2021_rar/Fig-3_*` (the committed B21 files), not
  copied. The 0.5–1.1 Mpc data are 1.92 / 2.06 / 1.28 (bin 1) to 6.12 / 3.96 / 3.15 (bin 4) Msun/pc^2.

Profiles computed per lens-mass bin, per footing (all normalised by the committed charge share X M_b,
with X = 11 x 5.41; no new fitted constant):

| id | what it is | source |
|---|---|---|
| **P0 layout** | rule 6's adopted layout: law's halo inside R_3, NFW reference to r_ta, X M_b at r_ta | RGK1 / FRZ1 |
| **P1 law** | the modulus's own halo `min(M_ph(r/r_M), X)`, continued past R_3 to its charge cap (r_cap = r_M sqrt(X(X+1)) ~ 0.30 Mpc for bin 1) and constant beyond | rule 4/6, XJ1's `M_ph` |
| **P2 point** | the absolute ceiling: all of M_b(1+X) at r = 0 | the budget bound, not a physical profile |
| **P3 bp** | P0 weighted radially by `S(q)`, q = g_self/g_ext, and its charge-conserving renormalisation | WAVE7 band-pass, q1 0.16, q2 4, n 8 |
| **P4 +2h** | P0 or P1 plus the two-halo charge integral, (5.41/6.41) x KRR1's `esd_2h` with **no exclusion hole and no free fraction** | rule 2/5, KRR1's spectrum |

P4 is deliberately not CRL1's multiplier: CRL1 scanned a multiple of `s_P9 (1-f_cnt) a2`; here the
factor is the charge fraction 5.41/6.41 = 0.844, fixed by the CMB-fitted share, and the exclusion hole
that made CRL1's two-halo term negative at 0.5–1.1 Mpc is removed (the charge outside r_ta is the
cosmic charge, not a neighbour to be counted once).

**Checks.** KA1–KA5 of KRR1 pass on the built harness. Both baselines reproduce their committed chi^2
exactly. The Lean gate passes: `G11A.lean` exits 0, every theorem depends only on
`{propext, Classical.choice, Quot.sound}`; `G11A_MUTATE.lean` (the bin-1 ceiling flipped) exits 1.

## 2. The charge profile and its ceiling

Rule 2/5: the universe carries 5.41 units of charge per baryon; a halo is made of the charge its region
brought. The region is the turnaround sphere, whose baryons are 11 M_b (the mean overdensity ~11 rho_m
of RGK1), so Q = X M_b = 59.486 M_b (canonical). The profile integral is the projected one:

    DeltaSigma_Q(R) = (2/R^2) int_0^R R' Sigma_Q(R') dR' - Sigma_Q(R),
    Sigma_Q(R) = int rho_Q(sqrt(R^2 + l^2)) dl,   int_0^{r_ta} 4 pi r^2 rho_Q dr = Q.

No profile with total charge Q can exceed `DeltaSigma(R) <= M2(R)/(pi R^2) <= Q/(pi R^2)` for
non-negative surface density. `G11A.lean` certifies this (`esd_ceiling`, `esd_ceiling_charge`) and the
numeric instances. The table is **per median lens**; the Fig-3 stack weights the bins' mass functions,
so its own point-profile ceilings are 2–11 % higher (last column). Numbers at R = 0.762 Mpc:

| bin | M_b (Msun) | Q = X M_b | ceiling Q/(pi R^2), median lens | stacked ceiling | data | data − 2 sigma | verdict |
|---|---|---|---|---|---|---|
| 1 | 1.673e10 | 9.951e11 | **0.546** | 0.605 | 2.061 | 1.343 | ceiling below the 2 sigma floor (the Lean instance uses the rounded 1.335) |
| 2 | 5.380e10 | 3.200e12 | **1.760** | 1.822 | 2.847 | 1.879 | ceiling just below the 2 sigma floor |
| 3 | 9.177e10 | 5.459e12 | **2.995** | 3.116 | 3.509 | 2.475 | not excluded by the ceiling |
| 4 | 1.448e11 | 8.613e12 | **4.725** | 4.832 | 3.956 | 2.916 | not excluded by the ceiling |

The same statement in charge units: the data at 0.762 Mpc require `M_req/(X M_b)` = **3.78 / 1.63 /
1.17 / 0.84** in bins 1–4, while rule 6's layout already encloses **1.02 / 0.90 / 0.82 / 0.76** of the
budget. Bin 1 needs 3.8 times the charge its region can bring (3.4 times the stacked ceiling); bins 1–2
need more than the whole budget.
A profile cannot supply what the budget does not hold (Lean: `no_profile_reaches_bin1`).

## 3. The band-pass at the KiDS radii

`q(R) = g_self(R)/g_ext`, `g_self = G M_encl(<R)/R^2`, `g_ext` = 0.01–0.02 a0 (the record's field-galaxy
value). Two conventions, both reported because the choice is not fixed in the record:

| bin | q_total (baryons + charge) at 0.561 / 0.762 / 1.036 Mpc | S(q) | q_baryon only | S(q) |
|---|---|---|---|---|
| 1 | 0.293 / 0.173 / 0.093 | 0.992 / 0.649 / 0.013 | 0.0053 / 0.0029 / 0.0015 | 0 / 0 / 0 |
| 2 | 0.787 / 0.493 / 0.301 | 1.000 / 1.000 / 0.994 | 0.0170 / 0.0092 / 0.0050 | 0 / 0 / 0 |
| 3 | 1.204 / 0.766 / 0.479 | 1.000 / 1.000 / 1.000 | 0.0290 / 0.0157 / 0.0085 | 0 / 0 / 0 |
| 4 | 1.725 / 1.113 / 0.704 | 0.999 / 1.000 / 1.000 | 0.0457 / 0.0247 / 0.0134 | 0 / 0 / 0 |

So the band-pass is **open across 0.5–1.1 Mpc** if `g_self` counts the charge (`S ~ 1` for all bins but
bin 1 at 1.036 Mpc, where S = 0.013), and **closed everywhere** if `g_self` counts baryons only
(q = 0.003–0.046 << q1 = 0.16). It cannot add mass in the open case — the layout is already the charge
— and in the closed case it removes the charge and the row fails harder. The Lean lemma
`bp_ge_quarter` records the one thing the window guarantees: inside [q1, q2] the coupling is at least
1/4, so the band-pass cannot be the missing factor.

Applied as a radial weight (P3), the band-pass moves charge *out of* the inner region (where q > q2 at
0.03–0.1 Mpc) into the window, and the inner KiDS groups explode: chi^2 891–1,324, G100 +0.70 to +0.81
(13–14 sigma), G1M +0.19 to +0.30 (8–11 sigma). No (q1, q2, g_ext) in the scanned grid
(q1 0.12/0.16, q2 1.5/2/4, g_ext 0.01/0.02 a0) closes 0.5–1.1; the best G1M in the grid is +0.191
(+7.9 sigma) and the chi^2 is 713–1,326. **The band-pass is a diagnostic here, not a resolution**
(WAVE7 addendum item 1), and in this direction it is excluded by the data.

## 4. The numbers

### 4.1 0.5–1.1 Mpc, log10(data/model), sigma in brackets

| model | B1 canonical | B1 alt | B2 canonical | B2 alt |
|---|---|---|---|---|
| P0 layout | +0.142 (6.16) | +0.139 (6.04) | +0.185 (7.47) | +0.181 (7.36) |
| P1 law | +0.098 (4.49) | +0.073 (3.42) | +0.131 (5.61) | +0.099 (4.36) |
| P0 + 2h | +0.092 (4.22) | +0.089 (4.10) | +0.134 (5.77) | +0.131 (5.67) |
| **P1 + 2h** | **+0.052 (2.49)** | **+0.030 (1.48)** | **+0.085 (3.85)** | **+0.058 (2.68)** |
| P2 point (ceiling) | −0.023 (−1.16) | −0.023 (−1.18) | −0.016 (−0.77) | −0.016 (−0.78) |
| P3 bp weight | +0.303 (10.78) | +0.280 (10.31) | +0.430 (13.90) | +0.386 (12.99) |
| P3 bp renormalised | +0.219 (8.69) | +0.203 (8.20) | +0.302 (11.03) | +0.276 (10.32) |

The full charge sector (P1 + 2h) raises the 0.5–1.1 model by 23–33 % against the 38–53 % the data need:
it closes 54–78 % of the deficit (63 % on the deciding canonical footing). The deciding baseline is
left at 2.5 sigma (canonical), 1.5 sigma (alt). KLG1's F1-additive variant reads +0.085 dex (2.4 sigma), and the same model would close *that*
variant; the record's G11a deciding number is +0.142, and that is the one graded here.

### 4.2 chi^2 / 48, and the row

| model | B1 canonical | B2 canonical | p (B1 / B2) |
|---|---|---|---|
| P0 layout | 319.01 | 199.11 | 1e-41 / 3e-20 |
| P1 law | 315.95 | 192.72 | 4e-41 / 3e-19 |
| P0 + 2h | 212.18 | 114.34 | 2e-22 / 2e-07 |
| **P1 + 2h** | **214.60** | **113.42** | **6e-23 / 3e-07** |
| P2 point | 17,831.65 | 17,714.98 | 0 / 0 |
| **LCDM (record)** | — | **8954** | — |
| pass line (p >= 0.01, 48 dof) | 73.68 | 73.68 | 1e-02 |

The charge sector improves form B's chi^2 from 199 to 113 on B2 (and 319 to 215 on B1), a factor 1.8,
while LCDM sits at 8954. It does not reach the pass line: the row fails on chi^2 and on the groups at
1.3–2.7 Mpc (B1 −0.213, −7.3 sigma; B2 +0.062, +1.9 sigma) and 0.15–0.45 Mpc (G200/G300 ~ +0.08,
2.8–2.9 sigma on both). The formal PRX1 line needs every group within 2 sigma **and** p >= 0.01.

### 4.3 The profile and the two-halo integral at the measurement radii (canonical, Msun/pc^2)

| bin | radius | data | P0 layout | P1 law | P2 point | two-halo charge | P1+2h |
|---|---|---|---|---|---|---|---|
| 1 | 0.561 | 1.920 | 0.919 | 1.118 | 1.118 | 0.158 | 1.276 |
| 1 | 0.762 | 2.061 | 0.573 | 0.605 | 0.605 | 0.183 | 0.788 |
| 1 | 1.036 | 1.281 | 0.328 | 0.328 | 0.328 | 0.208 | 0.536 |
| 2 | 0.762 | 2.847 | 1.464 | 1.822 | 1.822 | 0.224 | 2.046 |
| 3 | 0.762 | 3.509 | 2.261 | 2.963 | 3.116 | 0.280 | 3.243 |
| 4 | 0.762 | 3.956 | 3.203 | 3.539 | 4.832 | 0.405 | 3.944 |

At 0.762 and 1.036 Mpc in bin 1 the layout already encloses the whole charge (1.02 X M_b), so the law
and the point profile change nothing there: the profile integral is saturated. The two-halo charge adds
0.16–0.46 Msun/pc^2 across bins, +10 to +30 % of the model. This is the "two-halo/profile integral" the
lane was asked for; it is real, it is positive, and it is not enough.

### 4.4 Predicted shear at 0.5–1.1 Mpc

`gamma_t = DeltaSigma / Sigma_crit`, with Sigma_crit from the committed cosmology (H0 70, Om 0.315, flat)
at z_l = the bin median and a representative z_s = 1.0 (information; the B21 estimator carries its own
n(z)): **3070 / 2859 / 2820 / 2825 Msun/pc^2** for bins 1–4. At 0.762 Mpc:

| bin | gamma_t data | gamma_t P0 | gamma_t P1+2h |
|---|---|---|---|
| 1 | 6.71e-4 | 1.87e-4 | 2.57e-4 |
| 2 | 9.96e-4 | 5.12e-4 | 7.16e-4 |
| 3 | 1.244e-3 | 8.02e-4 | 1.150e-3 |
| 4 | 1.400e-3 | 1.134e-3 | 1.396e-3 |

Bin 4 is matched; bin 1 is short by a factor 2.6. That is the whole story of G11a at 0.5–1.1 Mpc: the
charge sector is mass-dependent enough that the high-mass bins close and the low-mass bin does not.

## 5. The kill

The pre-registered kill: *if the profile still undershoots by more than the justified bracket, G11a
stays FAILS.* The bracket, stated before the verdict:

- **measurement**: 2 sigma, i.e. |logA| <= 0.046 dex at 0.5–1.1 (B1 canonical);
- **charge budget**: X fixed at the committed 59.486/59.503 (the share is FITTED, not a knob for this
  lane); the only budget freedom is the turnaround overdensity of the region, and raising it by the
  13–15 % needed to close 0.5–1.1 would be a new fitted constant outside the four allowed;
- **band-pass**: q1 in {0.12, 0.16, 0.20}, q2 in {1.5, 2, 4}, n = 8, g_ext in {0.01, 0.02} a0 — the
  whole grid is reported, and it moves the residual the wrong way;
- **profile shape**: the two committed shapes (layout, law) and the two-halo integral; the point
  profile is the mathematical ceiling, not a shape.

Under that bracket:

1. **The 0.5–1.1 group is not closed on the deciding footing.** P1+2h leaves +0.052 dex (2.49 sigma,
   canonical) and +0.030 (1.48 sigma, alt). The canonical residual is 0.006 dex past the 2 sigma line —
   marginal, but past it, and the group is short in the bin that dominates the amplitude (bin 1 needs
   3.4–3.8x its charge ceiling at 0.762 Mpc). On the ISO1-conditioned baseline it is +0.085 (3.85 sigma).
2. **The only profile that closes it is excluded by the inner data.** The point ceiling reaches
   −0.023 dex (−1.2 sigma) at 0.5–1.1 but puts G100 at −0.928 (−119 sigma) and chi^2 at 17,832/48.
   The data require a charge distribution that is extended at 0.08–0.45 Mpc and concentrated at
   0.5–1.1 Mpc; one profile cannot be both, and the charge budget does not hold enough to try.
3. **The row fails independently of 0.5–1.1.** 1.3–2.7 Mpc reads −0.213 (−7.3 sigma) on B1 and +0.062
   (+1.9 sigma) on B2; the chi^2 is 214.6 / 113.4 against the pass line 73.7. Even a perfect 0.5–1.1
   closure would not move the row's word.

So the row stays **FAILS**. The charge profile plus the band-pass does what the brief hoped in kind —
it supplies outer shear from the 5.41-per-baryon charge — but not in amount: 63 % of the 0.5–1.1
deficit on the deciding canonical footing, 0.052 dex short on canonical, and it does not touch the 1.3–2.7 group or the overall chi^2.

## 6. What this does not say, and what would change it

- It does not say the charge profile is ruled out as physics. It says the profile *at the committed
  share* cannot close G11a's 0.5–1.1 bin together with its inner bins.
- The q1/q2/n edges are phenomenological (WAVE7 addendum item 1): no derivation from the modulus mass,
  the share and the action's scales exists in the record, and this lane does not invent one. The q
  convention (charge-inclusive or baryon-only g_self) flips S from ~1 to 0; both readings fail.
- The two-halo charge integral uses KRR1's linear spectrum and Tinker bias unchanged; the charge is
  assumed to trace the matter with the cosmic fraction. A charge that is more clustered than the matter
  at 1–3 Mpc would add more, but nothing in the record gives it a bias.
- **What would change the answer:** (i) a charge share larger than the committed X by 13–15 % (a
  different turnaround overdensity), which would close 0.5–1.1 on canonical but not the row; (ii) a
  profile that keeps the inner 0.08–0.45 Mpc shape while putting ~2.8 x 10^12 Msun more inside 0.762 Mpc
  in bin 1 — which is 3.8x the charge budget and would violate the CMB's 5.41 per baryon;
  (iii) a re-reading of G11a on KLG1's F1-additive variant (+0.085 dex, 2.4 sigma), which P1+2h would
  close on 0.5–1.1 but which still leaves the row failing on chi^2 and 1.3–2.7 Mpc.
- It does not touch G13a's cluster side (KLC1: form B Z +3.663 / +3.379, FAILS) — that is the same
  charge sector at 1.42–3 Mpc and a different lane's gate.

## 7. Files

| file | what it is |
|---|---|
| `g11a_first.py` -> `numbers.json`, `g11a_first.out` | the whole computation: two baselines, q table, profiles, grades, two-halo, budget, shear |
| `G11A.lean` -> `G11A_lean.out` | the projection ceiling, the band-pass floor, the numeric instances; exit 0, clean axioms |
| `G11A_MUTATE.lean` -> `G11A_MUTATE_lean.out` | one entry flipped; exits 1 |
| `run_lean.sh` -> `lean_run.log` | the Lean gate |
| `probe.py`, `probe2.py`, `probe3.py` | read-only probes used to build the lane (not needed for the result) |

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No gate word changed.
