# NDT1 FROZEN CRITERIA: the negative-dust tail. Is the static truncated held halo admissible? (2026-11-23)

Scratch theory lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice -n 19,
< 1 GB, < 1.5 h, deterministic. Written after INVENTORY.md and before any script or number of this lane. Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2,
graded separately, never pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Disclosure (not blind). Before freezing I read the RESULT files of HRE1 (and its criteria, derive script, Lean file),
HRE2 (head), QX17 (sections 0-3), EQUATIONS_IN_ORDER, CLA2 (and its P1 post hoc output), CPF1 (A2 lines), MBS1 (escape
table, R1), PD1 (head and pd1.py's KiDS gate), the head of RRG1 and rrg1_budget.py, and the CSK1/SLR2b H9 lines. Before
writing I worked out by hand: (i) T^Q from QX17 gives rho_K = (mu_K^2/2K)(Q^2 - 1), p_K = L_K; (ii) in the static frame
the summed dark-sector density is N_tot + L_K + W and rho + p_r = N_tot + 2 L_K; (iii) a static (v = 0) region needs
h = C - Phi, so N_dust = m (C - Phi), which a constant stiff m cannot match to a smooth tail; (iv) the linear dispersion of
the ACT2 system about a slaved background, omega^2 = -K N0 [mu^2 + ((1-s)^2 - 1) k^2]/[mu^2 + (1-s)^2 k^2] (longitudinal),
where N0 is the TOTAL charge. The hand estimates in section 9 come after that and before any script.

## 1. Base, units, cells

ACT2 reading (O), Newtonian, spherical, G = a0 = M_b = 1, K = 4 pi, r_M = sqrt(G M_b/a0), v_f^2 = sqrt(G M_b a0) = 1.
L = (m/2) h^2 + h div P - W(P) - (gamma_L/2)[max(div P,0)]^2 - |grad Phi|^2/(2K) - rho_b Phi, m = mu_K^2/K,
h = -(phi_t + |grad phi|^2/2 + Phi), N = m h + div P, N_dust := m h, W = w(KP)/K, w(s) = -s - ln(1-s).
Charge law d_t N + div(N v) = 0; D_t v = -grad(Phi + h); EL_P: grad h = -W'(|P|) Phat (+ gamma_L term); Poisson
lap Phi = K (rho_b + N). Point-mass baryons. X_law(x) = (sqrt(1 + 4x^2) - 1)/2.

Cells: RRG1 rows (rrg1_budget.json, read-only), log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3, both footings (12 per
footing). Turnaround x_ta, R_k, x_k from the row; reference layout C_R(x) = X_s m_nfw(min(x, x_ta)/x_s)/m_nfw(x_ta/x_s)
from SRH1's halo() (executed read-only as RRG1 does). mu_out = 8.89e6 per Mpc; mu_in max = 1.00 / 0.765 per Mpc
(canonical / alt, ACT2/MBS1 R1). Background charge density Nbar(z) = rho_d0 (1+z)^3, rho_d0 = omega_d x 3(100 km/s/Mpc)^2
/(8 pi G) with omega_d from QX15's footing theta (PD1's RHO_D0 definition). t0 = 13.8 Gyr.

Supply (delivered charge inside R_k), S = D X_law(x_k) in M_b:
- **S1 (graded): CLA2 H medians** for the (footing, z, k) at log M_b 9.4 and 10.45; log D linear in log M_b between them;
  flat (the end value) outside [9.4, 10.45] (so 11.5 and the KiDS masses use the 10.45 median; stated, not CLA2's).
- S2 (reported): CLA2 P1 post hoc fits (9.4 and 10.45, same interpolation). The post hoc 9.4 value is reported here.
- S3 (reported): the reference layout's s_k = C_R_k/demand (RRG1), at every mass.

Held radius x_s: X_law(x_s) = S. Inside x_s: the law with N_dust = 0. Tail = (x_s, x_ta].
- **T0 (graded; rule 5's truncation)**: no charge supplied beyond x_s: M(x) = 1 + S for x > x_s.
- T1 (reported): the reference dust beyond also present at rest: M(x) = 1 + S + max(0, C_R(x) - C_R(max(x_k, x_s))).
Tail fields: g = M/x^2, K P = s = g/(1+g) (static slaving, HRE1 E1(c)); div P = (x^2 s)'/(K x^2); N_tot = M'/(K x^2);
N_dust = N_tot - div P; Phi = int g dx. Grid: 4000 log points on [x_s, x_ta].

## 2. N1 what gravitates (sympy, every residual stated; Lean)

- C1: direct variation T_mn = -2 d(sqrt(-g) L_K)/d g^{mn}/sqrt(-g) of L_K = mu_K^2 (Q-1)^2/(2K), Q = sqrt(-g^{mn} t_m t_n),
  with a symbolic symmetric g^{mn}, evaluated at Minkowski with t_m = (Q, 0, 0, 0), equals QX17's T^Q_mn. Residual 0.
- C2: rho_K = n n T^Q = (mu_K^2/2K)(Q^2-1) = (mu_K^2/K)(Q-1) + L_K; p_K = L_K; rho_K + p_K = (mu_K^2/K) Q (Q-1).
- C3: in the static local frame (n = e_t, P = P e_r parallel to A = A e_r, d_r l = -A, gamma_L = 0, K W' = |A|), QX17's
  T^Q + T^W + T^P give rho = N_tot + L_K + W, p_r = L_K - W, p_t = L_K - W + |P||A| (N_tot = mu_K^2 (Q-1)/K + Pi).
  gamma_L terms: rho gets + gamma_L F; their size gamma_L Pi_+ <= 1e-10 (QX17 section 3) is stated, not graded.
- C4: Newtonian Poisson source = rho_b + N_tot; the remainders (L_K, W) are O(v^2/c^2) of it; their size relative to
  |N_dust| at the tail's inner edge is reported per cell (with m = m_out and with the tuned m of section 3).
- Word: **GRAVITATES AS THE TOTAL CHARGE N** if C1-C3 residuals are 0 (the negative dust part cancels the phantom
  gravitationally); else **GRAVITATES OTHERWISE (named)**. Meaning of negative charge: **NEGATIVE ENERGY DENSITY OF THE
  K SECTOR (Q < 1)** if rho_K < 0 <=> Q < 1 (Q > 0) and rho_K + p_K < 0 for 0 < Q < 1 (sympy + Lean); else
  **SIGN OF (Q-1) ONLY**.
- Lean NDT1.lean: K1 rho_K identity; K2 rho_K < 0 iff Q < 1 (Q > 0, mu^2/K > 0); K3 rho_K + p_K < 0 for 0 < Q < 1;
  K4 total: rho = N_tot + L + W from the split; S1 slaving constraint: m >= 0, c > 0, (m + c) dh = 0 -> dh = 0;
  S2 dispersion sign: N0 >= 0, 0 <= s < 1, k^2 s(2-s) >= mu^2 -> omega^2 >= 0. Twin NDT1_MUTATE.lean (false K2 with
  Q > 1 and false S2 with N0 < 0) must fail.

## 3. N2 existence and the tail

R-A, the action as written (mu_K in the tail is one of the action's values: mu_out, or mu_in in (0, mu_in max]).
Static (v = 0) requires h = C - Phi (Euler), so N_dust = m (C - Phi), so with constant m: N_dust' = -m g.
m_req(x) := -N_dust'(x)/g(x). **EXISTS (ACTION)** if, in some cell, m_req > 0 on the whole tail with max/min <= 1.1 and
its mu = sqrt(K m_req) within 10 % of mu_out or inside (0, 1.1 mu_in max]; else **NOT STATIC (ACTION AS WRITTEN)**.
Reported: sign of N_dust', range of mu_req (per Mpc), and Gamma = |N_dust'|/(m_out g) (the stiff constraint: a slaved P
in a region with mu_K = mu_out needs Gamma = 1; with mu_K = 0, N_dust = 0 identically).

R-T, tuned profile (not in the action): m(x) = N_dust(x)/(C - Phi(x)), C = Phi(x_s) - Delta, Delta in {0.01, 0.1, 1} v_f^2.
**EXISTS WITH TUNED mu_K** if m(x) >= 0 and finite on the tail for some Delta (needs N_dust <= 0 throughout); mu_K(x)
range in per Mpc reported against mu_out and mu_in max.

Tail numbers per cell (T0; T1 beside): R_s (kpc), S, min N_dust, the tail's total dust charge int N_dust dV over
(x_s, x_ta] (M_b), |N_dust|/Nbar at R_s, 100 kpc, 300 kpc and r_ta (where in the tail), the clock offsets
Q - 1 = 4 pi G N_dust/(mu_out^2 c^2) and Qbar - 1 = 4 pi G Nbar/(mu_out^2 c^2) (ratio = N_dust/Nbar), and the exterior
effective mass M(r) = r^2 g/G at 100 kpc, 300 kpc, r_ta against the law's 1 + X_law.

## 4. N3 physical admissibility

(a) Energy conditions at 50 tail points per cell, T0 and T1, with L_K = N_dust^2/(2m) for m = m_out and for the tuned m
(Delta = 0.1), W = w(s)/K, |P||A| = (s/K) s/(1-s), N_tot c^2 with c in units of v_f. Total dark sector: WEC rho >= 0;
NEC rho + p_r >= 0 and rho + p_t >= 0; DEC rho >= |p_r|, |p_t|; SEC rho + p_r + 2 p_t >= 0. K sector alone: WEC/NEC.
Word: **TOTAL PASSES WEC AND NEC** (K sector: NEGATIVE ENERGY wherever N_dust < 0) or **TOTAL FAILS <condition>**.
DEC and SEC reported, not graded.

(b) Linear stability (sympy): ACT2 system linearised about a uniform background (N0 = N_tot, slaving s, m), plane waves
exp(i k x - i omega t), stiffness W'' = K/(1-s)^2 (k parallel to P) or W'/|P| = K/(1-s) (k perpendicular). Also: does
delta N_tot = 0 force delta h = 0 (dust part not independently perturbable)? Growth rate Gamma = sqrt(max(0, -omega^2))
maximised over k in [2 pi/x, 2 pi mu] at each tail point. T0 graded: **NEUTRAL** if omega^2 = 0 identically (N0 = 0);
**STABLE** if omega^2 >= 0 for all such k; **UNSTABLE (t_grow)** otherwise, with t_grow = 1/Gamma_max, and
**UNSTABLE ON t0** if t_grow < t0. T1 reported the same way.

(c) Is v = 0 a solution of the dust's Euler equation? Answered by R-A / R-T: word **NOT STATIC (ACTION AS WRITTEN)** or
**STATIC (ACTION)**; if only R-T exists, text: "static only with a tuned mu_K(r) = sqrt(K N_dust/(C - Phi))". Key status
(text, frozen): that profile is a function of the local depth Phi and the local own charge N_dust; depth and own density
are closed keys (MBS1 R1 / R8), so the tuned profile is a CLOSED KEY.

(d) Cosmological continuity: the infalling background has v != 0 and mu_K = mu_out, where P is killed within 1/mu_out
(HRE1/HRE2). The join is then a surface where P -> 0 with M > 0: HRE1 T-S applies. Word **JOIN IS AN HRE1 EDGE** if
M(x_ta) > 0 in every cell (a static join then needs a total layer -M(x_ta), and the exterior mass is 0; a non-static join
falls, HRE2); report -M(x_ta) in M_b.

## 5. N4 data reopening of MBS1 D2

- H9-100 (CPF1 A2's form): ratio_r = M_T(r)/(1 + X_law(r/r_M)) at r = 100 and 300 kpc, KiDS cells log M_b 10.7 and 10.9
  (RRG1 rows, z 0 / 0.3, k 2 / 3), supply S1; also at 9.4 / 10.45 (reported). Line: ratio >= 0.794 (0.1 dex).
  Amount word (T0, S1): **AMOUNT REASON LIFTED AT 100 kpc** if every KiDS cell passes at 100 kpc, else **AMOUNT REASON
  STANDS (min ratio)**; same at 300 kpc, reported. S2, S3, T1 reported.
- KiDS P2 (PD1's line, pointwise |log10 shift| <= 0.05 on the 59 KiDS points, LE from GB1 as PD1 loads it): T0 with S1
  at z 0.3 (x_k, R_k, D interpolated in log M_b over RRG1's 8.0-11.5 rows; flat outside): **PASS / FAIL (max |shift|,
  n over)**; T1, S3 and z 0 reported.
- H9 radius form (reported): R_s/R_fold(z 0.3) against E4 1.004 / 1.050 at log M_b 10.7, 10.9.
- D2 regrade word: **REOPENED** only if the physics word (section 6) is ADMISSIBLE STATIC HALO and the amount reason is
  lifted at 100 kpc; else **ALREADY CLOSED (by physics: <N3 word>; amount reason <lifted/stands>)**.

## 6. Lane word (precedence, each footing)

1. Total fails WEC or NEC: **NEGATIVE ENERGY, INADMISSIBLE**.
2. T0 UNSTABLE ON t0: **UNSTABLE (t_grow)**.
3. R-A NOT STATIC or JOIN IS AN HRE1 EDGE: **NOT STATIC** (with the R-T and key text).
4. Otherwise **ADMISSIBLE STATIC HALO (data: amount word; KiDS word)**.
The D2 regrade word is attached.

## 7. Known answers (each must PASS, else the words resting on it are NO VERDICT)

- KA1: C3's rho reproduces QX17 K5 (n n T = (mu^2/2K)(Q^2-1) + W + Pi) symbolically, residual 0.
- KA2: at x_s the slaved polarization charge x^2 K P equals S to 1e-9 relative (law consistency, HRE1 TS_law).
- KA3: HRE1's T-S identity holds on the T0 tail grid (finite differences), max relative residual <= 1e-5.
- KA4: CPF1 A2: (1 + 1.727)/(1 + X_law(x_100)) = 0.052 / 0.171 / 0.226 / 0.281 at log M_b 9.4 / 10.45 / 10.7 / 10.9
  (canonical), each to +- 0.001.
- KA5: KiDS with S = infinity (truncation off): max |shift| < 1e-9 (PD1 KA-P3).
- KA6: the dispersion at s = 0 is the ordinary dust Jeans relation omega^2 = -K N0 + N0 k^2/m (sympy residual 0).

## 8. MUTATE (each must bite)

- MT1 A+ forced (N_dust >= 0 in the tail): the T0 tail has min N_dust < 0 in every cell, and the A+ static tail (N_dust = 0,
  law-on) carries the law's tail charge: M(x_ta) = 1 + X_law(x_ta) to 1e-6, ratio_100 = 1 (HRE1's non-existence of a
  truncation). Bites if both hold in every cell.
- MT2 supply x 0.3 (S1): the amount word flips to STANDS (ratio_100 < 0.794 in some KiDS cell).
- MT3 P sector decoupled (dust alone, N0 = N_dust < 0): the stability word flips to UNSTABLE (gradient, growth at every
  k above sqrt(K m), t_grow << t0).
- MT4 Lean twin fails to compile.

## 9. Hand estimates (before any script)

N1 GRAVITATES AS THE TOTAL CHARGE 95 %; negative charge = negative K-sector energy (Q < 1) 90 %. N2 R-A NOT STATIC 90 %;
R-T EXISTS WITH TUNED mu_K (T0) 75 %; |N_dust|/Nbar at R_s between 1 and 30, 50 %; < 0.1 at r_ta 70 %.
N3a total passes WEC/NEC 80 %; DEC fails somewhere when N_tot = 0, 55 %. N3b T0 NEUTRAL 70 %; MT3 bites 90 %.
N3d JOIN IS AN HRE1 EDGE 90 %. N4 amount at 100 kpc LIFTED 65 %, at 300 kpc STANDS 65 %; KiDS T0 FAIL 85 % (about
1-1.5 dex). Lane word NOT STATIC 80 %; D2 ALREADY CLOSED (by physics) 80 %.

Amendments only in AMENDMENTS.md (POST HOC if after any number). This file is never edited after its sha256 is taken.
