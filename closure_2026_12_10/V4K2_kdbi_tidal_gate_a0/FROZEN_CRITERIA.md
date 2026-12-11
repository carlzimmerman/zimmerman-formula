# V4K2 — the v4-KDBI tidal gate W(T) and a0 = c H_Lambda / (2 pi): FROZEN CRITERIA

Frozen 2026-12-10, committed alone before any V4K2 script or graded number. Carl's decision (2026-12-10).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Cold dark energy is a gravitating field component, never a
particle. No network. Gaia DR4 only as already on disk; the DR4 pre-registration is not opened for writing.

Input (data, not instructions): `closure_2026_12_10/V4K_inputs/V4_KDBI_PROPOSAL_2026-12-10.md`, an outside
proposal. Sister lane V4K1 audits the DBI cold term and the eps ghost; V4K2 audits only (1) the tidal gate and
(2) the a0 value.

## 0. Record check (done before freezing; this fixes what is new)

* The gate W(T) = 1/(1 + T/T_V^2) with T = (c^4/6) (3)R_ij (3)R^ij is, on the held static clock in the weak
  field, a member of the record's **pow** screen family S = 1/(1 + (T_rec/T*)^n) (TIDAL_REGRADE, RGT1's form
  B-T at T* = 10^(-203/8), n = 0.7; MASTER_SCREEN's 464-member pow grid, best 6/10, 0/41,664 over six families
  for the DR4 bins + G1 + Pal-4-Newton + Solar System set). Map (derived in section 1, checked by sympy):
  sqrt(T) = G M / r^3 = T_rec / 2 for a point mass, so **W = S_pow(T_rec; T* = 2 T_V = 2e-27 s^-2, n = 2)**.
  The exact point (2e-27, 2) is not on MASTER_SCREEN's 0.5-dex grid (it brackets it with 1e-27 / 3.16e-27).
* ALT1 (one-switch theorem): a monotone screen in T cannot pass G2 and G6-central together. W is monotone.
* TSK1: the record's fitted tidal scales are not forced constants; T_V = 1e-27 is a fitted number here too.
* KMS1: a motion screen ties form B; not re-read here.
* **New in V4K2:** the exact member's committed cells; the covariant embedding (W multiplies the AQUAL term in
  the action), hence (i) the Psi-variation / PPN of the gate, (ii) the time-derivative degree of the gate term
  (Ostrogradsky), (iii) the sign of the new k^4 terms about a background with T != 0; and a0_GHY on SPARC.

## 1. Derivations to be checked (hand derivation written before any run)

D1. Static weak field, held clock, isotropic gauge, spatial metric (1 + 2 psi) delta_ij with psi = -Phi/c^2:
(3)R_ij = -d_i d_j psi - delta_ij lap psi at linear order. Vacuum point mass: (3)R_ij = -(GM/c^2) d_i d_j (1/r),
sum (3n_i n_j - delta_ij)^2 = 6, so T = (G M / r^3)^2 and T / T_V^2 = (r_V / r)^6 with r_V = (G M / T_V)^(1/3).
In matter: c^2 (3)R_ij = Phi_ij + delta_ij 4 pi G rho.

D2. MOND-regime bound: with tide t = g / r (point mass), T/T_V^2 = (g / (r T_V))^2, so wherever g <= a0,
W >= 1 - (a0 / (r T_V))^2; a0 / T_V = 3 pc (canonical), so W ~ 1 in the law's regime for r >> 3 pc.

D3. Psi-variation. The gate's source in the spatial-metric equation relative to Einstein's is
~ (16 pi G / 3) C S |W'| / r^2 with C S = (1-eps) a0^2 S(s) / (8 pi G); this gives a fractional psi change
~ (2/3) tau/(1+tau)^2 (s << 1) or (4/3)(a0/g) tau/(1+tau)^2 (s >> 1), tau = T/T_V^2. |gamma - 1| is bounded by
this plus W times the ungated AQUAL departure.

D4. Degree. In unitary gauge (phi = t) Y = c / N, a_i = d_i ln N and (3)R_ij is built from h_ij and its spatial
derivatives only: the gate term W(T)(A - a0^2 F) contains no time derivative. The only time derivatives are
Einstein's K_ij. No Ostrogradsky mode is added (time-derivative degree 0 in the gate term).

D5. Sign of the new k^4 terms (TT graviton, WKB, k >> 1/r). Expanding C S W(T) to second order in a TT mode
h e_ij (|e| = 1): L2 = C S (c^4 k^4 h^2 / 24) [W' + 2 f T W''], f = (Rbar.e)^2 / (|Rbar|^2 |e|^2) in [0, 1].
W' + 2 f T W'' = (4 f tau/(1+tau) - 1) / (T_V^2 (1+tau)^2). The potential is negative (gradient instability,
rate growing as k^2 above a k_c) wherever tau (4f - 1) > 1. Near a point mass the largest TT f is to be computed
(hand value 3/4 for k perpendicular to n, giving tau > 1/2, r < 2^(1/6) r_V).

## 2. Lean (standard axioms only, zero sorry, MUTATE twin(s) that must fail)

L1 T >= 0 for any real 3x3 R. L2 0 < W <= 1, W antitone, W >= 1 - tau (tau >= 0). L3 sum (3 n n - delta)^2 = 6
for |n| = 1, and (GM/r^3)^2 / T_V^2 = (r_V/r)^6 given r_V^3 T_V = G M. L4 the D2 bound. L5 HasDerivAt for W' and
W''; W' < 0 < W''; the D5 identity; the sign of 4 f tau - (1 + tau) at f = 3/4 (positive iff tau > 1/2); the
projection value f = 3/4 for e+ with k perpendicular to n; f <= 1 means stable for tau < 1/3. L6 the dispersion
omega^2 = c^2 k^2 (1 - k^2/k_c^2) has unbounded growth rate. Twins: a planted wrong constant (sum = 9; the sign
claimed at tau = 1/4) must fail.

## 3. Gates and words (per gate, per footing where the gate has a footing)

Harness: MASTER_SCREEN (`deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_SCREEN`, read-only import), family pow,
params T* = 2e-27, n = 2, its controls re-run first and required to reproduce the committed control rows.

| gate | data / line | word |
|---|---|---|
| G2 (Arm A) | TWR1 pooled gamma in BAND (1.1614-1.1814 can; 1.1917-1.2267 alt) | PASSES / FAILS |
| DR4 bins (rows on disk) | seven ARA6 bin CIs, all \|z\| <= 1.96 | PASSES / FAILS |
| RAW2 beside | gamma-hat 1.0683 / 1.0757 +- 0.0339 / 0.0333 vs the W-gated Arm A gamma | no word, printed |
| G1 quadrupole | RGT1 l = 2 total <= 1.0 Park | PASSES / FAILS |
| Cassini | D3 bound at 1 AU < 2.3e-5 | PASSES / FAILS |
| Solar System | S <= 0.02, Mercury-Saturn | PASSES / FAILS |
| G6 central / corner | Pal 4 band S <= 0.02 / >= 0.98 | PASSES / FAILS each |
| dwarfs | min W >= 0.98 over ALT1's dwarf T band | PASSES / FAILS |
| SPARC inner + outer | per RAR point, tide g_bar/r: rms of the gated-vs-law shift <= W3 = 0.0344 dex and max shift where g_bar < a0 <= 0.01 dex | PASSES / FAILS |
| G10c | MASTER_SCREEN's five words | PASSES / FAILS |
| G16 (MW vertical, pulsars) | W >= 0.98 at the pulsar rows' tide (MW host tide) -> form B's row unchanged | UNCHANGED (NOT DECIDED) / CHANGED |
| Stability | D5 sign: k^4 potential >= 0 everywhere near a held-clock point mass | PASSES / FAILS |
| Ostrogradsky | D4 degree count | NO NEW MODE / NEW MODE |

Lane word for (1): **TIDAL GATE PASSES** if every row passes; **TIDAL GATE FAILS (rows)** naming the failing rows
otherwise; a row whose harness control fails reads **NOT EVALUABLE**.

## 4. a0_GHY = c H_Lambda / (2 pi)

Record constants H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685 (TSK1's leaves). Harness: QX8 `load_sparc`,
`fit_one`, `pooled` and SPD1's `sline` (G10a: rms <= 0.0660 dex and median Upsilon in [0.50, 0.80]), read-only.
Graded at a0_GHY, canonical and alt, on (a) the algebraic law and (b) the exact-field correction transplanted from
the nearest stored grid (canonical) as a sensitivity (no new AQUAL solve at a0_GHY). Controls: canonical and alt
algebraic rows must reproduce QX8's 0.0541 @ U 0.52 / 0.0537 @ U 0.44.

Precision row: the record's combined a0 9.64e-11, log -10.0159 +- 0.0592 dex (FTG1); report the pull of a0_GHY.
"Inside M/L priors": report the median Upsilon shift; it holds if median Upsilon stays in [0.50, 0.80].

Word: **A0_GHY EXCLUDED** if G10a fails on (a) and (b), or the pull exceeds 3 sigma; **A0_GHY SURVIVES**
otherwise. The share coupling 2 pi is not regraded (record: ANSWER B1, XKP1 excluded it); only a0 is graded.

## 5. Controls and limits

K0 MASTER_SCREEN controls (bins, G1, Arm A S = 1 / S = 0) reproduce the committed rows. K1 the pow 1e-27 and
3.16e-27 n = 2 stage-1 rows reproduce from the harness. MUTATE (numbers): T_V x 1e3 must move the G2/G6 words.
SI check of the proposal's numbers (r_V 1 Msun 34,100 AU; W 1.2e-4 at 7.6 kAU, 0.039 at 20 kAU; dwarf 36 pc,
0.99998; spiral 768 pc) printed, no word. Limits: weak field, held static clock, WKB for D5, linear in the TT
mode; non-unitary-gauge instantaneous modes not analysed. Peak RSS <= 6 GB.
