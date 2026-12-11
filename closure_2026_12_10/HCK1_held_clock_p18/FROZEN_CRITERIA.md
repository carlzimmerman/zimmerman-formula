# HCK1 — DRV1's candidate postulate P18 (held clock) graded on data (frozen criteria, 2026-12-10)

Committed ALONE, before any HCK1 script, Lean file or number. Carl's decision (2026-12-10): candidates are not accepted
or rejected by Carl; frozen data tests decide. Information only: adopts nothing, changes no gate word, applies no
spine patch. kappa = 1/2, 5.41 and L* stay FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled. Cold dark energy is a gravitating field component.

## 1. Read before this file (not blind)

- DRV1 `SPINE.md` row S12d (residuals (e), (f)) and the P18 text (section "S12d: candidate postulate"):
  > P18 (held clock). In a screened region the khronon is held to the cosmic frame (chi = 0, its tilt relative to the
  > CMB rest frame set to zero) by a holding force that acts only on the khronon, exerts no force on matter and carries
  > no stress-energy at first post-Newtonian order, also when the source moves relative to that frame.
- PNX1 (`closure_2026_12_10/PNX1_pn_from_action/`): S-fall = Einstein's; S-hold static gives gamma = 1 and the
  Helmholtz 00 equation LapU + mu_K^2 U = -4 pi G rho (constant anomalous acceleration G M mu_K^2 / 2); S-hold and
  U-hold moving source INCONSISTENT (NOT DERIVABLE). The linear moving-source machinery (D2) is reused here, copied with
  attribution, its GR and Foster-Jacobson controls re-run first.
- BHS1 base / A1 / A2 / A3 hand-overs: held clock = the unique regular static clock (C = 0); the action does not force
  where the clock stops; the static held clock carries the a0 boost unless the P-sector is screened (P14).
- KMS1 (motion screen), KFR1 (the Sun moves through its host's clock; L3: static Phi~ with a real pole at mu_K != 0,
  JDB1 Case A), G9P1 (alpha1 = alpha2 = 0 derived for the FREE clock at beta = 0; the bound numbers N1-N3).
- STF1 `RESULT.md` P2 (12-03): the equilibrium standing-clock charge rho = mu_K^2 M_sun / (4 pi r) averages
  1.7e-14 kg/m^3 inside Saturn's orbit at mu_K = 1e7 per Mpc, 1,590 times the Pitjev & Pitjeva bound; "Rule 6 overrides
  this in the adopted form". HCK1 does NOT redo this as new: it is the same physics (held clock, Sun's own potential).
  HCK1's new parts are the moving-source consistency, alpha1 / alpha2, the full bound list per mu_K branch and the
  ceiling on mu_K under P18. STF1's number is a known answer (K2 below).
- mu_K branches in the record: constant stiffness, BBN floor mu_K >= 8.890e6 / 8.889e6 per Mpc (KD1, STF1 C1);
  CTS1 clock-time stiffness, late window OPEN on MK1's capped host model, [0.912, 1.00] (canonical) /
  [0.759, 0.765] (alt) per Mpc today (CTS1 VERDICT.md, EMPTY on SV5's uncapped bound). Beside, not branches:
  198.25 per Mpc (KD1 B1a, PNX1's lower print), v3s's own < 0.1 per Mpc (killed by BBN on the constant branch).

## 2. What P18 is taken to mean (fixed here)

In the screened region the P-sector is off (P14); the khronon sector is the K(Q) term 2 mu_K^2 (Q - 1)^2 / (4K) of
action (A), with no c1, c2, c3 kinetic term (PNX1). P18 imposes chi = 0 in the cosmic (CMB) frame by a force on the
khronon only. Formally: the khronon Euler-Lagrange equation E_chi is replaced by chi = 0 plus a holding force
f_H = -E_chi on the khronon; the metric equations are those of action (A) at chi = 0 with matter and T^Q only.

## 3. Derivation items (sympy; Lean for the algebra)

- **D1 (literal P18, moving source).** Linear theory, one Fourier mode moving at v in the cosmic frame (PNX1 D2's
  machinery). Words: **CONSISTENT** / **INCONSISTENT** for symbolic m_K2 = mu_K^2, and separately at m_K2 = 0.
  If INCONSISTENT at m_K2 != 0, D1b: show which identity is violated (the diffeomorphism / Bianchi identity of the
  quadratic action: a combination of the metric equations equals a multiple of E_chi), and give the size of E_chi on
  the held configuration (expected proportional to m_K2 * omega * h00). Words for P18's "no stress-energy at 1PN":
  **HOLDS AS A STATEMENT AT O(mu_K^0)** (every violation carries m_K2 / k^2 = (mu_K r)^2) or **FAILS AT 1PN**.
- **D2 (completion H, stated choice).** The smallest change that restores consistency: a holding medium at rest in
  the cosmic frame, whose stress has only the components T^H_00 = sigma and T^H_0i = j_i (unknown amplitudes, solved
  with the metric). Report: solution status (UNIQUE / UNDETERMINED / INCONSISTENT); sigma, j / rho as functions of
  m_K2 / k^2 and v; G_N/G, gamma, alpha1, alpha2 read with PNX1's readout; their series in m_K2 / k^2. Expected: GR
  at m_K2 = 0, deviations O(m_K2 / k^2). The completion is a choice, not derived: the alpha's at O(m_K2 / k^2) are
  completion-dependent; graded with the coefficient found times a safety factor 100 (section 5).
- **D3 (static).** Point mass, held clock: U = G M cos(mu r) / r (the Helmholtz Green function regular at r -> 0 with
  1/r normalisation; the sin branch is a homogeneous solution set by the screen's boundary, not by P18; reported
  beside). Anomalous acceleration delta g = (G M / r^2)(cos x + x sin x - 1), x = mu_K r (sunward, attractive for
  small x); equivalent density rho_eff = mu_K^2 M / (4 pi r), extra mass M_eff(<R) = mu_K^2 M R^2 / 2.

Lean (standalone file compiled with `lake env lean` from `fable_independent_2026/lean_2026`, no lakefile edit):
(L1) (d/dr)^2 cos(mu r) = -mu^2 cos(mu r) (radial Helmholtz for r U); (L2) lower bound
cos x + x sin x - 1 >= (9/20) x^2 for 0 <= x <= 1/10; (L3) monotone exclusion: mu >= mu_floor and the floor's
acceleration above a bound imply exclusion for every larger mu; the numeric floor-versus-bound inequalities as
rationals; (L4) D1's inconsistency in the polynomial form sympy prints (if small enough to state), else D1 stays sympy
and is labelled so. Standard axioms only, zero sorry. MUTATE twin `HCK1_MUTATE.lean` must fail to compile: (M1) the
L2 bound with the sign of x^2 flipped; (M2) exclusion claimed at a mu below the ceiling; (M3) D1's identity without
the m_K2 factor.

## 4. Data and bounds (all from the record; no network fetch)

| id | bound | source in the record |
|---|---|---|
| B1 | Cassini \|gamma - 1\| < 2.3e-5 at 1 AU | ARA2 S1 row; ARA3 G3 |
| B2 | \|beta - 1\| < 1e-4 | ARA2 S1 row |
| B3 | constant radial anomalous acceleration: Mercury 4.6e-14, Venus 8.0e-14, Earth 8.7e-15, Mars 1.4e-15, Jupiter 5.6e-13, Saturn 7.0e-15 m/s^2 (from EPM / INPOP perihelion sigmas) | `prep_2026/planetary_doors/BOUNDS.md` section 1.2; JDB1 M1 |
| B4 | extra mass inside Saturn's orbit: mean density <= 1.1e-20 g/cm^3 and M_extra <= 7.1e-11 Msun (the tighter of 7.9e-11 / 7.1e-11) | BOUNDS.md 1.2 (Pitjev & Pitjeva 2013); STF1 P2 |
| B5 | Nordtvedt eta = (-6.6 +- 7.2)e-5 (MESSENGER); graded at 2 sigma, [-2.1e-4, 7.8e-5] | BOUNDS.md 1.3 |
| B6 | Sun's spin \|alpha2\| < 2.4e-7 | G9P1 N2a |
| B7 | pulsars alpha-hat1 in [-3.5e-5, 3.3e-5]; \|alpha-hat2\| < 1.6e-9 | G9P1 N1, N2b (h1 strong-field caveat as G9P1) |
| B8 | LLR alpha1 = (-0.7 +- 1.8)e-4, interval [-2.5e-4, 1.1e-4] | G9P1 N3 |
| B9 | Gaia DR4 wide binaries: measured r_b +0.031 to +0.104 over 2-30 kAU, weighted errors ~0.008 (ARA5, post hoc information) | ARA3 FAMILIES.md:28; ARA5 RESULT.md |

Scales at which a scale-dependent alpha (O(mu_K r)^2) is evaluated, chosen conservatively large: B5, B6, B8 at
r = 1 AU; B7 at r = 1e10 m (wider than the pulsar binaries used). B9 at r = 2, 5, 10, 20, 30 kAU, M = 1.5 Msun.

## 5. Words

Per item and per branch and footing: **PASSES** / **FAILS** / **NOT EVALUABLE** (reason).
- B1, B2, B5: P18's deviation = derived PPN value minus GR plus the O((mu_K r)^2) Helmholtz correction at r (fractional
  potential deviation used as the conservative proxy). PASSES iff below the bound.
- B3, B4: exact delta g and M_eff from D3. FAILS iff above the bound at any planet.
- B6-B8: |alpha| from D2 at the stated r, times 100 (completion safety factor). PASSES iff below the bound with the
  factor; FAILS iff above the bound WITHOUT the factor; otherwise NOT EVALUABLE (completion-dependent).
- B9: delta = (cos x + x sin x) - 1 at each r. PASSES iff max |delta| < 0.01; FAILS iff max |delta| > 0.2 (beyond the
  largest measured excess by more than 0.1); else NOT EVALUABLE.

Per branch: **P18 SURVIVES DATA ON THIS BRANCH** iff no FAILS; else **P18 EXCLUDED BY DATA ON THIS BRANCH (bound ...)**.
A branch's grade is taken at the end of its range LEAST damaging to P18 (every P18 term grows with mu_K^2): the BBN
floor for the constant branch; the upper end of CTS1's window (conservative within CTS1).
**Overall: P18 SURVIVES DATA** iff both live branches survive; **P18 EXCLUDED BY DATA (bound)** iff both are excluded;
**NOT DECIDED** otherwise, with the branch split and the ceiling mu_K,max(P18) (the largest mu_K passing every bound)
stated. D1's INCONSISTENT word, if found, is reported at the top beside the data word; it does not by itself make a
data word.

Also: `HCK1_S12D_PATCH.md`, what P18 (and completion H) would change in DRV1 row S12d. Not applied.

## 6. Checks (fixed before any number)

- K1: PNX1's D2 controls re-run in HCK1's copy: GR (1, 1, 0, 0) and Foster-Jacobson at D0PN1's three points; PNX1's
  S-hold INCONSISTENT reproduced. Grader fails if any differ.
- K2: D3 reproduces STF1's 1.7e-14 kg/m^3 (mean inside Saturn's orbit at mu_K = 1e7 per Mpc) and PNX1's
  G M mu_K^2 / 2 = 5.52e-12 m/s^2 at 8.9e6 per Mpc, to 2 %.
- K3: second path in SI (separate function, numpy only) for every B3 / B4 / B9 number; 0 mismatches above 1e-6
  relative.
- MUTATE=1 sympy run: (S1) m_K2 sign flipped in T^Q's 00 piece must change D3's sign of delta g; (S2) D2 with the
  completion removed must return INCONSISTENT. Both must bite.
- Compute: one process, peak RSS <= 6 GB, measured; never import ChainCert.

## 7. By-hand guess (before any run)

D1 INCONSISTENT at m_K2 != 0, CONSISTENT and GR at m_K2 = 0; violation proportional to m_K2 v. D2 alpha1, alpha2 of
order m_K2 / k^2, so (mu_K r)^2. Constant branch at the BBN floor: B3 Mars FAILS (5.5e-12 against 1.4e-15, ~4e3) and
B4 FAILS (STF1's 1,590), B9 FAILS (x ~ 1 at 20 kAU); B1, B2, B5-B8 PASS. CTS1 branch: every item PASSES by > 10 dex.
Overall NOT DECIDED, ceiling mu_K,max ~ 1e5 per Mpc (Mars), below the BBN floor.
