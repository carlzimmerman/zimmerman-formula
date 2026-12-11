# FXG10 FROZEN CRITERIA: a route that makes G10c pass while the 10 passing gates hold

2026-12-10. Committed alone, before any FXG10 script, Lean file or graded number. Carl's decision (2026-12-10): fix the
gates, work all lanes, frozen data tests decide; the answer is what is certified in Lean from first principles; the law
may vary, but every change must keep the 10 passing gates. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled. Cold dark
energy is a gravitating field component, never a particle. No network. No raw data committed.

**Not blind.** Known before freezing: the record's G10c medians -0.6466 / -0.6862 (LAW1 rows); CDT1's matched-control
diagnostic (101 of 105 HUDs matched at M_b +- 0.3 dex and R / r_M +- 0.15 dex, difference -0.64 dex); BIF1's fixed-mass
AUCs (only the gas fraction separates HUDs from SPARC at fixed mass, 0.898); BFG1's perfect-split numbers (OFF-R -0.657
/ -0.658, OFF-N +0.190); GPB1 (central -0.419 / -0.457, best corner -0.207 / -0.243); FMX1 (resolved -0.580 / -0.619,
paired shift +0.17, NOT EVALUABLE); EFH1 (shift +0.000 actual field). Priors below are stated with that knowledge.

## 0. The physics question and the record it starts from

G10c fails because the HUDs read about 0.65 dex below the law at R_out, while bare Newton with no cold charge inside
R_out reads +0.19 (BFG1). Under rule 6 the law's phantom and the cold charge are counted once, so "law off with the charge
kept as dust" reads the same deficit (BFG1 OFF-R). A route must therefore keep cold dark energy out of the HUDs (to about
0.55 M_b inside R_out, CDT1) while SPARC keeps it. The record's map (read, not redone): RAW10, RHC1, FMX1, TLT1, ORI1,
GPB1 (data side, none reaches -0.10); EFH1 (external field, NO); AGE1 (response time, NO); NGX1 (single nu(y) + EFE,
NO-GO); HLZ1 (curl term, bounded 0.026 dex); BFG1 (clock branch, DOES NOT SPLIT); CDT1 (charge machinery, NO); OSP1 /
OSP2 / DBI1 / CTS1 / SHL1 / TKS1 / DJN1 (one-stiffness keep-out classes); SHELL1 (deepseek_push, the cold constraint
rho Phi + K rho^2 / (2m) = const, FREEZES); HCK1 (P18 holder H gives GR at linear order).

FXG10 grades five arms. Each arm has one mechanism and one proxy, frozen here.

## 1. Arm K: every mechanism keyed on row variables (the class the brief's candidates fall into)

**Mechanism class.** Any change of the law whose effect on a row's predicted acceleration is a function s(k) of a key
vector k built from the row's own variables (late formation, low surface density, high spin, gas fraction, depth, orbit
count are all such keys). New residual D' = D - s(k).

**Theorem to certify in Lean (algebra, integer milli-dex units).**
- L1 pair invariance: equal keys keep the HUD-minus-partner residual difference.
- L2 pair bound: if D_h - D_p <= -g and the partner obeys D'_p <= u, then D'_h <= u - g; with a slack e for keys
  equal only within the tolerance box (|s(k_h) - s(k_p)| <= e), D'_h <= u - g + e.
- L3 median bound: on a finite list of rows, (number with D' >= line) + (number pinned below the line) <= length;
  hence if more than half the HUDs are pinned below the line, the HUD median is below the line (G10c line105 FAILS).

**Proxy (data).** HUD rows: LAW1 `rows()` (105 HUDs, R_out, D, nu) both footings. HUD M_*, M_gas from `keydata.load_huds`
(deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY, tracked); M_b = M_* + M_gas; f_gas = M_gas / M_b; Sigma_* = keydata's.
Partner rows: every tabulated point of the 153 G10c SPARC galaxies (LAW1's SPARC names), from
`real_research/data/sparc_data/<name>_rotmod.dat`, g_N = (Vg|Vg| + 0.5 Vd^2 + 0.7 Vb^2) / R (record convention),
g_obs = V_obs^2 / R, D_p = log10(g_obs / (nu(g_N/a0) g_N)); M_b = 0.5 L36 + 1.33 MHI (1e9 Msun), f_gas = 1.33 MHI / M_b,
Sigma_* = 0.5 L36 / (2 pi Reff^2) from the SPARC master table; points with g_N <= 0 or V_obs <= 0 dropped.
Per row: x = R / r_M, r_M = sqrt(G M_b / a0); y = g_N / a0 (HUD: y from the footing's nu, as LAW1 / BFG1);
N_orb = t0 V / (2 pi R), t0 = 13.7925 Gyr (BFG1); HUD V^2 = 10^D nu g_N R (BFG1 frozen).

Key sets (tolerances are box half-widths):

| set | keys |
|---|---|
| K1 | log M_b +- 0.3, log x +- 0.15 (CDT1) |
| K2 | K1 + f_gas +- 0.10 (absolute) |
| K3 | log y +- 0.10 |
| K4 | log y +- 0.10, f_gas +- 0.10 |
| K5 | K2 + log Sigma_* +- 0.30 |
| K6 | log N_orb +- 0.15, f_gas +- 0.10 |

Per HUD h with at least one partner point: g_h = D_h - median(D_p over partners) (median over points); bound
B_h = u + g_h with u = +0.10 (the frozen allowance for a partner's new residual under G10a). Pinned: B_h < line = -0.10.
Unmatched HUDs are counted as passing (most favourable to the mechanism).
**Word per key set, per footing:** EXCLUDED if pinned >= 53 (of 105); else OPEN. A set is a door only if OPEN on both
footings. The slack e each pinned HUD would need (e = -0.10 - B_h) is reported: it is how far s must jump inside one
tolerance box.

## 2. Arm N: charge conservation with the formation history (free branch)

**Mechanism (derived, to state and certify).** The gravitating cold charge is N = rho + P_x (DJN1; SHELL1 E1: the lensing
and dynamical source is rho_b + N). N changes inside R_out only by a flux; DJN1: one conserved charge, no outlet. On the
free branch (BFG1 T1) the charge moves as dust. So the HUD keeps the charge its region brought, laid out as dust: BFG1's
reference layout C_R (rgk1 mode 0), retention lambda = 1.
**Proxy.** BFG1's perfect split (every HUD free, every SPARC locked; the most favourable assignment), OFF-R with cold
lambda * C_R. Graded at lambda = 1 (the derived value) with G10C_FIRST's five words. Reported: lambda_req, the retention
at which the HUD median reaches -0.10 (bisection on [0, 1]); a mechanism that removes 1 - lambda_req of the charge with no
outlet is not in the action.
**Word per footing:** PASSES iff all five words hold at lambda = 1; else FAILS.

## 3. Arm S: the SHELL1 cold constraint (static root in shallow wells)

**Mechanism.** rho Phi + K rho^2 / (2m) = C at fixed Phi and P. Certify in Lean: in a shallow enough well a real static
root exists (discriminant > 0 at Phi -> 0); and any change of which carrier holds the charge at fixed N changes the source
rho_b + N by zero. **Proxy.** The G10c shift is then exactly 0 on every row. **Word:** the record's G10c words, read
through the same harness (FAILS / FAILS expected).

## 4. Arm H: the P18 holder (HCK1 completion H)

**Mechanism.** HCK1: the minimal completion H (holder sigma = -rho_Q) is unique and gives GR at linear order for a source
moving relative to the cosmic frame at mu_K != 0. **Proxy.** Every galaxy moves relative to the cosmic frame (no HUD or
SPARC row is at rest in the CMB frame), so every row reads bare Newton: D_N = D + log10(nu) on all 258 rows. Graded with
the five words. G10a read on the 153 SPARC galaxies' points: median and rms of D_N (Newton) against D (law).
**Word:** PASSES iff all five words hold; else FAILS. G10a word BREAKS if the SPARC points' Newton median exceeds +0.10.

## 5. Arm D: data-side systematics stacked

**Rule.** Base: RAW10 raw HUD row (91 HUDs) -0.507 / -0.545. Add only lifts whose own lane word is gradeable (not NOT
EVALUABLE) and whose data assumption is disjoint from the base and from each other: GPB1 central (q estimator under
selection, width-dependent detection, flux Eddington: -0.419 / -0.457 from the same base) and EFH1 reading A (external
field, +0.000 / +0.000 on the HUD median). Excluded by the rule: FMX1, RHC1, TLT1 (NOT EVALUABLE), ORI1 (orientation,
overlaps GPB1's q), HRC1 (NOT EVALUABLE). **Word per footing:** REACHES if the stacked central >= -0.10; else DOES NOT
REACH. Bracket reported as information, never a word: GPB1 best corner + FMX1 paired shift.

## 6. Passing gates each arm could touch

For every arm: G10a (SPARC RAR), G1 / G3 (Solar System), lensing (G9, G11b / G11c), BBN, G14 (CMB): words UNCHANGED /
BREAKS / NOT EVALUABLE / n/a (no member). Computed where the lane has the data (G10a for arms H and N); otherwise argued
and marked argued.

## 7. Lane word

**ROUTE FOUND** iff some arm PASSES G10c on both footings with every touched passing gate UNCHANGED; **NO ROUTE** otherwise,
with the OPEN key sets of Arm K named as the remaining door. Card impact reported through a Lean tally.

## 8. Controls

- K0: LAW1 rows reproduce the record's HUD medians -0.6466 / -0.6862 (4 decimals).
- K1: CDT1 replication on SPARC last-three points with key set K1: matched count within 10 of 101 and median difference
  within 0.10 of -0.64 (canonical).
- K2 planted: HUD D set to its K1 partners' median -> 0 pinned (on K1).
- K3: Arm N lambda = 0 reproduces BFG1 OFF-N +0.190 and lambda = 1 reproduces OFF-R -0.657 / -0.658 (3 decimals); Arm H's
  HUD median reproduces +0.190.
- MUTATE (numbers): HUD D replaced by its Newton residual D + log10(nu) must flip K1 to OPEN (bites).
- Lean: `FXG10.lean` exits 0 with standard axioms only (propext, Quot.sound, Classical.choice at most), 0 sorry;
  `FXG10_MUTATE.lean` (L2 without the partner bound) must fail.

## 9. Priors

Arm K: K1 EXCLUDED 0.95, K2 0.7, K3 0.9, K4 0.6, K5 0.5, K6 0.6. Arm N FAILS 0.95. Arm S FAILS 0.99. Arm H FAILS 0.99.
Arm D DOES NOT REACH 0.9. Lane NO ROUTE 0.9.

## 10. Limits stated in advance

Key matching uses box tolerances, a point-median partner residual and a fixed allowance u; a mechanism with a step inside a
box escapes L2 only through the reported slack e. Arm N grades the most favourable assignment only. Arm H's "every galaxy
moves" reading is the proxy; HCK1's static reading (CTS1 branch survives) is not a mechanism that lifts HUDs. Peak RSS
expected < 1 GB.
