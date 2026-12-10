# JLS1 RESULT: joint lensing from phi + psi (Carl's "Yes, do both")

## Verdict

**No candidate closes G11a. One candidate closes G13a by the letter, and it breaks CMB lensing.**

These are the record's graders, with one parameter set per footing and footings never pooled. The by-hand guess in
FROZEN_CRITERIA said the same thing: nothing closes both, and the best is CLOSES ONE (G13a).

**Why nothing can close G11a.** The record's G11a has two opposite failures:
- 0.5-1.1 Mpc is too low (G1M +0.142, +6.2 sigma);
- 1.3-2.7 Mpc is too high (G3M -0.316, -8.6 sigma).

Every extra light-reading mass that raises G1M also raises the model at 1.3-2.7 Mpc, so it pushes G3M further out. The
slip envelope takes G3M to about -0.40 (-11 sigma). No candidate here has a sign change between 1 and 1.5 Mpc.

**What closes G13a.**
1. **(d2) the slip envelope** closes G13a on both footings by the letter.
   - G13a closes when eps >= 0.25-0.9, depending on r_s, for r_s <= 1.5 Mpc. Nothing closes at r_s 2 or 3 Mpc.
   - The same eps raises CMB lensing to 1 + eps. The record measures 0.993 +- 0.024, so even the smallest closing eps
     (0.275 canonical, 0.250 alt, at r_s 0.03) is 11.7 / 10.7 sigma off.
   - Card: 7/5/2/3 on form B, worse than form B's 10/5/2/0. G14 FAILS, and G4, G8 and G9 are NOT GRADED because
     there is no covariant action.
2. **(e2) cold redistribution, key L, alt footing only.** This moves the record's own cold component outward, with no
   new field and no slip. In substance it closes G13a: Z_out +1.995 (direct, unscaled +1.995) and Z_mid -1.83. In
   substance its card is **11/4/2/0 on form B and 12/3/2/0 on MUT1's member**, one better than either base.
   - By the letter its word is **NOT EVALUABLE**, because e2's G13a linearity control fails: 1.2e-6 / 1.6e-8 against
     1e-9 (D2, D3).
   - It uses the full feasible amplitude.
   - It **breaks rule 6 for galaxies**: the region charge inside r_ta rises by +0.156 / +0.146 x 5.41 M_b (log M_b
     10.5 / 11.0).
   - On canonical, the same shape reaches only Z_out +2.225 at its own A_max, so it fails there. No single parameter
     set works on both footings.

## The best candidate's exact action and full card

**By the letter: (d2), the slip envelope.** It is a metric-level relation with no covariant action:

  Psi_k / Phi_k = 1 + eps m^2 / (k^2 + m^2),  m = 1 / r_s,  Delta M_phi = 0,
  Delta M_L(r) = eps [M(r) - sum dm K(r, s)]  (the anti-Yukawa shell kernel in jls1_core.py),

with r_s = 1.5 Mpc, eps = 0.900 (canonical) / 0.815 (alt).

| footing | G11a groups (logA, sigma) | chi2 | G13a Z_out / Z_mid | word |
|---|---|---|---|---|
| canonical | G100 +0.037 (+1.4), G200 +0.027 (+1.1), G300 +0.047 (+1.8), **G1M +0.123 (+5.4)**, **G3M -0.399 (-11.5)** | 374.2 (form B 319.0) | +1.993 / +1.612 | CLOSES ONE (G13a) |
| alt | G100 -0.003, G200 +0.008, G300 +0.039 (+1.5), **G1M +0.121 (+5.4)**, **G3M -0.393 (-11.3)** | 366.6 (form B 316.9) | +2.000 / +2.055 | CLOSES ONE (G13a) |

Full card on form B (both footings identical):
- PASSES: G1, G3, G5, G6, G7, G12, G13
- FAILS: G0, G2, G10, G11, G14
- NOT DECIDED: G15, G16
- NOT GRADED: G4, G8, G9
- Tally: 7/5/2/3. On MUT1's member G2 passes, giving 8/4/2/3.

Side rows:
- G5 slip +5.1e-3 / +4.6e-3 PASSES.
- G14 eps_lin 0.895 / 0.810 FAILS (line 0.041).
- G1/G3 gamma - 1 of 2e-16.
- G10a and Pal 4 are unchanged identically, because Delta M_phi = 0.

**In substance (NOT EVALUABLE by the letter): (e2) key L, alt footing.** The action is the record's form B plus its
cold component (w = 0) moved, not created:
- Around every lens, neighbour, host and cluster, mass A x 5.41 M_b is placed at uniform density in r in [0.2, 0.75]
  Mpc, and the same mass is removed at uniform density in [0.75, 2.75] Mpc.
- A = 0.1577 (= A_max, the feasibility bound from the available cold density).
- Delta M_phi = Delta M_psi = Delta M.

G11a: G100 -0.003 (-0.1), G200 +0.009 (+0.4), G300 +0.043 (+1.7), G1M +0.134 (+5.9), G3M -0.321 (-8.8), chi2 317.3
(form B 316.9). It barely moves G11a.

Card on form B:
- PASSES: G1, G3, G4, G5, G6, G7, G8, G9, G12, G13 (substance), G14
- FAILS: G0, G2, G10, G11
- NOT DECIDED: G15, G16
- Tally: 11/4/2/0. On MUT1's member G2 passes, giving 12/3/2/0.

G10a and Pal 4 are unchanged, because the lobe starts at 200 kpc.

## Every candidate

| candidate | canonical | alt | card on form B (c / a) |
|---|---|---|---|
| (a) form B | DOES NOT MOVE | DOES NOT MOVE | 10/5/2/0 |
| (b) MUT1's member (chg null; screens at <= 89 pc) | DOES NOT MOVE | DOES NOT MOVE | 10/5/2/0 (11/4/2/0 on itself) |
| (c) disformal, at D_max = 2.3e-5 (GW170817 Shapiro) | DOES NOT MOVE | DOES NOT MOVE | 10/5/2/0 |
| (d1) khronon slip, 1e-4 | DOES NOT MOVE | DOES NOT MOVE | 10/5/2/0 |
| (d2) slip envelope | CLOSES ONE (G13a) | CLOSES ONE (G13a) | 7/5/2/3 |
| (e1) cold pressure / stress | NOT EVALUABLE (K3); substance DOES NOT MOVE | same | 10/5/2/0 |
| (e2) cold redistribution | NOT EVALUABLE; substance DOES NOT MOVE | NOT EVALUABLE; substance CLOSES ONE (G13a) | 10/5/2/0 / 11/4/2/0 |
| (e2) rule-6-consistent shapes only | NOT EVALUABLE; substance DOES NOT MOVE | same | 10/5/2/0 |
| (f) d2 + e2 | NOT EVALUABLE; substance CLOSES ONE (G13a), eps 0.08 + e2L, G14 FAILS | NOT EVALUABLE; reduces to (e2) at eps 0 | 7/5/2/3 / 11/4/2/0 |

**(c) disformal.** GW170817 bounds the disformal light term to D <= 2.7e-7 to 2.3e-5, depending on r_s. Closing G13a
needs D = 0.5-1.8, which is 2e5 to 2e6 times the bound. That would mean a photon-GW Shapiro difference through the Milky
Way of 140-290 days, against the 1.74 s observed. Disformal coupling is out.

## Controls

- **K0 is exact.** G11a chi2 is 319.0076962027 / 316.8995892535, and G13a Z_out +4.408133798721 / +4.073680705868 with
  |dZ| 0.
- **K1, the conformal pair:** light reads (phi + psi)/2 = 0, with |dZ| 0. Read as dynamics it reproduces the audit's
  +0.5205 / +0.3811 (deviation 1.8e-15).
- **MUTATE bites:** -3.888 / -3.693.
- **K2:** the planted slip is recovered at 0.200000 on both rows. The point mass agrees to 2.5e-4.
- **Linearity:** G11a passes (<= 2.2e-13) and d2's G13a passes (0.0). e2's G13a **FAILS** (1.2e-6 / 1.6e-8). So (e2)
  and (f) are NOT EVALUABLE (D2, D3).
- **K3 FAILS** (62x), because the finite projection grids make it a mis-specified control. So (e1) is NOT EVALUABLE
  (D2).
- **Lean:** `JLS1.lean` exit 0 and `JLS1_MUTATE.lean` exit 1. It certifies words and tallies from the printed numbers,
  not the physics.

## Information (no word depends on it)

- **The auditor's pair-weighted regrade** (`raw11_w10_pair_regrade.json`) is already near passing for form B: G1M is
  +0.106 / +0.124 (2.7 / 3.2 sigma), and G3M is +0.084 / +0.106.
  - On that regrade, (d2) at r_s 0.3 Mpc with eps 0.30-0.69 (canonical) or 0.27-0.78 (alt) passes every G11a group
    AND G13a.
  - That is the only place in this lane where one parameter set reaches both rows. It still breaks CMB lensing by more
    than 11 sigma.
- **The slip lifts all scales.** To close G13a, the slip envelope lifts lensing at every scale up to the CMB. The
  distant-sky line forbids it unless the slip turns off above a few Mpc. A screened, scale-limited slip (eps falling
  beyond r_s, and r_s < 3 Mpc) is what would be needed, and none of (c), (d1) or (e1) supplies one.
- **(e2) alone is consistent with CMB lensing and growth**, because it moves mass and adds none. It needs about 15 %
  of 5.41 M_b moved from 0.75-2.75 Mpc into 0.2-0.75 Mpc, against rule 6's region charge.

## What this does and does not do

- It adopts nothing and changes no gate word.
- kappa = 1/2 and 5.41 are FITTED.
- Footings are never pooled.
- Departures D0-D3 are in DEPARTURES.md.
- The grade output is in `jls1_grade.out` and `run_grade.txt`.

**Open items**
- e2's G13a word needs a linearity-clean projection, for example analytic shell projection in place of `project_floor`'s
  log interpolation. Then it could read CLOSES ONE (G13a) by the letter on alt.
- K3 needs a finite-box-aware uniform-sheet line.
