# EFG1 frozen criteria: does the law's external field effect, sourced by large-scale structure, turn G11a?

2026-12-08. Committed alone, before any script or number of this lane. kappa = 1/2 and 5.41 FITTED. Footings
(canonical a0 9.3603e-11, alt 1.1312e-10) never pooled. The law is nu = 1/2 + sqrt(1/4 + 1/y). Cold dark energy is a
gravitating field component, never a particle. **Adopts nothing; changes no gate word.**

## 0. The question and what the record already says

- **G11a under rule 6** (FBR1 AMENDMENT A2's fix, R6cX, P9, variant c, CENTRAL corner; `fbr1_g11a_audit.out`): positive
  logA = model short of data. Canonical 0.5-1.1 Mpc **+0.142 (+6.2 sigma)**, 1.3-2.7 Mpc **-0.316 (-8.6 sigma)**,
  chi^2 319.0 / 48. Alt +0.139 (+6.0), -0.317 (-8.6), 316.9 / 48.
- **Neon's no-go (outside model, not graded):** under the isolated law in the deep regime the lensing mass depends on the
  enclosed mass alone (g = sqrt(G M a0) / r), so no non-negative layout raises 0.5-1.1 and lowers 1.3-2.7 together. It
  names the EFE as what would break it. The record has not applied the EFE to G11a.
- **The sign (EV1, `closure_2026_11_06/EV1_environment_reread/RESULT.md` lines 101-102).** EV1's M1 key is a
  phenomenological switch fitted to the satellites; it *amplifies* the phantom (F_env 1.64 / 1.59), "the opposite sign to
  the standard EFE", and EV1 notes it would need a non-local coupling. It is not a limit of form B and it failed
  (G4, G5, G7). **Form B's own static limit:** rule 4 is the law for an isolated system; form B's six rules state no
  field equation for a system in an ambient field. TWA1's C5 (khronon-QUMOND), the record's field-side completion of
  the law, has a non-relativistic limit that "is QUMOND exactly" (TWA1 RESULT line 36). QUMOND gives the **standard,
  suppressing** EFE. **This lane grades QUMOND's EFE as the core law's field-side completion, and says so.** It does not
  claim form B derives it.
- **The external field reading** (Carl's decision 2026-11-12, actual-field reading): g_ext below is the ACTUAL ambient
  acceleration. Its Newtonian counterpart e_N solves nu(e_N) e_N = g_ext / a0, i.e. e_N = g^2 / (1 + g) in a0 units.

## 1. External field per lens

The record has no measured large-scale-structure field for the B21 KiDS lens sample (the KiDS lanes carry isolation
cuts and neighbour counts, not a field estimate). **Frozen bracket:** g_ext / a0 in {0.005, 0.01, 0.02, 0.03, 0.05},
the same value for every lens and neighbour in a run, each footing in its own a0 units. For orientation only: the Milky
Way's all-matter field is 1.191e-12 m/s^2 (0.0127 / 0.0105 a0); UDP1's host-field floors 0.003-0.05.

## 2. The solver (QUMOND, uniform external field)

- **Source:** the baryons only (the harness's point mass M_b). The cold component is counted once: inside R_3 form B's
  cold component IS the law's own halo, so the law is applied to the baryons, never to baryons plus cold.
- **Field.** Units a0, x = r / r_M, y_i = 1 / x^2 (inward), e_N along a fixed axis, mu = cos(angle to the axis).
  QUMOND: lap Phi = div[nu(|g_N|) g_N] with g_N = -y_i r^ + e_N e^ the total Newtonian field.
- **Lensing mass.** The QUMOND density is the divergence of the algebraic field nu(|g_N|) g_N (exact; the curl field
  carries no density), and the uniform nu(e_N) e_N term has zero flux. So the enclosed effective mass of the spherical
  average is exact by Gauss:
  M_eff(<x) / M_b = x^2 * (1/2) int_{-1}^{1} nu(s) (y_i - e_N mu) dmu, with s = sqrt(y_i^2 + e_N^2 - 2 y_i e_N mu).
  A stack with randomly oriented external fields projects the spherical average, so this "effective-nu" route is the
  graded route. Limits: e_N = 0 gives nu(y_i), the law; far field gives nu_e (1 + L_e / 3) with L_e = dln nu / dln y.
- **Phantom with the EFE:** M_ph,E(x) = M_eff(<x) / M_b - 1 (replaces Mph(x) = sqrt(1/4 + x^2) - 1/2).
- **2D check at one point** (log M_b 10.5, z 0.3, canonical, g_ext 0.02, R = 0.76 Mpc): the axisymmetric density
  from a finite-difference divergence of the algebraic field, (a) integrated over the volume to r = 0.76 Mpc (Gauss flux
  below r_min = 0.01 r) against M_eff, line 1e-3 relative; (b) projected along lines of sight at 8 Gauss-Legendre
  orientations to the axis and averaged, against the 1D route's projected Sigma at R, line 2 %. The parallel and
  perpendicular sight lines are reported as information.

## 3. Readings

- **Reading 1 (GRADED; the adopted layout).** FBR1 A2's harness (KRR1 with rule 6's layout, R6cX, P9, variant c,
  CENTRAL: base + a1 + 0.013 host). The EFE acts where form B's law acts: the law's own halo inside x_set,
  min(M_ph,E(x), X), and Cin' = min(M_ph,E(x_set), X). Rule 6 keeps the charge: outside x_set the rest X - Cin' keeps
  the reference shape, t' = (X - Cin') / (C_R(x_ta) - C_R(x_set)) (mode 1); mode 2 lays X - Cin' linearly to x_ta as
  RGK1 does; mode 0 (reference at every radius) has no law and no EFE. x_set, x_ta, X and the reference shape are
  unchanged (a limit stated: the settled radius is not re-solved in the field). Lens and neighbours (outside r_ta;
  inside r_ta they are baryons only, A2's fix) carry the same EFE. The cold dust beyond R_3 gravitates linearly: no EFE.
  - Information beside: t kept at its isolated value (charge not conserved, X - Cin' lost).
- **Reading 2 (INFORMATION; Neon's setting, the core law alone).** KRR1's form A (the law's halo to every radius, from
  the baryons) with M_ph,E in place of Mph for the lens, every neighbour and the host term. No rule 6, no cap, no r_ta
  exclusion. Words reported, not the lane's word.
- **LCDM beside:** KRR1's model L on the same harness and CENTRAL corner (no EFE), as LFX1 sets it beside; LFX1's ISO1
  number quoted beside.

## 4. Reported per g_ext (0 and the bracket), per footing, per reading

chi^2 / 48 and p; logA and sigma of all five radius groups; the 0.5-1.1 (G1M) and 1.3-2.7 (G3M) residuals; the
radius r_e = sqrt(G M_b a0) / g_ext where the internal law field equals g_ext, per B21 bin; whether the whole row
would pass (every group inside 2 sigma and p >= 0.01).

## 5. Words (per footing, from Reading 1's CENTRAL; the band line is KRR1's: |A - 1| <= 2 sigma)

- **EFE TURNS G11a:** at some frozen g_ext, G1M and G3M are both inside their lines.
- **EFE CUTS THE OUTER ONLY:** no g_ext puts both inside; at some g_ext G3M is inside.
- **EFE RAISES THE INNER ONLY** (added here, so every outcome has a word): no g_ext puts both inside; G3M is never
  inside; at some g_ext G1M is inside.
- **EFE DOES NOT HELP:** neither band is inside at any g_ext.
- **NOT EVALUABLE:** any control below fails.
The direction each band moves (towards or away from its line) is reported beside the word.

## 6. Controls

- **K0:** g_ext = 0 reproduces FBR1 A2's R6cX CENTRAL chi^2 (319.0 / 316.9 from `fbr1_g11a_audit.json`) to 1e-6
  relative on both footings (t' is recomputed, so 1e-9 is not asked); Reading 2 at g_ext = 0 reproduces KRR1's
  committed A|f CENTRAL chi^2 to 1e-6.
- **K1:** (a) the effective-nu route at e_N = 0 equals the law nu(1/x^2) to 1e-10; (b) an exact 1D QUMOND test: a
  Gaussian slab in an external field along its normal, 1D QUMOND solved by integrating d g / dz = d/dz[nu(|g_N|) g_N]
  from the far side, against the algebraic field, 1e-6; (c) the Gauss-Legendre mu integral against adaptive quadrature
  at 20 points (x, e_N), 1e-8; (d) the 2D check in section 2.
- **K2:** Newtonian limit: g_ext = 1e3 a0 gives M_eff / M_b within 2e-3 of 1 at every x. Beside it, the far-field
  (EFE-dominated) limit nu_e (1 + L_e / 3) is checked to 1e-3 at x = 1e4 / g_ext.
- **MUTATE (amplifying sign):** M_ph,mut = 2 Mph - M_ph,E. In Reading 2 it must raise the G3M model at every g_ext > 0
  (it BITES); in Reading 1 its direction is reported (the cap at X and the charge budget may reverse it).
- **Lean:** a certificate from the printed numbers to the words, exit 0; a flipped mutant, exit 1.

## 7. By-hand expectation (before any number)

- **Reading 1: EFE DOES NOT HELP.** The law's halo is capped at X = 5.41 by x = sqrt(X (X + 1)) = 5.9 r_M (about
  60-200 kpc for these lenses), where the internal field is a0 / 5.9 = 0.17 a0, over 3 times the largest g_ext. The EFE
  removes a few per cent of the phantom there at most; rule 6 moves that charge outward, so 0.5-1.1 rises by well under
  0.02 dex and 1.3-2.7 does not move. The 0.5-3 Mpc profile is cold dust, which gravitates linearly: the law, and so its
  EFE, has nothing to act on there.
- **Reading 2: EFE CUTS THE OUTER ONLY.** The core law's G3M fail is the neighbours' unbounded halos (KRR1 A CENTRAL
  G3M -1.457; without neighbours +0.010). The EFE caps them at about nu_e M_b and lifts G3M sharply; it also cuts the
  lens's own term at 1 Mpc, so G1M (+0.019 with neighbours, +0.147 without) moves short.
- **Neon's no-go with the EFE on:** M_eff(<r) is still a function of the enclosed baryonic mass and r, but in the EFE
  regime it is close to linear (Newtonian with G nu_e), and M_eff / r falls. The no-go's premise (M_eff / r rising)
  then fails beyond r_e, so a non-negative re-layout is no longer excluded there; this is information only.

## 8. Rules

Machine loaded: `nice -n 15`, one process, under 3 GB, preemptible (the run writes per-g_ext partial JSON and
resumes). Explicit-path commits with /opt/homebrew/bin/git. No fetch. Nothing in project_apeiron. Adopts nothing.
