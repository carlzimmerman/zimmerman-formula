# TWA1 RESULT: ACTION FOUND, ROWS FAIL

**Best candidates: C3 and C5, tied. Each fails G8 only.**

Two actions have the law, with TWR1's tidal screen, as their static weak-field limit, radiation included (G0a passes).
Both also pass G4, G5, G9 and G14 on both footings. Neither passes G8.

The shared reason (stated beside the word, not a word): all five candidates read G8c UNBOUNDED from the S'' lemma.
A screen that multiplies the law's source through a key built from second derivatives leaves S'' terms of both signs
in every transition shell.

Context:
- Criteria: `TWA1_CRITERIA.md`, origin 457b7aad5d, committed alone before any script or number.
- Departures D1 to D5: `DEPARTURES.md`. Written after the derivations and before the grader. None changes a threshold
  or a word.
- TWR1 RESULT: origin ba60603452.
- kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Carl's decision 12-08b fixes only the core:
  nu(y) = 1/2 + sqrt(1/4 + 1/y), and a0 on two footings (canonical 9.3603e-11, alt 1.1312e-10), never pooled.

## The actions

The common step:
- S(K) = s((K - T*)/(eps T*)), with s(u) = f(1-u)/(f(1-u) + f(u)) and f(t) = exp(-1/t). eps = 0.1.
- The key is K = c^2 sqrt((2/3) X^TF.X^TF), which equals 2GM/r^3 for a point mass.

**C3, the clock's own tide.** Form B (RTS1) without gamma_L F(Pi); the law block is multiplied by S:

    S_C3 = ∫ sqrt(-g) { [R - 2Λ + 2 mu_K^2 (Q-1)^2]/(4K) + S(K_A) [P^m A_m - W(K|P|)] + λ n^m P_m } + S_matter
    K_A = c^2 sqrt((2/3) T_mn T^mn),  T_mn = (D_(m A_n))^TF

**C5, khronon-QUMOND.** χ carries only the projected derivative D:

    S_C5 = ∫ sqrt(-g) { [R - 2Λ + 2 mu_K^2 (Q-1)^2]/(4K) + (1/2K) [ |A - Dχ|^2 + S(K_χ) W_Q(|Dχ|) ] } + S_matter
    W_Q(g) = a0^2 Q(g^2/a0^2) - g^2,  Q'(z) = nu(sqrt z),  K_χ from (D_m D_n χ)^TF

Its NR limit is QUMOND exactly, with χ = Φ_N. The screen acts on F = (nu - 1) g_N, as in TWR1.

The other candidates are graded below:
- C1: Weyl key, sqrt(C^2/12).
- C2: the khronon-frame electric Weyl key.
- C4: BIMOND with the screen on the phantom part.
- MUTATE: C3 with the Kretschmann key.

## Controls

| control | word | evidence |
|---|---|---|
| K0 | PASS | AQUAL and QUMOND Gauss laws against UDP1's nu: 3.3e-16 / 2.2e-16, and 0 (d3) |
| K1 | PASS | every key is identically 0 on flat FRW with an arbitrary a(t), and S'(0) = S''(0) = 0 (d2) |
| KN | PASS | every key is 2GM/r^3; C1 is exact on Schwarzschild (d1) |
| MUTATE | K1 FAILS | the Kretschmann key on FRW is 12(a^2 ä^2 + ȧ^4)/(c^4 a^4) ≠ 0; the grader's `--mutate` exits 1 with NOT EVALUABLE |
| Lean | as required | `TWA1.lean` exits 0; `TWA1_MUTATE.lean` (the C2 radiation word flipped) exits 1 |

## Row table (both footings; the words are the same on canonical and alt)

| row | C1 Weyl | C2 E_mn | **C3 clock tide** | C4 BIMOND | **C5 khronon-QUMOND** |
|---|---|---|---|---|---|
| G0a(i) static | HOLDS (physical tide) | HOLDS (physical tide) | HOLDS (physical tide) | HOLDS (Newtonian tide) | HOLDS (Newtonian tide, TWR1's key exactly) |
| G0a(ii) radiation, K_rad | FAILS, 5.3e-26 | FAILS, 9.8e-26 | PASSES, 8.5e-42 | FAILS, 9.8e-26 | PASSES, 8.5e-42 |
| **G0a** | FAILS | FAILS | **PASSES** | FAILS | **PASSES** |
| G4 | FAILS LOCALLY (d_t^2 h in key) | FAILS LOCALLY | **PASSES** (8.6e-23 / 1.3e-22) | NOT GRADED | **PASSES** (9.7e-24 / 1.0e-23) |
| G5 | SLIP IN THE SHELL | SLIP IN THE SHELL | **PHI = PSI HOLDS** | NOT GRADED | **PHI = PSI HOLDS** |
| G8a | OSTROGRADSKY GHOST | OSTROGRADSKY GHOST | NO EXTRA DOF | OSTROGRADSKY GHOST | NO EXTRA DOF |
| G8b | GHOST (D4) | GHOST | NO GHOST | GHOST (det -β^2) | GHOST (literal band -1 < w < 0) |
| G8c | UNBOUNDED | UNBOUNDED | UNBOUNDED | UNBOUNDED (D3) | UNBOUNDED |
| G8d | NOT ELLIPTIC | NOT ELLIPTIC | NOT ELLIPTIC | ELLIPTIC | ELLIPTIC |
| **G8** | FAILS | FAILS | **FAILS** (c, d) | FAILS | **FAILS** (b, c) |
| G9 | PASSES (CARRIED) | PASSES (CARRIED) | **PASSES (CARRIED)** | NOT GRADED | **PASSES (CARRIED)** |
| G14 | UNCHANGED | UNCHANGED | **UNCHANGED** | NOT GRADED | **CARRIED** (QUMOND vs AQUAL) |
| failing rows | G0a, G4, G5, G8 | G0a, G4, G5, G8 | **G8** | G0a, G8 (+4 not graded) | **G8** |

Units and lines:
- K_rad in s^-2. TWR1's window floor T*_low is 2.244e-26 canonical and 2.982e-26 alt.
  - PASSES at K_rad < 0.1 T*_low; FAILS at K_rad ≥ T*_low.
  - Sources: HM Cnc and ZTF J1539.
- G4 is the local |c_T - 1| at the shell, canonical / alt, against the line 7e-16.
- G9: S = 0 inside 5095 AU canonical and 5321 AU alt, so at every planet.

## G8 in detail

**The lemma (d7, Lean `lemma_signs`).** On the frozen step, s''(1/4) = -9.217 and s''(3/4) = +9.217.
- s'' ≤ 0 on (0, 1/2) and ≥ 0 on (1/2, 1).
- Any C^2 monotone step does the same.

**C3.**
- Principal symbol of the static fourth-order operator about a point-mass tide:
  - s'' K_ξ^2/eps^2 + s' H(ξ)/(eps(1 + eps u)),
  - with K_ξ = sin^2 θ - 2/3 and H = (4/3 - sin^2 θ) sin^2 θ.
- It takes both signs over directions for u in [0.501, 0.996] at eps = 1, 0.1 and 0.01. So NOT ELLIPTIC.
- CAN1's certified dispersion relation (`can1_info_4b.out`, sha256 3e6ba078..., copied verbatim):
  - its large-k limit is the same for either sign of alpha;
  - it diverges as S0 → 0. S0 = S runs to 0 across every shell, so CAN1's bounded rate has no bound here.

**C5.**
- Eliminating χ gives alpha_eff = 2w/(1 + w), with w = S w0 + alpha_χ k^2.
  - w0 = 0.424 canonical, 0.552 alt.
  - alpha_eff < 0 exactly for -1 < w < 0, which exists where alpha_χ < 0. So the literal word is GHOST.
- The static system is Douglis-Nirenberg elliptic (det -k^4) whatever the S'' term does.
- No extra degree of freedom: χ has no time derivative in the khronon frame, and neither has K_χ.

**Beside the C3 and C5 words (D2; information, not a word).** The frozen G8c sentence says the pole "then reaches
k → ∞ (WKB valid)". The numbers say the WKB part does not hold:
- sqrt|alpha| is 2.6e16 m canonical and 3.1e16 m alt. The shell is 6.1e13 / 6.5e13 m wide, so sqrt|alpha| is 420 to 490
  shell widths.
- C5's literal ghost band sits at k × (shell width) = 1.0e-3 to 2.5e-3, a wavelength of 2,500 to 6,000 shell widths.
- Near s'''s zero the band moves to large k, but the sub-shell where it exists narrows faster than 1/k.

So the G8 failures of C3 and C5 are as frozen. They come from a frozen-coefficient reading that cannot resolve its own
pole. A global mode analysis of the shell would decide whether a real instability exists.

**Regulator escape (information).** A constant Horava alpha_H large enough to dominate the S'' term would need
sqrt(alpha_H) ≈ 2.6e16 m canonical and 3.2e16 m alt. That is 6.6e20 and 8.2e20 times RGR1's ISL bound of 38.6 μm.
This route is closed.

## Consistency with TWR1's window (both footings)

**C4 and C5 read TWR1's own key, the Newtonian tide.**
- TWR1's in-band points stand as they are: 3.65e-26 canonical, and the 2.982e-26 floor alt.
- Under C1 to C3 (the physical tide), the screen's edge moves out by 21 to 36 %.
  - The equivalent Newtonian T* is 0.47 to 0.57 T* canonical and 0.40 to 0.50 T* alt.
  - Over 0.5 to 2 Msun it spreads by 1.22x canonical and 1.24x alt, about the width of TWR1's in-band slice (1.2).
  - So C3 needs TWR1 re-run with the remapped key before its in-band reading can be carried.

**Every candidate's S' term is a double divergence.** It carries no monopole outside the shell (G0a(i) holds). In a
non-spherical field it does carry a quadrupole, which TWR1's window omits. Its tide at the Sun, against Hees' 9.0e-27:

| footing | T* | tide / Hees |
|---|---|---|
| canonical | 2.244e-26 | 0.11 |
| canonical | 3.65e-26 | 0.17 |
| canonical | 5.451e-25 | 0.92 |
| alt | 2.982e-26 | 0.17 |
| alt | 4.784e-25 | 1.01 |

So TWR1's Cassini end of the window must be recomputed with this term. At the in-band points it is 0.17 of the line.

**TWS1 (origin 1b2e562ce1).** TWS1 found the static hard step does not fit DR4's seven bins on either footing. That
grades the screen's shape, not its action. TWA1 changes nothing there.

## What would have to be true for ACTION FOUND

Any one of these:
1. **A global mode analysis of the transition shell for C5.** C5 is Douglis-Nirenberg elliptic, has no extra DOF and
   no Ostrogradsky term. Its only failures (G8b, G8c) are frozen-coefficient readings at wavelengths thousands of
   shell widths long. If the shell's true spectrum has no growing or negative-norm mode, C5 passes every row, with
   TWR1's key exactly.
2. **A regulator that dominates S''** in the shell without breaking ISL. A constant one is 20 orders too large, so it
   would have to be field-dependent and supported in the shell.
3. **A sharp free-boundary interface** instead of a smooth step. This removes S'' and replaces it with matching
   conditions, which would need their own health rows.
4. **For C3:** TWR1 re-read with the physical-tide remap, plus item 1 or 2 for its non-ellipticity. Its NOT ELLIPTIC
   word comes from a principal-symbol property, so it is robust.
5. **For any candidate:** TWR1's Cassini end recomputed with the shell quadrupole above.

## Files

| file | what it holds |
|---|---|
| `TWA1_CRITERIA.md` | frozen criteria (origin 457b7aad5d) |
| `DEPARTURES.md` | D1 to D5 |
| `twa1_geom.py` | geometry helpers and the frozen step |
| `twa1_d1_keys.*` | KN and the physical-tide remap |
| `twa1_d2_frw.*`, `twa1_d2_frw_MUTATE.*` | K1, and MUTATE failing K1 |
| `twa1_d3_static.*` | K0, G0a(i), the S' double divergence, χ = Φ_N, the shell quadrupole |
| `twa1_d4_waves.*` | TT keys, Ostrogradsky residues, G5 dependence on Ψ |
| `twa1_d5_numbers.*` | K_rad from HM Cnc and ZTF J1539, G4 local c_T, G9 radii |
| `twa1_d6_c5.*` | C5's alpha_eff, ghost band, numbers, G9 slaving |
| `twa1_d7_health.*` | the S'' lemma, principal symbols, DN determinant, CAN1's limit, S'' length, regulator |
| `twa1_d8_c4.*` | BIMOND's QUMOND condition alpha = -beta, and the TT kinetic determinant -β^2 |
| `twa1_grade.py`, `twa1_grade.out`, `twa1.json` | the words |
| `twa1_grade_MUTATE.out`, `twa1_MUTATE.json` | the MUTATE run: NOT EVALUABLE, exit 1 |
| `TWA1.lean`, `TWA1_lean.out` | exit 0 |
| `TWA1_MUTATE.lean`, `TWA1_MUTATE_lean.out` | exit 1 |

## Addendum A1 (2026-12-08; information, no word): the key-variation quadrupole for TSS1's smooth screen

Asked by the coordinating session after SGS1 A1 (origin ba2b457fa8). File: `twa1_a1_smooth_shell.py` / `.out` / `.json`.

**What is computed.** The same S' (key-variation) integral as d3 (D), with TSS1's screen in place of the eps step:
- S = 1/(1 + (K/T*)^n), with K = 2GM/r^3 + T_host.
- Q2 = 1.5 |T_zz|, in CW1's convention (Q2 = 3 C2).
- Control: the eps step at canonical 3.65e-26 reproduces d3's T_zz (-1.566e-27 against -1.567e-27).
- The range is checked against a wider one (rel 2e-6).

**Correction.** d3 (D) and the "Consistency" table above compared |T_zz| with Hees's Q2 line. That omits the factor
1.5. Corrected values for the step:

| footing | T* | Q2 / Hees | Q2 / Park |
|---|---|---|---|
| canonical | 2.244e-26 | 0.16 | 0.28 |
| canonical | 3.65e-26 | 0.26 | 0.45 |
| canonical | 5.451e-25 | 1.38 | 2.39 |
| alt | 2.982e-26 | 0.25 | 0.43 |
| alt | 4.784e-25 | 1.51 | 2.62 |

None of the words changes.

**The smooth screen, at SGS1 A1's joined-line points (n = 1) and at canonical 1e-25 (n = 1/2).** Park's line is 5.2e-27
and Hees's is 9.0e-27. The template Q2 is SGS1's / TSS1's own.

| footing | n | T* | key-variation Q2 (x Park) | template (x Park) | total aligned (x Park / x Hees) | total opposed (x Park) |
|---|---|---|---|---|---|---|
| canonical | 1 | 3.65e-26 | 0.726 | 0.293 | **1.019 / 0.589** | 0.433 |
| canonical | 1 | 4.22e-26 | 0.781 | 0.333 | **1.114 / 0.644** | 0.448 |
| alt | 1 | 2.98e-26 | 0.736 | 0.283 | **1.019 / 0.589** | 0.453 |
| alt | 1 | 3.16e-26 | 0.759 | 0.299 | **1.058 / 0.611** | 0.460 |
| canonical | 1/2 | 1.0e-25 | 0.807 | 1.450 | **2.257 / 1.304** | 0.643 |

**Reading.**
- With the term added in the same direction as the template (the upper bound), every n = 1 point sits at or just
  over Park's line (1.02 to 1.11) and well inside Hees's (0.59 to 0.64).
- With the opposite sign it is 0.43 to 0.46 x Park.
- SGS1 and TSS1 store only |Q2|, so the relative sign is not decided here.
- The n = 1/2 point exceeds Hees when aligned (1.30).
- The term exists only if the screen comes from an action whose key is varied, as in C3 and C5. A field-value key
  (HSK1) has its own term, not this one.
