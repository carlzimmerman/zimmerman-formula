# HFX1 — RESULT: can the fitted numbers of the best model be forced?

**Findings only (Carl's decision).** The search engine and its alphabet construction stay local. The criteria in
findings form are in `FROZEN_CRITERIA_FINDINGS.md`, with the sha256 and timestamp of the pre-registration.
Departures D1 and D2 are in `DEPARTURES.md`. Information only: adopts nothing, changes no gate word. Footings never
pooled. No network. kappa = 1/2 and 5.41 FITTED.

## Verdict, in plain words

1. **No fitted number is forced.** All 11 constants read on each footing come out **NUMEROLOGY-LEVEL**:
   g* and L_hi, w, L_lo of MUT1's erf member; g*, L_gk, L_ce, m, L_lo of MUT1's gk/cedge member; form B's L*;
   and kappa. Every window does hold forced values, but the windows are wide enough that random windows and random
   alphabets are hit as often or more often. Surplus bits run from **−2.2 to −4.5**, against a 10-bit line that no
   window of card width could reach (Lean-certified caps). The closest thing to a derivation is g* = a0. a0 is the
   simplest value in the g* window on both footings (natural scale), but that window spans 0.41–0.44 dex
   (6.9e-11 to 1.9e-10 m/s²), and a random window that wide catches a simplest-form value 13–31 % of the time.
2. **The shape search found zero-fitted-constant screens that keep MUT1's card, on alt only.** With the switch at
   g* = a0, the hi branch is erf(w = 1) at **2 × the Sun's MOND radius** (14.5 kAU) and the lo branch is a step at
   **Z × Pal 4's MOND radius** (35.2 pc, Z = sqrt(32π/3)). This reads **11 / 4 / 2 / 0 on alt: ZERO-FIT MEMBER
   BEATS FORM B**. Two logramp variants also beat form B. On canonical the same expressions read 10 / 5 / 2 / 0:
   G2's S4 and EXT fall just below the canonical band (1.1506 and 1.1500 against 1.1614–1.1814). No forced hi
   branch passes G1–G3 on canonical, so **canonical: TIES** (20 zero-fit members at 10 / 5 / 2 / 0).
3. **The alt win is not a derivation, and it is fragile.**
   - It uses the Sun's mass and Pal 4's mass as universal lengths: every wide binary gets the Sun's r_M, and every
     low-field system, SPARC galaxies included, gets Pal 4's. The forced forms that use each body's own r_M
     (gamma = 1/2) never passed, and the lo branch with gamma = 1/2 sends SPARC past LMAX.
   - It was picked from 540 forced hi options × 27 forced lo options. 3 hi options passed on alt and 0 on canonical,
     about 7.5 bits of selection spent.
   - Multiplying the hi length by 1.1 drops the erf member to 10 / 5 / 2.

   So it removes the screen's fitted numbers on one footing at the price of a choice among many forced candidates.
   Whole-model fitted count on alt: 2 (kappa, 5.41) against form B's 3 and MUT1's 6–8.

## Windows (where MUT1's 17-word row stays unchanged; all other constants held)

| constant | value | canonical window | alt window |
|---|---|---|---|
| M_ERF g* | 1e-10 m/s² | 6.93e-11 – 1.90e-10 (0.437 dex) | 7.34e-11 – 1.90e-10 (0.412 dex) |
| M_ERF L_hi (erf) | 11.74 kAU | 10.31 – 13.17 kAU (0.106 dex) | 11.56 – 13.85 kAU (0.078 dex) |
| M_ERF w | 1.230 | 1.050 – 1.370 (0.116 dex) | 1.204 – 1.312 (0.037 dex) |
| M_ERF L_lo | 49.99 pc | 24.9 – 271 pc (1.038 dex) | 24.9 – 271 pc (1.038 dex) |
| M_GK g* | 1e-10 m/s² | 6.93e-11 – 1.90e-10 | 7.34e-11 – 1.90e-10 |
| M_GK L_gk | 12.66 kAU | 11.37 – 12.75 kAU (0.050 dex; fitted value 0.003 dex from the edge) | 12.48 – 13.51 kAU (0.034 dex) |
| M_GK L_ce (x (M/Msun)^(1/6)) | 2.27 kAU | ≤ 6.35 kAU (open below the 2-dex scan) | ≤ 4.34 kAU (open below) |
| M_GK m (cedge) | 7.326 | 5.78 – ≥ 11.6 (open at the range edge) | same |
| M_GK L_lo | 88.94 pc | 32.2 – 269 pc (0.922 dex) | same |
| FORM B L* | 25 pc | 21.8 – 270.5 pc (1.094 dex) | 22.9 – 270.5 pc (1.072 dex) |
| kappa | 1/2 | card: zero width (D2: the grader fixes a0), read on BK1's a0 window, kappa ∈ [0.30, 0.70] | same |

What sets the window edges:
- **g***: the wide binaries' field (1.9e-10) and Pal 4's highest field (6.9e-11 / 7.3e-11).
- **lo lengths and L***: G6 (Pal 4, about 22–25 pc) below, and LMAX (G12/G16) above.
- **Body lengths**: G1/G2 on both sides. They are the narrow ones, 0.03–0.12 dex.

## Per-constant reading (best tier; surplus bits = −log2(p_max × multiplicity), multiplicity 22)

| constant | simplest landings (physics notation) | bits canonical / alt | word |
|---|---|---|---|
| g* (both members) | **a0** (natural scale) | −2.2 to −2.7 / −2.3 to −2.6 | NUMEROLOGY-LEVEL ×2 |
| M_ERF L_hi | mixed cosmological forms, e.g. sqrt(H0 M_sun/(c ρ_DE)); not r_M or r_e | −2.90 / −4.18 | NUMEROLOGY-LEVEL |
| M_ERF w | Ω_Λ^(−1/2) = 1.208 | −3.61 / −2.37 | NUMEROLOGY-LEVEL |
| M_ERF L_lo, M_GK L_lo, FORM B L* | 5, Z or 7 × sqrt(G M_Pal4/a0) (33–47 pc); 7 × sqrt(G M_Pal4/g_e) | −4.46 / −4.46 (every random window is hit) | NUMEROLOGY-LEVEL ×3 |
| M_GK L_gk | sqrt(c Λ M_sun/(H0 ρ_c)); sqrt(G M_sun g_e)/a0 | −3.88 / −3.79 | NUMEROLOGY-LEVEL |
| M_GK L_ce | r_e(Sun) = sqrt(G M_sun/g_e) (canonical); sqrt(G M_sun/(cH0)) (alt) | −4.46 / −4.46 | NUMEROLOGY-LEVEL |
| M_GK m | 7, Z | −4.46 / −4.46 | NUMEROLOGY-LEVEL |
| kappa | 1/2, 1/3, 1/π | −4.46 / −4.46 | NUMEROLOGY-LEVEL |

Gates:
- **A** fails everywhere.
- **B** passes everywhere.
- **C** (theory scale plus a second independent window):
  - passes for the lo lengths. The same sqrt(G M_Pal4/a0) family lands in all three lo windows, but those windows
    share one edge pair (G6 to LMAX), so they are not strongly independent.
  - passes for L_ce, m and kappa by their pure-number or r_e forms.
  - fails for g*: a0 lands in no second place.
  - fails for the body lengths: the simplest landing is not r_M or r_e.

kappa = 1/2 is the bare integer 2 of 5.79 = 2·sqrt(8π/3). The only identity the record has for it,
kappa = 1/(1+ε) (K1_CMB), gives 1 at ε = 0, not 1/2. the 12-09 kappa combinator and BK1 reached the same reading.

## Shape search (zero fitted constants in the screen)

| footing | forced hi options keeping G1–G3 | forced lo options keeping G6/G12/G16 | full grades | word |
|---|---|---|---|---|
| canonical | 0 / 540 | 1 / 27 (step at Z·r_M(Pal 4) = 38.7 pc) | 20 (best 20 hi × that lo), all 10 / 5 / 2 / 0 | **TIES** |
| alt | 3 / 540 | 1 / 27 (step at Z·r_M(Pal 4) = 35.2 pc) | 3, all 11 / 4 / 2 / 0 | **ZERO-FIT MEMBER BEATS FORM B** |

**Verify-a-win.** The three members were re-graded in a fresh process after re-running MUT1's grader controls (all
pass): form B row, TSS1 A4 bins chi2, and RGT1's G1 kernel. G1 was cross-checked against RGT1's kernel template term;
the members use gamma = 0 body keys, so the two must agree, and they do.

| member (alt) | tally | G1 (× Park; RGT1 kernel) | bins chi2 (line 14.067) | S4 / EXT (band 1.1917–1.2267) | Pal 4 max S | hi L ×0.9 / ×1.1 | lo L ×0.9 / ×1.1 |
|---|---|---|---|---|---|---|---|
| erf w=1, L = 2 r_M(Sun) = 0.0702 pc ‖ step Z r_M(Pal4) = 35.2 pc | 11/4/2/0 | 0.389 (0.389) | 10.64 | 1.2169 / 1.1966 | 0 | 11/4/2 / 10/5/2 | 11/4/2 / 11/4/2 |
| logramp w=2, L = 2 r_M(Sun) ‖ same | 11/4/2/0 | 0.160 (0.160) | 12.14 | 1.2213 / 1.2041 | 0 | 10/5/2 / 10/5/2 | 11/4/2 / 11/4/2 |
| logramp w=2, L = 3 r_e(Sun) = 0.0735 pc ‖ same | 11/4/2/0 | 0.121 (0.121) | 12.49 | 1.2175 / 1.1956 | 0 | 10/5/2 / 10/5/2 | 11/4/2 / 11/4/2 |

The same expressions on canonical (L = 0.0772 / 0.0735 pc, lo 38.7 pc) all read 10 / 5 / 2 / 0. S4 comes out at
1.1506–1.1588, below the band 1.1614–1.1814 (EXT 1.1500–1.1625), so G2 fails. One canonical logramp at 0.9 × 2 r_M
reads 11 / 4 / 2, but that multiplier is not forced.

## Controls (all PASS; `CONTROLS.md`)

- **K0**: the a0 kernel is re-found: c·sqrt(G ρ_c)/2 = cH0/Z (alt) and c·sqrt(G ρ_DE)/2 (canonical) are among the
  simplest landings in a0 ± 5 %. Z is found inside 5.79 ± 5 %.
- **K1**: the plant π·sqrt(G M_sun/a0) lands on both footings.
- **MUTATE**: with G's dimension made wrong, the G-forms and the plant are lost, and a gap window reads NO LANDING.
- **Grader**: form B reads 10 / 5 / 2 / 0 on both footings.
- **Lean**: `HFX1.lean` exits 0; `HFX1_MUTATE.lean` (one alt word planted as FORCED) exits 1.

## Against the by-hand guess

Every per-constant word matched the guess (NUMEROLOGY-LEVEL, with g* = a0 the natural scale). The guess gave the
shape search a 40 % chance of TIES or BEATS on at least one footing. It got both: TIES on canonical and BEATS on alt.
As expected, only the fixed length built from Pal 4's mass worked in the lo branch.

## Proven vs assumed vs not claimed

- **Proven**, within this alphabet and complexity: no fitted constant of the best model is a forced constant at the
  10-bit line; at these window widths none could be. A forced zero-fit screen reaches 11 / 4 / 2 / 0 on alt under
  MUT1's grader, re-graded from a fresh process.
- **Assumed**: MUT1's grader and its frozen lines; windows are read one constant at a time, so joint windows may
  differ; islands beyond the first edge were not searched.
- **Not claimed**: that the zero-fit screen is physical or derived. Its scales are two specific bodies' MOND radii
  used as universal lengths, chosen from 14,580 forced combinations, and it fails G2 on canonical.

## Suggested next step

Check the canonical/alt split. It comes down to G2's S4/EXT sitting about 1 % below the canonical band, so first
confirm which footing the record treats as primary for G2 before reading anything into the alt-only win.
