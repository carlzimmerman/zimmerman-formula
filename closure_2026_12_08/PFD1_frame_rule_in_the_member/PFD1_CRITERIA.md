# PFD1 frozen criteria: does SEF2's member itself select the frame rule PF? (with the clock charge taken locally)

Written 2026-12-09, before any PFD1 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in reply
to the offer of a lane that derives the frame rule for this member.

Information only: adopts nothing and changes no gate word or tally. Carl's decision 2026-12-09c (the 92-cell window)
stands unless Carl changes it. kappa = 1/2, 5.41 and ell are FITTED. Footings are never pooled. No particle. No fetch.

## Not blind

Read before writing:
- HFR1's RESULT. Under PF the 92 cells hold, the signature is delta = C_sat (v/300 km/s)^2 / lambda_s, and PF's window
  is 187 cells.
- KFR1 (F-own, F-gal, F-cos, L2, F1, E1) and XFI1 Stage A.
- SFR1's RESULT and A4 code. rho~ is the clock's charge: the law's (filtered) phantom density, a local quantity. It is
  positive around an isolated star (B1: 7.4e-29 to 8.2e-26 s^-2) and negative only in external-field lobes. Its band
  minimum, rho~_min = -2.59e-28 / -2.92e-28 s^-2, was taken at 4 to 12 ell around the Sun in the Galactic field (B2).
- A by-hand elimination, done before this file. From the member's per-mode L = -Phi^2 + kappa_F (Phi - xi')^2 - V xi^2
  + 2 rho Phi, eliminating Phi gives the clock's mode equation

      K (xi'' - rho') = -V xi,   K = kappa_F / (1 - kappa_F)

  A static source leaves xi = 0, so the clock stands. With V -> 0, xi' -> rho and A -> 0, so the clock falls freely.

## Defect found while writing (stated here, graded in information iv)

MSP1, MSB1 and HFR1 froze "rho~ = the band's rho~_min" as a constant at every k. That is right at the Sun's and the
binaries' scale, which is where it was measured. It is wrong at galaxy scales, where the charge is the galaxy's own.

So MSB1's galaxy "zero crossing" (0.8 to 2.5 kpc) and the galaxy cut behind Carl's 92-cell decision rest on the Sun's
lobe charge applied to galaxies. The planet and binary rows are unaffected. PFD1 uses each system's own charge, and
re-runs the galaxy rows as information (iv). The earlier RESULTs are not edited. A correction note may follow on Carl's
word.

## 1. Question

Within the member, do the three parts of PF follow?
- **D (no drag).** A body moving uniformly through a standing clock has a stationary, decaying linear solution in the
  clock frame at infinity. The body moves through the clock, at linear order; it does not take the clock with it.
- **S (standing host).** A host at rest in its surroundings holds its clock at rest. The static solution xi = 0 is
  stable, and the clock relaxes to it well within the host's age.
- **F (falling clock).** Where the background charge vanishes, the clock's long-wavelength mode falls freely (A = 0)
  with the matter around it. So an isolated galaxy is at rest in its own clock.

## 2. The charge, per system (frozen)

For an isolated mass M under the law, the charge at radius r is

    rho~_h(r) = 2 lambda_h(y) G M / r^3,   lambda_h = -y dnu/dy > 0,   y = G M / (r^2 a0)

with nu = 1/2 + sqrt(1/4 + 1/y). This is minus the divergence of (nu - 1) g_N; KP1 checks it. It is mapped to mode k
as rho~(k) = rho~_h(1/k).

| system | M_b | where |
|---|---|---|
| Sun and binaries | — | rho~_min, the band value, as before |
| Milky Way (host) | 6e10 Msun | r = 8, 30, 100 kpc |
| isolated galaxy | 1e10 Msun | |
| satellite | 1e9 Msun | its own isolated charge; the external-field lobe is information only |

Each footing uses its own a0. V(k) = rho~(k) + lambda_s c^2 k^2, and K is as in MSB1 at that k.

## 3. Items, rows and words

**D, per cell, at each graded speed.** Graded speeds:
- the Sun and binaries at 229.8 km/s, with rho~_min;
- satellites at 150 and 300 km/s, with their own charge.

The test is s(k) = V / (K k^2 v^2), on each system's k range (MSP1's grid for the Sun and binaries; MSB1's for the
satellites). No real resonance means s(k) is never in (0, 1).

| D word | condition |
|---|---|
| **FOLLOWS** | no real resonance anywhere: subsonic, or s < 0 (bounded H1 growth, graded by SEF2) |
| **NOT DETERMINED** | otherwise: a Cherenkov wake carries momentum, and drag at second order is not excluded at linear order |

**S, per cell.** Milky Way at r = 8, 30 and 100 kpc. With k = 1/r, V_h = rho~_h(r) + lambda_s c^2 / r^2 and
t_rel = sqrt(K / V_h).

| S word | condition |
|---|---|
| **FOLLOWS** | V_h > 0 and t_rel <= 100 Myr (0.1 of a 1 Gyr host age) at all three radii |
| **CONTRADICTED** | V_h <= 0 at any radius (the static clock is unstable) |
| **NOT DETERMINED** | otherwise: t_rel too long |

**F (sympy, cell-independent).** From the mode equation:
- **(F1)** with V = 0, the general solution has A = Phi - xi' -> 0, i.e. free fall;
- **(F2)** in a homogeneous background, the charge, being the law's phantom density built from gradients of phi_N, is
  zero, so V(k -> 0) = lambda_s c^2 k^2 -> 0.

| F word | condition |
|---|---|
| **FOLLOWS WITH A CITED STEP** | F1 and F2 hold; the 1/a decay of the clock-matter relative velocity in an expanding background is cited from KFR1 F1 and XFI1, not re-derived, because no FRW lift of the member is on record |
| **CONTRADICTED** | either fails |

**Footing word, graded on the 92 cells.** A cell is derived if D and S FOLLOW there.

| footing word | condition |
|---|---|
| **PF DERIVED IN THE MEMBER UP TO A CITED STEP** | F holds, and all 92 cells are derived |
| **PF PARTLY DERIVED** | F holds, and some cells are derived; the count is printed |
| **PF NOT DERIVED** | F holds and no cell is derived, or F is CONTRADICTED |
| **NOT EVALUABLE** | a control fails |

## 4. Information, pre-registered (not graded)

- **(i)** The D and S counts on all 660 cells, and the lowest lambda_s where both follow.
- **(ii)** t_rel at 8 kpc across the window, and which term dominates V_h there (charge or gradient).
- **(iii)** The satellite in the Milky Way's field at 50 and 100 kpc. Where the external-field lobe makes its charge
  negative (SFR1 A4's Pi formula), the sign and the size of the region.
- **(iv)** Galaxy rows re-run with each system's own charge, using MSB1's machinery with V(k) per system:
  - **MSB1's galaxy row:** 600 km/s at 1 to 30 kpc, M 1e10;
  - **HFR1's rows:** HG-iso at 0.81 km/s, M 1e10; HG-sat at 150 and 300 km/s, 0.3 to 3 kpc, M 1e9.

  Printed for both:
  - pass counts on the 92 and 660 cells, and the windows they imply at CMB-frame speeds (MSB1) and under PF (HFR1);
  - HFR1's C_sat recomputed, with the ONE FORMULA test as frozen there.

## 5. Controls (a failed control makes the word NOT EVALUABLE)

- **KP1:** rho~_h formula against a numeric divergence of (nu - 1) g_N at 10 radii per system, to 1e-6 relative.
- **KP2:** lambda_h(y) > 0 for y in [1e-6, 1e6] (200 points). This reproduces SFR1 B1's isolated positivity.
- **KP3:** with V(k) = rho~_min constant, the new code reproduces MSB1's B and HFR1's B on 3 cells per footing, to 1e-6.
- **KP4 (sympy):** the mode equation K(xi'' - rho') = -V xi follows from the member's per-mode L. Its stationary
  moving-source solution gives 1 + R, MSP1's KM2.
- **KP5:** v = 0 gives B = 1 exactly with the per-system V.

## 6. MUTATE and Lean

- **MUTATE:** the host charge's sign is flipped (rho~_h -> -rho~_h). S must then read CONTRADICTED on every cell
  where the charge term dominates V_h. The footing word must not be PF DERIVED. If it is, that is stated, not
  repaired. Own output files.
- **Lean:** `PFD1.lean` re-derives each footing's word from (F holds, cells derived, 92). It must exit 0.
  `PFD1_MUTATE.lean` claims another word and must exit 1.

## 7. By hand, before any number

- **Milky Way at 8 kpc:** y ≈ 1.4, lambda_h ≈ 0.37, rho~_h ≈ 3.7e-31 s^-2.
  - At lambda_s = 3.16e-5, the gradient term is about 4.6e-29 and dominates; t_rel = r / c_chi ≈ 2.6 Myr.
  - At lambda_s = 1e-12, the charge holds the clock with t_rel ≈ sqrt(0.31 / 3.7e-31) ≈ 29 Myr.

  So S FOLLOWS on every cell, with V_h > 0 because the isolated charge is positive.
- **D:** on the 92 cells c_chi >= about 3,000 km/s, so all speeds are subsonic and D FOLLOWS.
- **F:** F1 and F2 should hold.
- **Guess:** PF DERIVED IN THE MEMBER UP TO A CITED STEP on both footings, 92 of 92.
- **(iii):** satellites at 50 to 100 kpc sit in an external field of about 0.1 to 0.3 a0. A negative lobe exists in
  their outskirts, as in SFR1 A4.
- **(iv):** with positive galaxy charge, MSB1's galaxy cut moves down, and the binaries then set the window.
  - CMB-frame window: about lambda_s >= 1.78e-6 (about 237 cells).
  - PF window: about lambda_s >= 1e-6. Satellites at 300 km/s go subsonic for c_chi > 300 km/s, i.e.
    lambda_s ≳ 3e-7, so binaries at 229.8 km/s (cut 5.6e-7) set it.
  - C_sat: smaller than HFR1's where the charge term competes at 1 kpc. Still ONE FORMULA at large lambda_s.

## 8. What PFD1 does not do

- No FRW lift of the member. The cosmic 1/a decay is cited.
- No nonlinear solve. The charge is the isolated law's, mapped to k by k = 1/r.
- No initial-condition history. S says the clock relaxes to standing within 100 Myr; it does not say how the host
  formed.
- No G row changes. Information (iv) is for Carl's decision on the window.
