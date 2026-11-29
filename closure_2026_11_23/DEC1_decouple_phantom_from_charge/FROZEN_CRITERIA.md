# DEC1 FROZEN CRITERIA: decouple the law's phantom from the conserved charge beyond the supply (2026-11-23)

Scratch THEORY lane, untracked; no commit, no push, no download, no edit of an existing file; nothing written outside
this folder. CPU only, nice -n 19, < 2 GB, < 2 h, deterministic, `python3 -I -B`. Written after INVENTORY.md and before
any script or number of this lane. Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded separately, never pooled. kappa = 1/2 FITTED; not theory
closed. Adopts nothing; any adoption is the owner's.

Disclosure (not blind). Before freezing I read: EQUATIONS_IN_ORDER sections 0-8, THEORY_ASSEMBLED_2026-11-10, NDT1 RESULT
(and the KiDS block and supply tables of ndt1_numbers.py), HRE1 RESULT, SHP1 RESULT and shp1.py's loader and R1, PD1
RESULT, the form B decision file, X6 README, MBS1 RESULT (escape table), PAY2 / HYF1 / JNC1 / SRJ2 heads, the memory
notes on HY1 and form B, and prep_2026/gw170817_check (RESULT and script). By hand before writing: (i) for photons
(conformally invariant) only the conformal class of the matter metric matters, so a conformal field part never lenses,
and a lens-seeing field part must change the photon cone relative to the graviton cone by the same function; (ii) a
field part that does not depend on the local charge double counts wherever charge is present; (iii) the khronon's P
stays slaved to the Einstein-frame field beyond the supply, so its own charge is still demanded there (HRE1 (c)).

## 1. Base, units, cells

Newtonian, static, spherical, point-mass baryons. X_law(x) = (sqrt(1+4x^2)-1)/2, x = r/r_M, r_M = sqrt(G M_b/a0);
law S: g = g_N/2 + sqrt(g_N^2/4 + a0 g_N). Supply S1 = CLA2's medians as carried in NDT1 (D per footing at log M_b 9.4 /
10.45, z 0 / 0.3, k 2 / 3, log-interpolated in mass and clamped outside, exactly NDT1's Dsup); S = D X_law(x_k) with x_k
from RRG1's rows (read-only, as NDT1); the supplied radius x_s = sqrt(S^2 + S) (X_law(x_s) = S). Inside x_s the charge
fills the law unscaled (the record's layout). KiDS: QX5's lensing() loader (59 points) and PD1's line, transcribed as in
NDT1. SPARC: SHP1's loader (Upsilon_disk 0.5, bulge 0.7, Lelli+2017 cuts) and SHP1's R1 bins.

## 2. Classes (each gets a construct reading and a rows reading)

- **D-a** law from J(Y) / an AQUAL-type field acting on baryons; cold dust from K(Q) as a separate component.
  Readings: Da-beside (the dust gravitates on top of the law of the baryons) and Da-total (law of the total: the dust is
  a source of the law, g = law(g_N,b + g_N,d)). Dust amount: the record's delivery, M_d(<r) = f_d min(X_law(x), S) M_b,
  f_d = 1 graded (S1 fills the law inside x_s); f_d,max (largest f_d on a 0.005 grid that passes SHP1 R1) reported.
- **D-b** charge is the Poisson source inside the supplied region; beyond it the law's phantom is a field effect.
- **D-c** saturation: phantom = min(demand L, charge N) as charge; the rest, (L - N)_+, as field; dynamics sees
  max(L, N).
  In the static spherical cells D-b and D-c give the same profiles; they differ only in the key. Each is graded in
  two matter-metric branches: **conformal** (matter on A^2 g: lensing sees only Einstein-frame energy, so lensing mass
  = 1 + min(X_law, S); dynamics = law) and **disformal** (TeVeS-type, lensing = dynamics = law; the photon cone differs
  from the graviton cone by the field part). The **Einstein-frame reading** (the field part beyond the supply is
  gravitating energy) is ALREADY CLOSED if it is MBS1 D1 / CBK1 (created energy, EXCLUDED BY DESI); no computation.

## 3. Construct tests (sympy residuals stated; Lean for the identities)

- **C1 key.** Keyless field: a field part F that does not depend on the local charge N cannot give total = L both at
  N = 0 and at N = L unless L = 0 (Lean). If the class needs F to depend on N (or on depth or place) to stay counted
  once, its key is own charge / depth / place, which are closed (MBS1 R1 / R8) -> NOT CONSTRUCTIBLE (CLOSED KEY).
- **C2 Bianchi.** A coupling switched by a non-dynamical key Theta(x), Theta L_P: sympy 1-D static check that the
  stress divergence is -L_P dTheta/dx; nonzero where L_P != 0 at the switch -> NOT CONSTRUCTIBLE (BIANCHI) unless Theta
  is a dynamical field (then it is the record's switch class: HE1 / DSW1).
- **C3 edge.** Beyond x_s the khronon's P stays slaved to the Einstein-frame field (HRE1 (c)); sympy: the polarization
  charge K-weighted Q_P(<r) = r^2 g/(1+g) (G = a0 = M_b = 1) grows beyond x_s for g = (1+S)/r^2 -> charge demanded
  beyond the supply regardless of the field part -> the HRE1 edge stays (EDGE REMAINS). Reported: Q_P(x_ta) - S per
  KiDS cell.
- Class construct word: CONSTRUCTIBLE only if C1, C2, C3 all clear; else NOT CONSTRUCTIBLE (first failing test).

## 4. Rows (graded as rules, both footings)

| row | statistic | line |
|---|---|---|
| R-SPARC | SHP1 R1: median delta = log10(g_obs / g_pred) per log10 x bin, n >= 20 graded | worst abs <= 0.10 dex |
| R-KiDS | PD1 P2: log10(lensing g_pred / law) on 59 points, every z / k cell of S1 | all abs <= 0.05 in a cell = cell PASS; row PASS if every cell passes, FAIL if every cell fails, else SPLIT |
| R-GW | photon - graviton delay from the field part only: Delta_t = (1/c) Int (1/sqrt(1-B) - 1) dl, dB/dr = -4 g_f/c^2, B(R_void) = 0; g_f = law - G M_b (1+S)/r^2 beyond R_s, 0 inside; host NGC 4993 (M_b 1e11 Msun) exit 2 kpc -> R_void, Milky Way (6e10) entry R_void -> 8 kpc, radial, IGM 0; R_s from S1 at z 0, k 2 and 3 | FAIL if Delta_t > 10 s in the most favourable graded cell (min over k); R_void = 3 Mpc graded (the extent the field part needs for KiDS at 1-3 Mpc); 1 Mpc and 2 R_s reported; conformal branch Delta_t = 0 identically |
| R-CMB (rule 3) | carried: the field part's source (L - N)_+ vanishes on FRW (L = 0 for the falling clock); D-a carries X6 C1b growth | CARRIED, not computed |
| R-clusters | carried: N >= L gives max(L, N) = N = rule 5 (RB1, one-sided); D-a carries X6 C1b (b) FAIL | CARRIED |
| R-Solar / health / c_T | inside x_s the class is v3s's charge part | CARRIED |

Rows word per class branch: SURVIVES THE ROWS GRADED (list) if R-SPARC, R-KiDS, R-GW all pass; else FAILS AT (first
failing in the order R-SPARC, R-KiDS, R-GW).

## 5. Words

Per class: ALREADY CLOSED (lane) if a landed lane closed the same class on the same premises; else NOT CONSTRUCTIBLE
(test) if a construct test fails; else the rows word. The rows word is always reported beside it.
Lane word: the best class's word. Best = the class branch whose rows reading passes the most of R-SPARC / R-KiDS / R-GW;
ties broken by fewer construct failures; a remaining tie reports both.

## 6. Known answers (all must pass, else NO VERDICT for the row they feed)

- KA1 law-only SHP1 R1 reproduces worst graded bin 0.057 (canonical) / 0.021 (alt) within 0.001; 2700 points.
- KA2 KiDS with S = infinity: max abs shift < 1e-9 (NDT1 KA5).
- KA3 the conformal branch reproduces NDT1 T0 S1 KiDS max abs: canonical 1.40-1.49, alt 1.44-1.53 (within 0.01).
- KA4 GW: the record's setup (nu = sqrt(1 + a0/g), field everywhere, R_void 300 kpc) gives 3.5e7 s / 3.9e7 s within 5 %.
- KA5 continuity: g_f(R_s) = 0 to 1e-10 relative.
- KA6 every sympy residual 0.

## 7. MUTATE twins (each must bite)

- MT1 re-couple: D-c disformal with the field part removed (phantom = charge only): R-KiDS must flip PASS -> FAIL with
  KA3's numbers, and C3's edge stays.
- MT2 double count: keyless field (F = full law phantom, independent of N) plus the charge inside x_s: R-SPARC must FAIL.
- MT3 D-a with f_d = 0: R-SPARC must PASS.
- MT4 GW: B = 0 (conformal) gives Delta_t = 0 and R-GW PASS while the disformal branch FAILS (the row can flip).
- MT5 Lean twin (false versions of the key identities) must fail to compile.

## 8. Lean

DEC1.lean (compile from fable_independent_2026/lean_2026 with `lake env lean FILE`): saturation N + max(L-N, 0) =
max(L, N); counted once when N <= L; keyless double count (F + 0 = L and F + L = L imply L = 0); conformal invariance of
the photon cone ratio; lens extra iff cone difference ((A a - B)/(A b) = a/b iff B = 0 for A, a, b > 0). DEC1_MUTATE.lean
must fail.

## 9. Hand estimates (before any script)

- D-a ALREADY CLOSED 95 %; recomputed FAILS AT R-SPARC at f_d = 1 in both readings 90 %; f_d,max < 0.3 80 %.
- D-b NOT CONSTRUCTIBLE 85 % (key and edge); D-c NOT CONSTRUCTIBLE (CLOSED KEY) 85 %.
- Disformal branch: R-SPARC PASS 95 %, R-KiDS PASS 95 %, R-GW FAILS with Delta_t > 1e5 s at R_void = 3 Mpc 90 %.
- Conformal branch: R-GW PASS (0) 99 %, R-KiDS FAILS in every cell 95 %.
- Einstein-frame reading ALREADY CLOSED (MBS1 D1 / CBK1) 90 %.
- Lane word: NOT CONSTRUCTIBLE for the best class (D-c), whose rule FAILS AT R-KiDS (conformal) or R-GW (disformal)
  75 %.
