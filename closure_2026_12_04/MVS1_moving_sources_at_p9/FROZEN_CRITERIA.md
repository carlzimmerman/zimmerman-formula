# MVS1 frozen criteria: which passing rows rest on a static solution, and does the answer change for a moving source

2026-12-04. Written and committed alone, before INVENTORY.md, before any script and before any number of this lane.
While reading the record to choose the calculation, order-of-magnitude estimates were made by hand (no script was run);
none of them is a result, and every graded number comes from `mvs1.py`. Information only: this lane changes no gate word
and adopts nothing; what follows from any `CHANGED BY MOTION` is the owner's decision. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

## 1. Rows examined, footings

G1 (Sun's quadrupole Q2), G2 (wide-binary prediction), G3 (PPN gamma, beta and the planetary anomaly), G6 (outer
globulars), G9 (preferred-frame alpha1, alpha2), G12 (Gaia DR4 Milky Way curve), as worded in
`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` (rows G1-G3, G6, G9, G12). Each on
canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10 m/s^2), never pooled. Footing enters through: the ambient
phantom at the Sun (0.0447 / 0.0514 Msun/pc^3; AC15 `grade.py` FOOT, V3X FROZEN_CRITERIA:79), the L* floor
(21.68 / 22.85 pc) and C6's 24 pc, and the globulars' ambient (the law's phantom of the Milky Way at each cluster's R_GC
with D10's E_mid M_b = 6e10 Msun and the footing's a0).

## 2. What "rests on a static solution" means (filled in INVENTORY.md, per row)

For each row: the file and line where the row's deciding number is computed; the value of mu_K used there; whether the
source moves in that solution. "Static" = the source is at rest in the khronon frame (sigma-bar = 0, omega = 0).

## 3. Readings (the record does not fix them; each is carried, none preferred)

- **Frame.** F-own: the source is at rest in its own clock (the record's static solutions; FN1's "the Sun is at rest in
  the khronon frame", listed there as asserted). F-R3: the source moves through the standing clock of the system whose
  rule-6 R_3 contains it (for the Sun, the wide binaries and the outer globulars: the Milky Way's; JDB1 finds a star has
  no R_3 of its own). For the Milky Way itself (G12) the two coincide (its own R_3, 99.49 / 99.45 kpc).
- **Operator inside R_3.** op: mu_K = 1e9 per Mpc acts in the khronon's operator, chi = k^2/(K M + G k^2) + mu_K^2/K
  (KSC1's reading). free: inside R_3 the khronon obeys the mu_K = 0 operator (the setting of every static row's number
  and of MS3).
- **Rule-held (beside, never graded):** rule 6 makes the cold component inside R_3 the law's static halo by rule; under
  it no row can change by motion. Printed beside every row as `UNCHANGED BY RULE`.

Speeds (stated, not data): Sun through the Milky Way's clock u = 229.8 km/s (V_c as stated in JDB1); MS3's 220 and
369 km/s beside. Wide-binary centre of mass: 229.8 km/s (beside 220, 369); relative orbit sqrt(G M_tot / s). Outer
globulars: u = 50, 100, 200, 300 km/s (illustrative; the cell word must be the same at all four, else FRAGILE).
Planets: circular speed. The khronon is assumed at rest in the Milky Way's static frame (a potential flow cannot
co-rotate with the disc).

## 4. The calculation (`mvs1.py`, one process)

**Part A, sympy, from the record's quadratic action** (KSC1 `ksc1_symbolic.py` lines 126-137, the plane-wave Hermitian
form in (dphi, dsig, dP_long), with source -rho_b dphi added), on a uniform background (rho, M, G = gamma_L Theta,
mu_K), a point mass in uniform motion: rho_b(k, omega) proportional to delta(omega - k.u).
- A1: solve for dphi(k, omega). Expected (stated before the code) fluid form
  dphi = -(K rho_b / k^2) (omega^2 - rho k^2/chi) / (omega^2 - rho k^2/chi + K rho); its pole is KSC1's dispersion
  omega^2 = rho (k^2/chi - K). Equivalently the non-Newtonian part is
  dphi_x = K^2 rho_b rho / (k^2 (omega^2 - rho V(k) k^2)), V = 1/chi - K/k^2.
- A2: omega = k.u with V constant: dphi_x = -K^2 rho_b / (V k^2 (k_perp^2 + (1 - Mach^2) k_par^2)), Mach = u / v,
  v^2 = rho V. Closed forms, in units of the static hedgehog acceleration g_s = G K M_b / (2 V): abeam (perpendicular to
  u, through the source) 2/(1 + sqrt(1 - Mach^2)) for Mach < 1, continued with the retarded prescription to 2/Mach^2 for
  Mach > 1; on the axis -ln(1 - Mach^2)/Mach^2 for Mach < 1. For Mach > 1: the Mach cone of half-angle asin(1/Mach)
  downstream, charge density K M_b c_e / (2 pi V sqrt(c_e^2 T^2 - r_perp^2)) inside it (c_e = (Mach^2 - 1)^(-1/2), T the
  distance downstream), none upstream; line density lambda(T) = K M_b T / (V (Mach^2 - 1)).
- A3: at P9 on the Jeans branch (k < mu_K, where V < 0) the denominator omega^2 + rho K (1 - k^2/mu_K^2) has no real
  zero: no propagating mode; the moving response there is the pressureless one (A2's Mach -> infinity form).

**Part B, numbers.**
- Phase speeds v(k) = sqrt(rho V(k)) at k = 1/s for every separation the rows use (1, 1.524, 9.58, 30 AU; 20 kAU =
  0.097 pc and 0.1 pc; each globular's r_h,l), on: the Sun's own static hedgehog rho = |Phi_N| / gamma_L (F-own,
  KSC1's cross-check), the Galactic ambient at the Sun, the Milky Way phantom at each cluster (M - 1 bracketed in
  [0, (1 + 1/x_e)^2 - 1], the larger v reported). mu_K = 0 and P9. Mach numbers for every speed in section 3. Where V < 0
  the entry reads "dust branch".
- Linear validity (KSC1's classical criterion, its RESULT.md:129-136): ratio GM/(s max(u^2, v^2)) at each separation;
  the nonlinear radius r_nl = GM/max(u^2, v^2).
- The moving response at the rows' separations (F-R3): the wake as a line mass lambda(T) on T in [R_c, L_w] behind the
  source, R_c = 2 R_A (R_A = 2GM/u^2, MS3's excision), L_w = u x 230 Myr (beside: u x 1 Gyr); the relative
  acceleration (body minus source) on a sphere of radius s, max over angle; its l = 2 part (Q_eff = max |a_2| / s, as
  AC15 `grade.py` lines 99-124); the alpha2-equivalent at 1 AU = max |a_2| / ((G M / r^2)(u/c)^2). A factor-2 bracket
  [0.5, 2] is printed on every wake number (nonlinear column line mass against linear).
- The nonlinear core (r < R_c) bound: core mass m = min(Bernoulli cap, supply). Cap = AC15's
  4 pi Mach^2 (r_in^2/4 + r_in^3/6) rho0 R_A^3 (`grade.py` line 82) with Mach^2 = u^2 / c^2, c^2 = rho0 / chi_inf,
  chi_inf = 1/gamma_L (free) or 1/gamma_L + mu_K^2/K (op). Supply = Hoyle-Lyttleton 4 pi G^2 M^2 rho0 t / u^3 with
  t = 4.57 Gyr (beside: 230 Myr). Bounds at a body at r: monopole G m / r^2 (the record grader's convention: AC15 counts
  the core cap in l = 0) and, beside, l >= 2 only: 3 G m R_c^2 / r^4.
- Static comparison numbers (the rows' deciding numbers, read not recomputed): G1 Q2 1.86e-34 / 1.58e-34 s^-2
  (3.58e-8 / 3.04e-8 of Park 5.2e-27); G2 gamma_v - 1 = 8.1e-6; G3 Mars 0.173 (24 pc) of 1.4e-15 m/s^2, Saturn 0.035 of
  7.0e-15, Earth 0.028 of 8.7e-15; G6 sigma boost over Newton at L* 24 pc: Pal 4 1.28 / 0.97, Pal 14 0.90 / 0.56
  (D10 README:30-32, canonical); G9 alpha2-equivalent 4.1e-14 at 1 AU (C8:75), line 2.4e-7. The static P9-op solution
  (JDB1 Case A, extra G M mu_K^2 / 2) is printed beside.

## 5. Known answers (must pass before any word is printed; else every word reads NO VERDICT)

- **KA1 (record's L2 and dispersion):** A1's solution equals the fluid form (sympy residual 0) and its pole equals
  omega^2 = rho (k^2/chi - K) (KSC1 KA3).
- **KA2 (static limit, u -> 0):** omega = 0 gives (a) at mu_K = 0, M = 1, G = K L*^2/2: U_N = K (L*^2 k^2 + 2) /
  (L*^2 k^4) (X15 README:44, S0-5; residual 0); (b) the static hedgehog acceleration G M / L*^2 from A2 at Mach = 0;
  (c) at P9, M = 1: JDB1's extra inward acceleration G M mu_K^2 / 2 = 6.97e-8 m/s^2 (JDB1 RESULT:63), within 1 %.
- **KA3 (the record's moving result in its own setting):** X15 S0-5 / CQ2 V3S-MOVE (X15 README:46-50, CQ2
  SEALED_PREDICTION:15): at rho -> 0 with omega != 0, dphi = -K rho_b / k^2 exactly (no hedgehog), while omega -> 0 first
  keeps the hedgehog (the limits do not commute). Also shown: this holds for every mu_K.
- **KA4 (pressureless limit and drag):** as Mach -> infinity, lambda(T) -> 4 pi G M rho T / u^2 (to 1/Mach^2), zero
  upstream, and the drag on the source G M integral of lambda / T^2 dT equals X15 step 3c's form 4 pi G GM rho lnLambda /
  w^2 (X15 README:136-137, 172 A1).
- **KA5 (KSC1's phase speeds):** at 1 AU on the Sun's own hedgehog, mu_K = 0: 29.8 km/s; P9: 1.8 m/s; at 30 AU, P9:
  0.32 m/s (KSC1 RESULT:48-50, 61-62). Line: within 10 %.
- **KA6 (the record's moving-Sun grader, mu_K = 0):** the AC15 core cap alone, over AC15's 12 cells, gives max G1 Earth
  and G1 Mars between 0.80 and 1.05 of AC15's tabulated ABSORB / REFLECT medium q values 4.2e-4 and 1.2e-3 (AC15
  README:36-37; the flow adds the rest).
- **C-CONE (second route):** for Mach = 2 and 10, a direct quadrature of the Mach-cone charge density gives the abeam
  acceleration within 1 % of the closed form 2/Mach^2 (L_w = 1e4 s).

## 6. Twins (each must fail a known answer or change a word; else the run reads NO VERDICT)

- **T1:** the sign of the omega^2 term flipped in the response used for the numbers. Must fail KA4 (charge upstream; no
  cone).
- **T2:** mu_K multiplied by 1e3. Must fail KA5.

## 7. Cell words, and the row's word

For each row, footing and action cell (frame x operator), the first rule that applies:
1. **ALREADY MOVING**: the record has a moving-source solution (linear or nonlinear) for the row's quantity in the
   cell's frame, at the cell's operator (mu_K <= 0.1 per Mpc counts as free; op counts only if this lane's algebra shows
   the record's result independent of mu_K), and every region it does not cover (a nonlinear core under a linear
   solution; ambient rho0 > 0 under a rho_tau = 0 solution) is bounded here at <= 1e-2 of the row's line. The record's
   word is carried.
2. **CHANGED BY MOTION** / **STATIC ONLY, UNCHANGED BY MOTION** (computed): this lane computes the moving number with
   linear validity ratio <= 0.1 at the row's separation and the core bounded at <= 1e-2 of the line. CHANGED if the
   moving number differs from the row's static deciding number by more than a factor 2 (either way, the factor-2
   bracket included) or lies on the other side of the row's line; else UNCHANGED. A CHANGED prints the number and
   whether the row's word would change.
3. **STATIC ONLY, UNCHANGED BY MOTION** (argument): F-own, the row's quantity is the field of a source whose density is
   stationary in the clock's frame, and every moving body's own response is below 1e-2 of the line with its validity
   ratio <= 0.1 outside the body (a test-body argument).
4. **STATIC ONLY, MOTION NOT TESTED**: otherwise; the missing piece is named.

The row's word per footing: CHANGED BY MOTION if any cell is; else MOTION NOT TESTED if any cell is; else ALREADY MOVING
if any cell is; else STATIC ONLY, UNCHANGED BY MOTION. Every cell's word is printed. Where the 229.8 km/s word differs
from the 220 / 369 km/s word, or among the globulars' speeds, the row is flagged FRAGILE. Any `CHANGED BY MOTION` or
`MOTION NOT TESTED` goes at the very top of RESULT.md.

## 8. Discipline

Light compute: one process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB; `memory_pressure | tail -1` read
before each run, go if free >= 20 %. No network, no fetch. DEPARTURES.md append-only. No word "confirms", "supports",
"rules out", "closes" or "proves" about a theory. The release-day folder under `dr4_push_2026_11_05/` is not read; G12's
numbers are quoted through TABLE.md and GTL1.
