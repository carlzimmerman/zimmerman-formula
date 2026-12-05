# KSC1 RESULT: the strong-coupling scale of v3s's khronon scalar

Criteria `FROZEN_CRITERIA.md` (f97fb9869e), committed alone first. Departures D1-D9 in `DEPARTURES.md`. This is
information only: it changes no gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

## Word, per footing (graded at P9, the adopted stiffness; mu_K = 0 beside)

| footing | P9 (graded) | mu_K = 0 (beside) |
|---|---|---|
| **canonical** (a0 = 9.36e-11) | **NOT DECIDED** | WEAKLY COUPLED ON THE SCALES USED |
| **alt** (a0 = 1.13e-10) | **NOT DECIDED** | WEAKLY COUPLED ON THE SCALES USED |

**What is missing for P9:** the O(1) factors of the estimate, at one scale only. At 1 AU the strong-coupling length is
l_sc = 4.1-4.4e-5 m (41-44 micrometres), on B3 and on B4, both brackets and both footings. The frozen short-range
laboratory scale is 5e-5 m. So l_sc sits between l_c/10 and l_c, which is the frozen NOT DECIDED band. The D1'
power-counting cross-check gives l_sc = 5.8-6.3e-5 m, which is above 5e-5 m. Evaluated at B3's inner radius (0.8 AU,
D3), the vertex estimate is 3.9-4.1e-5 m. Every other graded pair is WEAK by many orders of magnitude, at both mu_K.
No pair reads STRONG under the primary definition.

Printed beside the word, always:
- **B1 Minkowski: the quadratic Hamiltonian of the scalar is zero and its cubic vertex is not, so the
  strong-coupling scale is zero (infinitely strongly coupled).** The exact plane-wave determinant is k^4 omega^2 / K,
  or k^2 omega^2 (k^2 + mu_K^2) / K with mu_K, so every mode has omega = 0. The cubic
  -(dD - mu_K^2 dXi1 / K) |grad dsig|^2 / 2 does not depend on the background (D1 explains the wording).
- **Far region of the isolated backgrounds:** l_sc grows as R^1.6-1.8 (mu_K = 0) and as R^1.2-1.3 (P9). At the
  outer edge of the solved backgrounds it is still only 58-64 m on B4 (R about 1 Mpc) and 217-238 m on B5 (R about
  1 Gpc). That is l_sc / R below 1e-20 everywhere.
- **Classical (D2, information):** the khronon's phase speed at the comparison scales is cm/s to m/s at P9. That is
  far below orbital speeds, so the khronon's response to an orbiting body is driven supersonically. Cubic over
  quadratic is then of order 1 (see below).

## The scale

Definition (frozen): canonically normalise the record's own quadratic action and read the explicit cubic vertex
from the record's own PN Lagrangian. The scale k_sc solves k^2 g(k) hbar^(1/2) = 1, where g is the canonical
coefficient. With V(k) from the record's operator:

    k_sc^2 = 2 rho^(3/4) |V(k_sc)|^(1/4) / hbar^(1/2),   V(k) = 1/chi - K/k^2   (= gamma_L Theta + K (M - 1)/k^2 at mu_K = 0)

Equivalently, k_sc^4 = 4 rho v / hbar, with v = sqrt(rho |V|) the phase speed. In a fluid this is the familiar
(rho c_s)^(1/4) scaling.

Selected values (lower bracket; the full table is in `ksc1_scale.out` / `.json`):

| scale used (l_c) | background, R | l_sc, mu_K = 0 (can / alt) | l_sc, P9 (can / alt) | v at k_sc, P9 |
|---|---|---|---|---|
| lab 1 m | B3, 1 AU | 3.9e-6 / 3.9e-6 m | 4.4e-5 / 4.4e-5 m | 1.8 m/s |
| lab 5e-5 m | B3 / B4, 1 AU | 3.9e-6 / 3.7e-6 m (WEAK) | **4.4e-5 / 4.1e-5 m (BETWEEN)** | 1.8-1.9 m/s |
| Solar System 0.1 x 30 AU | B3, 30 AU | 1.4e-5 m | 1.6e-4 m | 0.32 m/s |
| wide binaries 0.1 pc | B4, 0.1 pc | 1.5e-4 / 1.6e-4 m | 1.7e-3 / 1.8e-3 m | 1.3e-2 m/s |
| 0.1 L* | B4, L* | 1.2e-3 m | 1.3e-2 / 1.4e-2 m | 9e-4 m/s |
| galaxy, 0.1 x 10 kpc | B5, 10 kpc | 1.4e-4 / 1.3e-4 m | 1.6e-3 / 1.5e-3 m | 1.5e-2 m/s |
| galaxy, 0.1 x 1 Mpc | B5, 1 Mpc | 4.3e-3 / 4.1e-3 m | 4.8e-2 / 4.6e-2 m | 1.6e-4 m/s |
| cosmology 1 Mpc | B2 FRW | 6.2e-3 / 5.4e-3 m | 7.0e-2 / 6.0e-2 m | 1e-4 m/s |

- The energy of a khronon quantum at k_sc, E_sc = hbar |omega(k_sc)|, runs from 5e-6 eV (1 AU, mu_K = 0) down to
  1e-18 eV (FRW, P9).
- Why P9 moves l_sc up about tenfold: at P9 the dust term makes the medium far softer. V(k) goes from gamma_L Theta
  to about K / mu_K^2 for k >> mu_K. That is a factor of about 3e8 at Theta = 1. The phase speed drops from |Phi_N|^(1/2)
  (29.8 km/s at 1 AU, V3X's hedgehog speed; line 137 there gives 33 km/s at 0.8 AU) to (4 pi G rho)^(1/2) / mu_K
  = 1.8 m/s.
- Every graded k_sc is far above mu_K = 3.2e-14 / m, so no graded row lies on the Jeans branch.

## Vertices (exact sympy from the record's Lagrangian, `ksc1_symbolic.out`)

- **V1 (Galilean):** -(dD - mu_K^2 dXi1 / K) |grad dsig|^2 / 2 = -(delta rho_tot) |grad dsig|^2 / 2, exactly. It comes
  from |grad sigma|^2 / 2 inside Xi (V3X FROZEN_CRITERIA line 93), and it is the vertex that sets l_sc everywhere
  graded.
- **V2 (Pi^6 stiffness):** -(gamma_L / 6)(f'''(q) / b) dD^3. It is zero wherever q >= 1, which covers every graded
  point. It is active only inside the blend's layer (far region).
- **W's cubic:** power-counted it is below 1e-54 of V1 at every graded point.
- **The quadratic part** equals the record's L2 (residual 0). Its plane-wave determinant gives
  omega^2 = rho (k^2 / chi - K) exactly (KA3).

## The far region: real strong coupling, or a degenerate normalisation?

The algebra decides part of this.
- On the isolated static backgrounds, rho ~ R^-2 (slope -2.000), Theta ~ R^-8 (-8.000) and M - 1 ~ R^-1 (-1.000).
  The gradient coefficient rho gamma_L Theta does fall as R^-10.
- At the wavenumber that sets the scale, V is dominated by gamma_L Theta at every solved radius (the W term is smaller by tens of orders of magnitude there). So at
  every solved radius, l_sc ~ (rho^3 Theta)^(-1/8) at mu_K = 0. That grows as R^1.75 and reaches only about 60-240 m at
  the outer edges.
- **Reading A (a real, but remote, strong-coupling problem):** with slope above 1, l_sc / R grows outward. If Theta
  kept falling as R^-8 with nothing else, l_sc would reach R at R_x of about 1e49-1e64 m (extrapolated). In the limit
  rho -> 0, which is the B1 point, the scale goes to zero. So the vanishing gradient energy is the textbook warning
  sign, and in the exact Minkowski limit it is a real strong coupling: the quadratic Hamiltonian is zero and the cubic
  is not.
- **Reading B (no problem at any physical radius):** W's term K (M - 1)/k^2 gives the scalar a gap,
  omega^2 >= K rho (M - 1). Once Theta is small enough this term takes over, and the W-only scale grows only as
  R^0.68-0.70, slower than R. So l_sc / R would turn over and never reach 1. In addition, the real far field of a
  galaxy is the FRW background (Theta = 1, rho = 2 rho_DE), not Minkowski, and there l_sc is 5-70 mm. On this reading
  the R^-10 fall of the gradient coefficient reflects the isolated-background idealisation and a degenerate
  normalisation only in the exact limit.
- Both readings agree that the limit rho -> 0 (B1) is infinitely strongly coupled, and that no solved radius is
  strongly coupled at its own scale. They differ only on what the isolated background means beyond about 1 Mpc.

## Point (b): the khronometric alpha

- v3s has no explicit alpha a^2, beta or lambda term. SV2's windows (alpha <= 2.8e-15 on the alpha = 2 beta line;
  |alpha - 2 beta| <= 2.5e-5) are for added terms.
- The literature scale M_SC ~ sqrt(alpha) M c_S^(3/2) (ARA1 look-up, provisional) runs through gravity-mediated
  vertices. In v3s the dominant vertex is instead V1, which is not suppressed by the Planck mass. The role of
  "alpha -> 0" is played by V -> 0, meaning Theta -> 0 together with M -> 1. AEK1's pole (the law's alpha-type
  coefficient = 2 at a = 0) is the exact cancellation of W's 1 against gravity's -K/k^2 in V, which leaves
  V = gamma_L Theta + K (M - 1)/k^2.
- So the BPS-type catastrophe happens in v3s exactly where both Theta and M - 1 vanish: B1, the far limit.
- Gravity-mediated (Planck-suppressed) vertices were not computed. They are weaker than V1 by the same structure, but
  that is not checked here.

## Checks and twins

- **KA1 (k-essence toy, own sympy pipeline): PASS.** The generic pipeline returns
  Lambda^2 = 2 sqrt(w c_s)/(1 - c_s^2) with residual 0, for generic P_X, P_XX and for P = X^3. Its c_s^2 equals
  P_X / (P_X + 2 X P_XX). The hand result was stated before the code. The c_s^5 energy scaling for small c_s is
  recalled, not looked up.
- **KA2 (fluid limit): PASS.** k_sc^4 = 4 rho c_s / hbar to 1.7e-15. D1' gives k^4 = rho c_s / hbar, with ratio
  4^(1/4) exact.
- **KA3 (the record's L2 and dispersion): PASS,** residual 0. V(mu_K = 0) = G + K (M - 1)/k^2.
- **Cross-check against the record:** the mu_K = 0 phase speed at 1 AU, 29.8 km/s, equals sqrt(G Msun / 1 AU), V3X's
  hedgehog c_s^2 = |Phi_N|. The B4/B5 slopes reproduce H2N3's R^-2 / R^-8.
- **TW1 (normalisation power +3/2): bites.** KA1 fails.
- **TW2 (|grad sigma|^2/2 removed from Xi): bites.** V1 = 0 identically, so B1 would have no cubic.
- **D1' agreement:** ratio 1.414 at every graded point, inside the factor-2 line.
- **Backgrounds:** every file matched H2N2's listed sha256.

## Classical amplitude criterion (D2, information, never graded)

For a wave, cubic over quadratic equals delta v / v(k). For a body of potential dphi moving at u through the khronon
frame, it is about dphi / max(u^2, v^2).
- **Orbital motion:** at P9, v(k_c) is 1e-4 to 2 m/s at the Solar System, wide-binary and galaxy scales. That is far
  below orbital speeds, so the ratio is dphi / u^2, which is 1 for a circular orbit (0.5 for a wide binary's relative
  orbit). This is a virial identity of the estimate. The khronon's response to orbital motion is therefore beyond
  linear order: a classical nonlinearity, not a quantum strong coupling. Any linear-response treatment of moving
  sources in this sector needs that caveat.
- **Frame motion (370 km/s, Sun):** the ratio is 6e-3 at 1 AU and below 1e-6 at 0.1 pc.

## Assumed

- Local (frozen-coefficient) power counting, one cubic vertex at a time. O(1) factors are not fixed, and they decide
  the P9 lab row.
- rho_tau at P9 is taken equal to the mu_K = 0 file value (dust 0, the record's worst case). Positive dust raises rho
  and lowers l_sc as rho^(-3/8) at P9.
- The lab background is the Sun's B3 / B4 field at 1 AU. The Earth's own hedgehog, about 7 % of the Sun's rho at the
  surface by the hedgehog formula, is not included.
- B2 uses QX17C's L* (21.7 / 22.9 pc). B3 uses its file's 24 pc.

## Not covered

- Gravity-mediated (metric, Planck-suppressed) vertices.
- Quartic vertices.
- Loops and unitarity bounds beyond tree-level power counting.
- The relativistic khronon beyond the PN reduction.
- Non-spherical backgrounds beyond B3.
- The Jeans branch (k < mu_K) at P9: no graded row is on it.
- A moving-source solution, which is needed to turn D2 into a graded statement.
- Lean: optional, not made. Web look-ups: none.

## Files

`FROZEN_CRITERIA.md`, `INVENTORY.md`, `DEPARTURES.md`, `ksc1_symbolic.py` / `.out` / `.json` (KA1, KA3, TW1, TW2,
vertices, B1), `ksc1_scale.py` / `.out` / `.json` (KA2, every graded pair, the far region, D2, the words). Runs:
`caffeinate -i nice -n 17 python3 -I -B`, one process, about 1 s and 10 s, 73 MB peak.
