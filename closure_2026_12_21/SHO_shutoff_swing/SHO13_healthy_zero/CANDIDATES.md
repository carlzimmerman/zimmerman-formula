# SHO13 candidates, round 1

Written before any script of this lane. Not edited afterwards; round 2 goes to CANDIDATES_R2.md.
Not blind: kappa = 1/2 needs V = 32 pi and the window is 0.47 to 0.71 (frozen criteria). While choosing the entries I worked signs and
rough sizes in my head; what I already expected is stated in each entry. No entry was left out because of its expected value.

## Conventions

Metric (-+++). S = (c^4/16 pi G) Int sqrt(-g) [R - 2J] + matter, so a constant J > 0 is a positive cosmological constant and a positive
dark energy. x = g/a0 total pull, y = x - p Newtonian pull, p = x(1 - mu) extra pull. a = a0/c^2.
J = a^2 [V - 2G(x)], G(x) = Int_0^x p. V = J(0)/a^2 is the unknown. kappa^2 = 8 pi/V (canonical, needs V > 0);
alt = canonical times sqrt(rho_DE/rho_crit). V <= 0 means no kappa.
Uniform field, units a0^2/(8 pi G): Lagrangian 2G - V; energy density e = V + 2W with W(x) = x p - G; pressure along the field -e;
pressure across it 2G - V. W is the function W of the adopted action, W = -p - ln(1-p) for the adopted law. In a non-uniform field e also
holds the density rho_ph >= 0 that would source the extra pull.

Healthy laws used: S: p = x/(1+x), the adopted one. Family Q (q > 1): p = A[1 - (1 + x/(Aq))^(-q)], A = (q+1)/(2q); same low-field law
mu = x, level A, Int (A - p) finite. E is its limit q = infinity: p = (1 - e^(-2x))/2. q = 1 is S.

## Entries

**Z1. Finite part, linear term removed.** Premise: the level pull p_inf is part of the strong-field state and its energy, linear in x, is not
counted. V - 2G(x) + 2 p_inf x -> 0. V = -2 Int (p_inf - p) dx. Reason: usual removal of a divergent self-energy. Laws Q and E.
Expected: negative.

**Z2. Finite part, linear and log terms removed, log scale a0.** Law S. V - 2G + 2x - 2 ln x -> 0. Reason: a0 is the only acceleration in
the law. Expected: zero.

**Z3. As Z2, log scale c^2/L\*.** Reason: L* is the action's other length. V = -2 ln(c^2/(L* a0)).

**Z4. Zero of J at the screen edge.** J = 0 at x = c^2/(L* a0): the law is not meant to hold at shorter lengths. V = 2G(x). a0 is
solved for together with kappa, not taken from the measured value.

**Z5. Zero of J at the strongest field in nature.** a) neutron-star surface, 1.4 solar masses, 12 km, GM/r^2; b) Planck acceleration
sqrt(c^7/(hbar G)). V = 2G(x), solved as in Z4.

**Z6. Zero energy density at the end of the P range.** e = V + 2W = 0 at P = a0. Reason: this is what "zero energy where gravity is
Newtonian" says if energy means energy density and not Lagrangian. V = -2 W(end). S: W infinite. Q, E: finite.
Expected: negative.

**Z7. Zero trace at the strong-field end.** -e + (-e) + 2(2G - V) = 0, i.e. V = G - W, finite part as in Z1/Z2. Reason: only the trace feeds
R; a scale-free strong-field state has none.

**Z8. Zero mean pressure at the strong-field end.** -e + 2(2G - V) = 0, i.e. 3V = 4G - 2W, finite part.

**Z9. Zero total for a bound system with its surroundings.** Int (V - 2G) d^3r = 0 around a point mass M out to the radius R where the pull equals
the cosmic push Lambda c^2 R/3. Reason: Einstein-Straus type matching, nothing left over outside.

**Z10. Zero average over the sphere inside which gN > a0.** V = 3 Int_0^1 2G(x(y = 1/r^2)) r^2 dr, point mass. Reason: the volume
in which the body, not the cosmos, rules the field. A pure number.

**Z11. Flat space is the exact state at one named field.** Zero energy density and zero pressures at x = 1 (mu = 1/2). Weaker reading: only
the Lagrangian vanishes there; that is SHO10's M7d and is not a new trial.

**Z12. Zero average over the universe.** V = average of 2G over the fields that occur in space, from 0.001 to 0.1 a0. Reason: a constraint
on the four-volume average, as in sequestering proposals. Set by the environment.
