# SFR1 addenda A2 and A3: results (information only)

Words in brief:
- **A2: CHARGE FILTER CHANGES THE LAW.**
- **A3 (i), unfiltered C5 and form B's carrier: NOT COVERED: FLAG FOR G8.**
- **A3 (ii), SFR1's filtered members: NOT COVERED; UNSTABLE stands.**

Criteria:
- A2: local 828fb8e6da, committed alone.
- A3: local 5e09de5098, committed alone, derivation only.

Standing terms: adopts nothing, changes no gate word, and makes no new grade of form B. kappa = 1/2, 5.41 and ell are
FITTED. Footings are never pooled.

## A2: can the clock's charge term carry the filter? (`sfr1_a2.out`)

**The class.** A leaf filter may sit in three places in C5's quadratic structure:
- on the acceleration A (F_A);
- on chi in the mixing term (F_C);
- in W (F_W).

The tilt term comes from Q, a scalar of d tau. A leaf filter acts on tau's own leaves, where D tau = 0, so F tau = tau. The
tilt coefficient is therefore the charge Pi itself.

**General case (sympy).**
- kinetic = F_A^2 F_W^2 k^2 w / (F_C^2 + F_W^2 w (1 - F_A^2));
- Phi/phi_N = (F_C^2 + F_W^2 m) / (F_C^2 + F_W^2 m (1 - F_A^2)).

**SFA1's law for all m** forces F_A^2 = 1 and F_W^2 = F^2 F_C^2. That is a field redefinition of SFR1's case. With it:
- the kinetic form is F^2 k^2 w, which goes to 0 as F -> 0;
- Pi = -2 F^2 m rho, the filtered phantom density.

So the ratio V/H stays unbounded.

**Bounded members exist but change the law.** Take F_C = F_A F_W. Then kinetic/k^2 tends to the positive constant
F_A^2 w / (F_A^2 + w (1 - F_A^2)). The static law becomes (F_A^2 + m)/(F_A^2 + m (1 - F_A^2)), which is not SFA1's law.
For small m it is the unfiltered 1 + m.

**Words.**
- The word is **CHARGE FILTER CHANGES THE LAW**, for this covariant class.
- Constructions outside the class are named here, not graded: a filter on a fixed background, or a second foliation.

**Controls.**
- KI: all filters 1 give GMA1's k^2 w and the unfiltered law. PASS.
- KR: F in W gives SFR1's k^2 w F^2 and SFA1's law. PASS.
- MUTATE: the law constraint dropped. The word changes to CHARGE FILTER EXISTS, BOUNDED.
- Lean: `SFR1_A2.lean` exits 0 (law-matching on all nonzero integer instances in [-3, 3]^4). `SFR1_A2_MUTATE.lean` exits 1.

**Numbers (information).** If the rate were bounded, it would be the unfiltered rate 1/sqrt(|rho~|/w), taken at the band
minimum of SFR1's D3 shell (GA, Sun):

| point | growth time | band radius |
|---|---|---|
| 6.978 kAU, canonical | 1.09 Myr | 29.7 kAU |
| 6.978 kAU, alt | 1.11 Myr | 29.7 kAU |
| 6.732 kAU, canonical | 1.04 Myr | 28.7 kAU |
| 7.105 kAU, alt | 1.14 Myr | 30.2 kAU |

Comparison times:
- Keplerian period at the band: 4.9-5.3 Myr.
- At 50 kAU: 11.2 Myr. At 100 kAU (Oort cloud): 31.6 Myr.
- Age: 1e4 Myr.

So even the bounded rate is about 5 times faster than the orbits in the band (wide-binary shells) and 10-30 times faster
than in the Oort cloud.

## A3: is the band covered by form B's G8 package? (derivation only, no run)

**What the package grades.** H2N1 / H2N2 / H2N3 / H2N5 work with form B's khronon
- gradient energy rho_tau |grad dsig|^2,
- with rho_tau = D.P + rho_d (H2N1 criteria, lines 29-37),
- and the dispersion Omega^2 = rho_tau (k^2/chi - K).

The principal coefficient is c^2 = rho_tau G K / (K + G mu_K^2). Positivity rests on hypothesis I5, rho_tau > 0 (row G4).

That hypothesis is checked only on the backgrounds B1-B5:
- B1 Minkowski;
- B2 FRW;
- B3 the Solar System, inside L*;
- B4 the lone Sun;
- B5 an isolated spherical galaxy.

**None of these has an external field.**

**(i) Unfiltered C5 and form B's carrier.**
- **Form B has the same charge.** D.P is the law's own charge. In a host's or cluster's field it carries the linear
  external-field quadrupole lambda d_zz phi_N, which is negative in an equatorial band. Around stars, L* screens it.
  Around galaxies on kpc scales it does not.
- **Scaling.** For a 1e11 Msun galaxy in a 1e-10 m/s^2 field, with R ~ sqrt(GM/g_e) ~ 12 kpc:
  - the lobe is |lambda| GM/R^3 ~ 7e-32 s^-2;
  - the cold dark energy dust, at 200 times its cosmic mean of 4 pi G rho_d ~ 2e-36, gives only about 4e-34.

  So rho_tau < 0 in the lobe, unless the dust is far more concentrated there. This assumes the dust term and D.P carry
  the same normalisation; that was not checked against the record's units.
- **In form B this is worse than in C5.** Form B's dispersion has c^2 proportional to rho_tau, so a negative rho_tau is
  an **unbounded** gradient instability, with a rate that grows as k. In C5, which has no Theta stiffness, the rate is
  bounded (about 1 Myr at the Sun's band).

Candidate covers:

| candidate | covers? | why |
|---|---|---|
| (a) a term the B2 pencil leaves out | no | the pencil is GMA1's; form B's own pencil is worse |
| (b) the graded backgrounds | no | isolated only (L1 bounded domains; B1-B5) |
| (c) S5 / D2 | no | S5 separates bounded (Jeans) from unbounded; D2 leaves out only the Jeans branch, which has positive rho_tau and a -K floor. Form B's lobe is unbounded, so S5 itself calls it a gradient instability. C5's bounded lobe would fall on S5's Jeans side, but D2's words do not reach a negative charge; extending them would be Carl's decision |
| (d) advection | not in the package; new, information only | growth is convective, amplification exp(Gamma R/v). Sun, unfiltered C5: R ~ 0.15 pc, v 370 km/s, crossing ~400 yr against 1 Myr, so ~4e-4 e-folds, harmless. Galaxy: crossing ~25-40 Myr against ~70 Myr, so ~0.3-3 e-folds. For any rate that grows with k (form B in the lobe, SFR1 filtered) the amplification is unbounded |
| (e) nonlinear saturation | not in the package | L5: linear only |
| (f) criterion B (one global time) | no | that is causality (H3), not stability |

Word for (i): **NOT COVERED: FLAG FOR G8.** This is a pointer only, not a new grade of form B. The check that would
settle it: H2N1's G4 row (rho_tau > 0) on a background of a galaxy in a uniform external field, with rule 6's dust
profile.

**(ii) SFR1's filtered members.** No candidate covers them:
- the rate is unbounded in k;
- advection gives exp(Gamma(k) R/v), which is unbounded;
- under S5's own separator they are gradient instabilities.

So **UNSTABLE stands.**

## Files

| file | what it holds |
|---|---|
| `SFR1_ADDENDUM_A2_CRITERIA.md`, `SFR1_ADDENDUM_A3_CRITERIA.md` | the frozen criteria |
| `sfr1_a2.py`, `sfr1_a2.out`, `.json` | A2 derivation and numbers |
| `sfr1_a2_MUTATE.out`, `.json` | A2 MUTATE |
| `SFR1_A2.lean`, `SFR1_A2_lean.out`; `SFR1_A2_MUTATE.lean`, `SFR1_A2_MUTATE_lean.out` | exit 0 / exit 1 |
