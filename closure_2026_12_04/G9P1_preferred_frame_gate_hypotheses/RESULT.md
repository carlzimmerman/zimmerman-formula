# G9P1 RESULT: G9 stays CERTIFIED UNDER STATED HYPOTHESES. h2 REMOVED IN A STATED SETTING (alpha1 = alpha2 = 0 derived directly at beta = 0, residual exactly 0), h3 REMOVED (web reads PROVISIONAL; no number differs), h1 STILL ASSUMED

> kappa = 1/2 and 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. This lane changes no gate word and adopts nothing. G9 reads PASSES as
> before.

**Record.** Criteria `FROZEN_CRITERIA.md` committed alone first (880b74911f). Sources pinned to origin/main 5c27df068b
(sha256 in the criteria; every cited file is unchanged from that pin in the working tree). Departures D1-D4
(`DEPARTURES.md`). Compute: one process, 126 s, 139 MB RSS (sympy; run logs are git-ignored and kept locally); Lean 30 s.

## Per hypothesis

| hyp | word | evidence |
|---|---|---|
| h3 (provenance of the numbers) | **REMOVED** (web reads PROVISIONAL) | alpha-hat1 interval -0.4 (+3.7 / -3.1) e-5 at 95 %: MATCHES ON TWO PAGES. \|alpha2\| < 2.4e-7: MATCHES ON TWO PAGES (no CL stated; normalisation caveat). \|alpha-hat2\| < 1.6e-9 at 95 %: MATCHES ON TWO PAGES. LLR alpha1 = (-0.7 +- 1.8)e-4 at 95 %: MATCHES ON ONE (second page consistent). No number DIFFERS, so no margin moves |
| h2 (beta = 0 value rests on A22 and C8) | **REMOVED IN A STATED SETTING** | `DERIVED DIRECTLY: alpha1 = 0, alpha2 = 0` (and gamma = 1, G_N = G), residuals exactly 0 (sympy, symbolic in s, mu_K, K, v, k). Known answers GR, khronometric (BPS / Oost et al.) and the record's static hedgehog all reproduced first; twins bite |
| h1 (alpha-hat1 = alpha1 for form B) | **STILL ASSUMED** | The record holds no neutron-star sensitivity for form B (X16:160, CFG291R:29). The weak-field LLR value alone keeps PASSES (margins below). The calculation that decides it is written out below |

Per footing: every value here is a0-free and L*-free (s, which carries L*, drops out of the moving solution; a0 enters
W only beyond quadratic order). Canonical (9.36e-11) and alt (1.13e-10 m/s^2) read the same words; the Lean theorems
are stated once per footing.

## A. The numbers (details and sentences in `WEB_LOOKUP.md`)

| number | record | published (as read) | pages | word |
|---|---|---|---|---|
| N1 alpha-hat1 | -3.5e-5 < alpha-hat1 < 3.3e-5 | -0.4 (+3.7, -3.1) e-5, 95 % CL | arxiv.org/abs/1209.4503 ; ar5iv.labs.arxiv.org/html/1209.4503 (INSPIRE JSON as a third) | MATCHES ON TWO PAGES, PROVISIONAL |
| N2a alpha2 (Sun's spin) | \|alpha2\| < 2.4e-7 | \|alpha2\| < 2.4e-7, no CL given | ar5iv.labs.arxiv.org/html/1209.4503 ; ar5iv.labs.arxiv.org/html/1307.2552 | MATCHES ON TWO PAGES, PROVISIONAL |
| N2b alpha-hat2 | \|alpha-hat2\| < 1.6e-9 (95 %) | \|alpha-hat2\| < 1.6e-9, 95 % CL | arxiv.org/abs/1307.2552 ; ar5iv.labs.arxiv.org/html/1307.2552 | MATCHES ON TWO PAGES, PROVISIONAL |
| N3 LLR alpha1 | (-0.7 +- 1.8)e-4 | (-0.7 +- 1.8)e-4 "95% confidence limit"; the LLR review gives (-7 +- 9)e-5 with realistic errors | ar5iv.labs.arxiv.org/html/1209.4503 ; ar5iv.arxiv.org/html/gr-qc/0509114 | MATCHES ON ONE, PROVISIONAL |

- Both pulsar pages use the CMB frame as the preferred frame, so the comparison assumes form B's khronon frame is the
  CMB frame. That is the record's assumption, unchanged here.
- **Caveat (N2a).** One page (ar5iv 1210.3026) says Nordtvedt used alpha2^Nord = alpha2/2. Read that way, the
  standard bound is 4.8e-7, which is looser. The row keeps 2.4e-7; the word is the same either way.
- **Label correction (information).** GTL2 RESULT calls [-2.5e-4, 1.1e-4] the "LLR one-sigma interval". The published
  wording is a 95 % limit. The interval itself is unchanged.
- Read date 2026-12-04 local. A summariser sat between this lane and every page.

## B. Strong field against weak field (h1)

**What the record holds.**
- No strong-field (neutron-star) sensitivity has been computed for form B, in this record or in any paper it read:
  X16 README:160 "Neutron-star sensitivities are not computed"; CFG291R:29.
- CFG291R:25 transcribes Barausse 2019: the sensitivities vanish exactly at alpha = beta = 0 for any lambda (BPS
  labels). X16:27-28 places form B there "at the stellar scale (alpha_eff = eta(1/R_NS) ~ 1e-27)". That is a mapping
  to a published khronometric result, not a calculation for this action.
- A82's alpha-hat1(internal) = 3.0e-24 bounds the P-sector response to the binary's own field. It is not the
  sensitivity term that separates alpha-hat1 from alpha1.

**What this lane adds (information, not a removal).**
- At linear order, a body moving through the khronon frame carries no P field. Its exterior metric is GR's exactly
  (part C).
- Linear theory, however, cannot reach a binary pulsar. A body moving at w deflects the khronon flow by about U/w (the
  chi amplitude below). Linear theory therefore needs r much larger than the accretion radius R_A = 2GM/w^2.
  - For a 1.4 Msun star at w = 369 km/s, R_A = 2.7e9 m.
  - PSR J1738+0333's orbit has a = 1.7e9 m (C8 K7 table). The binary sits inside its own R_A.
  - So h1 is not decided by anything linear.

**The calculation that would decide h1.** It must run at beta = eta = 0, with the Pi^6-blend stiffness and mu_K,
both footings.
1. Take a static neutron star (realistic EOS, compactness about 0.1-0.2). Set it moving slowly at w through the
   khronon frame, and work to O(w) in the star's frame, nonlinearly in GM/R.
2. Solve the full equations: the khronon (whether a single-valued foliation passes through and behind the star, or
   folds), P inside and outside the star, and the metric.
3. From the 1/r tails of g_0i and of the khronon, read the sensitivity sigma = d ln m / d(w^2), in Foster's
   convention.
4. Insert sigma into the khronometric two-body Lagrangian (Foster 2007; Yagi et al. 2014). This gives alpha-hat1 - alpha1
   and the dipole term.
5. For a binary with a < R_A, solve the two-body khronon flow nonlinearly, as AC15 / MS3 did for the Sun.

No value is guessed.

**Margins with the weak-field LLR value alone** (95 % interval [-2.5e-4, 1.1e-4]):
- On the record's value (0 +- 3.6e-10), the nearer edge is 1.1e-4, a margin of 3.1e5.
- On the direct value (alpha1 = 0 exactly), the distance to the nearer edge is 1.1e-4.
- G9 stays PASSES on LLR alone. With the pulsar interval, the margin on the record's value is 9.2e4.

## C. Direct derivation at beta = 0 (h2): `g9p1_direct.py`, 9/9 checks pass

**Method (as frozen).**
- The quadratic Einstein-Hilbert Lagrangian is computed from sqrt(-g) R (228 terms). The khronon's a_mu, theta and
  Q are computed from their covariant definitions to first order.
- sympy derives all 14 Euler-Lagrange equations, with no gauge fixed in the action.
- Source: a point mass moving at v along z through the khronon frame at infinity. The fields are stationary in the
  source frame and the equations are solved in Fourier space.
- Gauge: h_ij = A delta_ij + TT, with zero scalar shift. A xi_0 step moves the result to the standard PPN gauge.
- The PPN values are read in the universe (khronon) rest frame.

**The linear khronon quantities computed.**
- a_i = d_i(Phi - chi-dot), with h_00 = -2 Phi.
- Q - 1 = chi-dot - Phi.

So form B's P sector depends on the metric only through X = Phi - chi-dot.

| check | result |
|---|---|
| KA0 GR | G_N = G, gamma = 1, a = -4, b = 1, so alpha1 = alpha2 = 0. PASS |
| KA1 khronometric R - lambda theta^2 + alpha a.a, lambda > 0 | G_N = G/(1 - alpha/2), gamma = 1, alpha1 = -4 alpha, alpha2 = alpha(alpha(1+2 lambda) - lambda)/(lambda(2 - alpha)): all exactly the published values. PASS |
| KA2 form B at rest, raw s = K L*^2/2 | h_00 = the record's hedgehog Phi = -GM/r + (GM/L*^2) r (A22 eq. 8), with Phi = Psi. PASS |
| **T1 form B moving, beta = 0** (s, mu_K, K, v symbolic) | **G_N = G, gamma = 1, a = -4, b = 1, so alpha1 = 0 and alpha2 = 0. P = 0. Every metric component equals GR's at every k and v (difference 0).** PASS |
| TW1 planted shift coupling P_i d_t h_0i | the linear system has no solution. Bites |
| TW1b the C1 term beta theta^2 switched on | alpha1 = -32 pi G/(4 pi G + s k^2), which is non-zero. Bites |
| T3 (information) | that alpha1 equals X15's -4 eta(k) with eta = 2/(1 + L*^2 k^2/2) exactly. PASS |
| TW2 the KA1 alpha2 with the sign of lambda flipped | differs by 2 alpha/(alpha - 2). Bites |
| MUTATE run (`g9p1_direct_MUTATE.out`) | the twins alone, 3/3 bite |

**Word: `DERIVED DIRECTLY: alpha1 = 0, alpha2 = 0`, with residuals exactly 0.**

The setting is linear order in the source mass and a source moving stationarily at w != 0 through a khronon frame at
rest at infinity. The result needs these hypotheses, which the record does not state for G9:
1. **Background and Lambda.** No background P charge: the Galactic P background and AC15's background charge rho0
   are dropped (their moving-Sun effects are the record's MS3 row, PASS scoped). Lambda = 0.
2. **Single-stream khronon.** The khronon must stay single-streamed. Linear theory holds for r >> R_A (0.013 AU for
   the Sun at 369 km/s) and away from the downstream caustic column.
3. **Quadratic order in P.** W and the stiffness enter at quadratic order only.

The result does not depend on s, so it holds for the raw stiffness and for the Pi^6 blend (f''(0) = 0) alike. It does
not depend on mu_K or on K. It needs no assumption that the Sun is at rest in the khronon frame (FN1:25).

**Why it comes out this way (read off the solution).**
- The P sector's only O(rho) stress is its charge J = -div P + (mu_K^2/K) X, an energy density with no momentum
  density.
- The khronon's equation is the conservation law d_t J = 0 in the khronon frame. A pattern moving at w != 0 can only
  have J = 0.
- The P equation then forces X = 0 and P = 0. The khronon falls freely (a = 0), with chi ~ U/w (amplitude printed
  in the output), and the metric is GR's.
- This agrees with AC15's nonlinear finding that "the wind sweeps the static hedgehog away".

**Information that came with it.**
1. **beta = 0 is not the beta -> 0 limit.**
   - The khronometric at lambda = 0 exactly gives alpha1 = alpha2 = 0 and G_N = G for a moving source (T2).
   - For lambda > 0 it gives alpha1 = -4 alpha, and alpha2 diverges as lambda -> 0.
   - X15's formula therefore applies only for beta > 0. At beta = 0 the direct value replaces the limit.
2. **A moving Sun carries no hedgehog at linear order.** A22's sunward a_P = GM/L*^2 is a property of a source at
   rest in the khronon frame. This lane grades no row with it.
3. **C8's leaf-tilt estimate (4.1e-14) has nothing to act on in this solution.** C8 applied it to a hedgehog that the
   moving solution does not have.

**Lean** (`G9P1.lean`; exit 0, no sorry; `#print axioms` gives only propext, Classical.choice and Quot.sound,
`lean_axioms.out`).
- The theorems:
  - `G9P1_readoff`: alpha1 = -2a - 4 - 4 gamma = 0 and alpha2 = b - 1 = 0.
  - `G9P1_KA1_point`.
  - Per footing, `G9P1_alpha1_{canonical,alt}`: 0 lies strictly inside (-3.5e-5, 3.3e-5) and inside the LLR interval
    (-2.5e-4, 1.1e-4).
  - Per footing, `G9P1_alpha2_{canonical,alt}`: \|0\| < 2.4e-7, < 4.8e-7 and < 1.6e-9.
  - Per footing, `G9P1_record_resid_{canonical,alt}`: the record's 0 +- 3.6e-10 stays inside the web-read intervals.
- `G9P1_MUTATE.lean`: 6 twins, 6 errors, each in its own declaration (`lean_mutate.out`). The twins are:
  - alpha1 = -8 inside the pulsar interval;
  - alpha2 = 3e-7 < 2.4e-7;
  - LLR misread as +- 0.18e-4;
  - alpha2 = 2e-9 < 1.6e-9;
  - a shifted interval;
  - a skipped gauge step, a = -7/2.

## D. G9's certificate word

**`CERTIFIED UNDER STATED HYPOTHESES`** on both footings. No published number and no direct value contradicts the
PASSES word, so it is not MISMATCH. What remains:
1. **h1 (strong field).** It is still assumed that alpha-hat1 = alpha1 for form B. The pulsar interval is applied to a
   weak-field value. The binaries lie inside their own R_A, where linear theory does not reach. On LLR alone the row
   still reads PASSES.
2. **The setting of the direct value.**
   - linear order in the source mass;
   - a stationary source moving at w != 0;
   - no background P charge (the Galactic background is the MS3 row's business);
   - a single-stream khronon (r >> R_A, off the downstream caustic column);
   - Lambda = 0;
   - the khronon's frame taken to be the CMB frame, as the published bounds assume.
3. **Provenance.** The bounds were read through a summariser and are PROVISIONAL. N3 appears verbatim on one page
   only.

**Not weakened.** None of the three moves the PASSES word.
- The direct values (0, 0) are tighter than the record's (0 +- 3.6e-10).
- The one finding that changes a reading elsewhere (no hedgehog on a moving Sun) is information for the owner and the
  G2b / MS rows, not for G9.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `WEB_LOOKUP.md`, `g9p1_direct.py`, `g9p1_direct.{out,json}`,
`g9p1_direct_MUTATE.{out,json}`, `G9P1.lean`, `G9P1_MUTATE.lean`,
`G9P1_axioms_check.lean`, `lean_main.out`, `lean_axioms.out`, `lean_mutate.out`.

## Limits

- A theorem here certifies the arithmetic under its stated inputs. It does not certify the inputs, the data, or that
  form B describes nature.
- The direct derivation is linear in the source and is exact only in the setting stated.
