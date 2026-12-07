# CAP1 criteria (FROZEN; committed alone before any derivation, script or look-up)

Lane: what kind of mechanism produces the law's cap. Opened on the owner's 2026-12-07 words "find what mechanism would
produce that cap", said after the coordinating session explained RSM1's identity 1 / g_d = 1 / g + 1 / a0. Id check:
CAP1 has no directory, file or commit.

kappa = 1/2 FITTED. Canonical a0 = 9.360324825027975e-11, alt 1.1312035414413022e-10 m/s^2, never pooled. The law is
g = g_N nu(g_N / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y) (STANDING.md item 1), equivalently g^2 / (a0 + g) = g_N. Form B,
rule 6 and P9 stay ADOPTED. Adopts nothing. Nothing here is a derivation of a0 unless gate M6 reads OUTPUT.

## What is already on the record (not re-done)

- RSM1 (Lean): with g_d = g - g_N, g_d = a0 g / (a0 + g) < a0, and 1 / g_d = 1 / g + 1 / a0. Word D: MOVED (the one
  half is restated, not explained). RSM1 asked what the VALUE of the span is; it did not ask what class of mechanism
  gives the SHAPE.
- RTS1: the action carries the law as W(p) = (a0^2 / K)[-p / a0 - ln(1 - p / a0)], p = K|P| = g_d, pole at p = a0.
- BEO1: "The occupation form alone carries no content; only what x is carries content."
- The value of kappa: KAP32, KVR1, KDL1, KAV1, KME1, HZN1, AOC1, AOC2, `kappa_closure` k01-k05: no rule gives 1/2.
  **This lane does not re-read the one half.** Its question is the shape: why the dark part saturates, at the same
  constant that sets the weak-field regime, with reciprocals adding.

**Not blind.** My expectation, written so it can be wrong: the exact curve comes only from classes with hard exclusion
(one carrier per slot) driven linearly by the magnitude of the total field; alignment-type and intensity-type
saturation fail in the weak-field limit; every exact class takes a0 as an input; literal carriers of length c^2 / a0
or dead time c / a0 are larger than the Hubble radius or the age of the universe. Word expected: SHAPE CLASS FOUND,
a0 INPUT.

## Set-up (one convention for every class)

A class gives a steady-state response p = P_s f(x), x = |g| / a_s, of a medium to the magnitude of the local total
field g, and the field obeys g = g_N + p (RTS1: K|P| adds to Newton). Two constants (P_s, a_s) may be rescaled per
class; f is the class's textbook function, fixed below. The class's deep-regime constant is a0_class, defined by
g_N -> g^2 / a0_class as g -> 0 when that limit exists.

## Catalogue (fixed before any work)

Exclusion classes
- A1 hard rods / excluded volume (Tonks, Clausius): P / kT = n / (1 - n b).
- A2 two-state occupancy with detailed balance (Langmuir isotherm, Michaelis-Menten, one level with fugacity z):
  theta = z / (1 + z), z proportional to |g|.
- A3 two processes in series (non-paralyzable dead time, drift-velocity saturation with exponent 1, resistors or
  springs in series): 1 / r = 1 / r_1 + 1 / r_max, r_1 proportional to |g|.
- A4 two-state occupancy driven by the square of the field (optical two-level saturation): theta = x^2 / (1 + x^2).

Alignment classes
- B1 classical dipoles (Langevin): f = coth(3x) - 1 / (3x).
- B2 two orientations (tanh): f = tanh x.

Field-cap and horizon classes (as published interpolation laws; p = g - g_N)
- C1 square-root cap (Born-Infeld type; the "standard" mu = x / sqrt(1 + x^2)).
- C2 horizon temperature difference (Milgrom 1999, Klinkhamer-Kopp): g^2 = g_N^2 + a0 g_N.
- C3 Bose occupation (McGaugh's exponential function), as BEO1's E-family.
- C4 paralyzable dead time: f = x exp(-x).

Fluctuation class
- D1 ring (one-loop, Gaussian) resummation: a potential of the form sum_{k >= 2} x^k / k.

## Gates (per class)

- **M1 EXACT.** With the two rescalings, p(g) equals a0 g / (a0 + g) identically (sympy difference 0): EXACT. Else
  MISS, with size = max |log10(g_class / g_law)| over 1e-3 <= g_N / a0 <= 1e2 at matched a0_class = a0, where g_class
  solves g = g_N + p_class(g). Where no deep-regime constant exists the size is printed as NO DEEP LIMIT.
- **M2 DEEP.** Taylor series of p in |g| at 0: p = c1 |g| - c2 g^2 / a_s + ... The law needs c1 P_s / a_s = 1 and
  c2 > 0. Word: STRUCTURAL (slope one follows from the class with no tuned equality), TUNED-1 (one equality between
  the class's constants is needed), NOT MOND (c2 = 0 or c1 = 0: no g_N proportional to g^2 regime).
- **M3 CAP.** lim p as g -> infinity, in units of a0_class: ONE (the law's cap), another finite number, ZERO (the dark
  part dies), or NONE (grows without bound).
- **M4 LITERAL SIZE.** If the class's scale is a literal length (c^2 / a0) or time (c / a0), compare with the Hubble
  radius c / H0 and the age of the universe on the record's values (H0 67.4, age 13.8 Gyr; printed per footing).
  Larger: FAILS LITERAL. State-space classes (occupancy, statistics): NOT APPLICABLE.
- **M5 ACTION.** The class's potential (integral of drive over response) equals RTS1's W(p) up to the constant
  a0^2 / K, symbolically: MATCHES W / DOES NOT.
- **M6 a0.** OUTPUT (fixed by the class from quantities already on the record, with no new constant) or INPUT.
- **M7 BEYOND THE LAW** (information): what the class would predict that the static law does not (relaxation,
  fluctuations, weak-field analyticity, high-field tail), stated with a size where one can be computed.

## Words

- Per class: PRODUCES THE CAP (M1 EXACT, M2 STRUCTURAL or TUNED-1, M3 ONE, M5 MATCHES) / DIFFERENT CURVE / NOT MOND.
- Lane: **MECHANISM FOUND** (a class PRODUCES THE CAP, passes M4 or is state-space, and M6 reads OUTPUT) /
  **SHAPE CLASS FOUND, a0 INPUT** (at least one class PRODUCES THE CAP, all with M6 INPUT) / **NONE**.
- Part B, prior art (public abstract pages, generic physics terms only, provisional): KNOWN / PARTLY KNOWN / NOT FOUND.

## Controls (before any word)

- K0: the law's own p(g) = g - g_N passes M1, M2, M3 on both footings (numeric residual <= 1e-12) and reproduces
  RSM1's misses for C2 (0.062 dex) and its 5 % / 29 % g_N misses for C3 / C1 to the printed digits.
- K1 MUTATE twins: f = x / (1 + x / 2) (cap at twice the constant) must read M1 MISS; f = x / (1 + x)^2 must read M3
  ZERO. Writes `cap1_MUTATE.*`, exits 1 if either does not bite.
- Lean: `CAP1.lean` certifies the printed integer comparisons (decide); `CAP1_MUTATE.lean` one planted false
  comparison, must fail.
