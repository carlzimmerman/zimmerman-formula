# NWT25 RESULT: actions built only from the geometry of the clock's slices

| target | word (canonical) | word (alt) |
|---|---|---|
| (a) the full law | **NONE IN THE CLASS** (proved) | **NONE IN THE CLASS** (proved) |
| (b) its deep limit | **ONE FOUND, NO SURVIVOR**; for finite sums with the clock at rest, deep limit plus Newton: **NONE** (proved) | the same |
| (c) a switch for the cold component | **NONE IN THE CLASS** (finite sums; the expansion part rests on the record) | the same |

**In plain words.** The clock cuts spacetime into instants, and each instant has a shape: how hard it is to stand still, how fast space
is stretching, how it is curved. We asked whether a short recipe made only of these, with a few numbers but no hand-drawn curve, gives the galaxy
law. It does not. The energy behind the law contains a logarithm, and no finite recipe of sums, roots and ratios contains one. The weak-pull
end of the law is different: it is the one simple term that does not change when space is stretched. But in a plain sum that term takes
over at strong pull, not weak pull, which is backwards. Ratios and roots put it the right way round, and one simple ratio comes within
3 per cent of the law everywhere. That ratio is still a choice among endlessly many, so nothing in the geometry picks it. A short recipe also cannot
work as a switch that is on in the cosmic web and off across a whole galaxy: it changes too gently.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Not reviewed by a second reader.

## 1. The class

Action = Int dt d^3x sqrt(h) N L, L built from a_i, K_ij, R_ij, eps_ijk and slice derivatives of any finite order, either parity. **C0:** finite sums
of real powers. **C1:** any algebraic function (areas, ratios, roots of sums). Clock at rest (K_ij = 0) or with its uniform expansion active. Premise:
both potentials equal (light bends as mass pulls). Outside: free functions, extra fields, inverse operators (NWT8), unequal potentials.

| term, static weak field | becomes |
|---|---|
| R | first order: total derivative 4 Lap Psi; second: 2 dPsi^2 - 4 dPhi.dPsi, so -2 g^2 at equal potentials |
| a^2 | g^2; the coefficient 2 cancels Newton exactly |
| K_ij K^ij, K^2 | zero at rest |
| Cotton, both parities | zero on every spherical slice |
| D_i a^i with a constant coefficient | total derivative at leading order |
| terms with derivatives of a or R | zero on a uniform field, so they cannot supply the law's function |

## 2. Why

- **(a)** Put the potentials equal and take a uniform field g. Two local actions with the same field equation then differ by a constant plus a multiple
  of g. The law needs g^2 - 2 a0 g + 2 a0^2 ln(1 + g/a0); the class gives an algebraic function. The logarithm is not algebraic
  (Lean `log_not_algebraic`, `law_not_algebraic`). Solving for a moving clock's expansion keeps things algebraic, so it is covered. The law's *force* is
  a plain ratio; only its *energy* has the logarithm.
- **(b), finite sums at rest.** Small g is ruled by the smallest power, large g by the largest. The deep limit needs 3 at the bottom, Newton
  needs 2 at the top (Lean `power_order`). Stretching a solution at fixed potential gives the same with no weak-field step.
- **(c)** On the smooth expanding web a, curvature, shear and Cotton vanish; only the expansion is left. FLK1 closes every
  twice-differentiable expansion key (elliptic somewhere on the way to rest), and TK1 shows the hang at turnaround. For the rest, a term of
  order p falls as r^-p on a flat rotation curve, so the stiffness is a constant plus a polynomial in 1/r. The record needs it down by (17.0/1.00)^2 = 289
  canonical, (17.0/0.765)^2 = 494 alt:

| radii held down | order 6 reaches | least order, canonical / alt |
|---|---|---|
| 5 to 50 kpc | 25 | 10 / 11 |
| 2 to 200 kpc | 1.8 | 32 / 35 |
| 1 kpc to 3 Mpc | 1.02 | 175 / 189 |

  Order 6 is the highest in Horava's theory. Ratios as keys are not evaluated here; those graded on record failed (AKD1, TDK1, the curvature clock).

## 3. What singles out the cube

- **The symmetry:** stretch the slice from place to place, h -> W(x)^2 h, with the lapse fixed. sqrt(h) abs(a)^3 is unchanged. In the metric a^2 h the gradient has
  length one, so with no derivative of a and no curvature the cube is the *only* invariant.
- **It is not unique beyond that.** abs(a) R - 4 Box abs(a) + 2 (D abs(a))^2/abs(a) is invariant too. On a flat curve it is larger than the cube by about
  (c/v)^4 at equal coefficients, so its coefficient must be set to nearly zero by hand.
- **It cannot hold for the whole action.** a^2, R, Lambda and the kinetic term all change. Horava's other weight (lapse scaled by W^3) keeps a
  kinetic term, but then a_i shifts and the cube is lost. The two exclude each other.
- **What breaks it at high pull:** in a finite sum the cube wins at high pull and Einstein's terms at low pull, the reverse of what
  is needed. Only a ratio, a root of a sum, or the clock's own expansion reverses the order.

## 4. Members with the deep limit

Extra pull at Saturn over 7.0e-15 m/s^2; Cassini tide over 5.2e-27 s^-2 (stand-in integral; control within 0.02 per cent). Canonical / alt. No screen.

| member | numbers | Saturn | tide | largest gap from the law | ends at |
|---|---|---|---|---|---|
| the law itself | - | 1.3e4 / 1.6e4 | 4.6 / 4.9 | 0 | (needs L*) |
| A0: 2a^2 - c abs(a)^3 | 2 | - | - | - | planets: no Newton at all |
| A1: abs(a)^3 / sqrt(a^2 + k^2) | 2 + shape | 0 / 0 | 2.1 / 3.0 | 0.124 dex | tide |
| A2: area, abs(a) sqrt(a^2 + k^2) - k abs(a) | 2 + shape | 5.0e3 / 6.1e3 | 3.3 / 3.8 | 0.077 dex | planets |
| **A3: abs(a)^3 / (abs(a) + k), k = 1.5 a0** | 2 + shape | 1.0e4 / 1.2e4 | 4.5 / 4.9 | **0.013 dex** | planets, as the law does |
| L3 (record) | 2 | 5.4 / 7.1 | 2.6 / 3.2 | 0.110 dex | planets, FRW (L3K1) |
| T1m (record) | 2 | 4.5e3 / 5.4e3 | 3.0 / 3.5 | 0.092 dex | planets, runaway (TCN1) |
| N1: -(beta/2) theta^2 + c1 theta abs(a)^3 + c2 theta^2 a^4 | 4 | 0 / 0 | 0.01 to 2.6 / 0.02 to 2.2 | 0.175 dex or more | health |

- **Closest: A3.** Response mu = x(x + 2.25)/(x + 1.5)^2, x = g/a0. No logarithm and within 3 per cent of the law. It needs the same screen, and its shape is
  chosen, so it replaces one chosen function by another. It was not run on galaxy data.
- **N1 is new here:** a plain sum with whole powers that has both limits, because solving for the expansion makes the ratio. It can pass both planet
  lines, but attraction without a pole needs beta < 0.
- **Health with the clock moving.** Every such member has the same quadratic action, TCN1's at the cancelling value 2. Beside a cold clock beta > 0 runs
  away, -4/3 < beta < 0 is a ghost, beta < -4/3 runs away. TCN1 calls its runaway FRAGILE on canonical, and that carries over.
- With the clock at rest (A1 to A3) nothing changes at this order from the adopted action's own clock.

## 5. Limits and what was not done

The premise of equal potentials; terms mixing expansion and gradient between web and galaxy; ratios as switches; A3 on SPARC, lensing or with a screen; the full
Cassini solver; a second reader. See DEPARTURES.md.

## Files

`CANDIDATES.md` (f5a004bb35, alone, before any number). `nwt25_exact.py`, `nwt25_num.py` (exit 0; every check passes); their `MUTATE` runs exit 1 and turn (a) and (c)
into ONE FOUND. `NWT25.lean` (7 theorems, standard axioms, exit 0), `NWT25_MUTATE.lean` (4 planted false claims, exit 1), `compile.sh`.

## Note added after a rerun (2026-12-21, by the supervising session, not by the lane)

Row N1 of section 4 joins two things that do not hold together on canonical. The version closest to the law (free number b = 112, 0.175 dex away)
passes both planet lines on alt (tide 0.18 of the line) but fails on canonical (tide 2.87 times the line, so the range printed as "0.01 to 2.6"
runs to 2.9). On canonical N1 passes the tide only for b up to about 0.25, and is then at least 0.26 dex from the law. No word changes: N1 is
closed by health on both footings. A3's 0.013 dex was recomputed separately and holds (3.1 per cent, at g_N = 1.5 a0).
