# MAS1: how much extra acceleration can any arrangement of ordinary mass make? (criteria, frozen before any number)

Owner, 2026-12-07, in chat: "Yes, run it", answering "Want me to run that shape search anyway, on the unscreened law in
deep space, to put a number on the largest effect any arrangement could give?" The question behind it: can shaping
baryonic mass create gravitational effects beyond Newton under the record's law? Kappa = 1/2 FITTED; not theory closed.
Footings never pooled. Adopts nothing.

Not blind: I know the pointwise bound below, MGMI1's "a - g_N = a0 at Earth, unscreened", CQ1's screen reach
(5,834 / 6,093 AU), h71 / h71b (two-mass saddle: negative phantom density between the pair) and PAPER51 (Cavendish:
~1e-20 unscreened in Earth's field, 0 screened). No MAS1 number has been computed.

## The field equation (unscreened, static)
QUMOND with the standing law's nu (STANDING.md; nu(y) = 1/2 + sqrt(1/4 + 1/y)), as QMD1:
  g = g_N + P[ F ],   F = (nu(|g_tot| / a0) - 1) g_tot  minus its uniform background,   P = curl-free (Helmholtz) projection.
No screen (rule 6, the Cassini screen and the khronon stiffening are all OFF). The adopted, screened theory gives zero
inside ~6,000 AU of the Sun (CQ1) and below parsec scales (PAPER51); this lane asks what the bare law allows.

Pointwise bound (by hand, stated before any number): with y = |g|/a0, |F| / a0 = f(y) = sqrt(y^2/4 + y) - y/2, and
f(y) < 1 because y^2/4 + y < (1 + y/2)^2 = 1 + y + y^2/4; f rises monotonically to 1. So the source field of the
extra acceleration never exceeds a0 anywhere. What this lane measures is how far geometry (the projection P) and an
external field can push the extra acceleration itself above that.

## Figure of merit
A = max over the evaluation region of |g - g_N - background| / a0 (the extra acceleration the arrangement makes).
Units G = a0 = R = 1, R the arrangement's size; strength s = G M_tot / (a0 R^2). In these units A is the same on
both footings when s is matched; with an external field g_e, g_e / a0 differs by footing and A is reported per
footing.

Cases:
- E0: isolated (deep space far from any galaxy).
- E1: in the Milky Way's field at the Sun, g_e = 2.32e-10 m/s^2 (CQ1's first value): g_e/a0 = 2.4786 canonical
  (a0 9.3603e-11), 2.0509 alt (a0 1.1312e-10). Background removed: F(g_N + g_e) - F(g_e). Information: g_e = 1.9e-10
  (CQ1's second value).

## Search space (all frozen here)
Families, each at s in {1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4}, and in E1 with the arrangement's axis along and across g_e:
point mass (control); equal pair (separation 1); unequal pair 10:1; ring (radius 1); uniform thin disc (radius 1);
rod (length 2); spherical shell (radius 1). Extended shapes are clouds of softened point masses.
Free search: N in {2, 3, 4, 6, 8} point masses, log-uniform masses, positions in the unit ball, s log-uniform in
[1e-2, 1e4]; 300 random draws per case on the coarse grid, then hill-climb the best 5 for 60 steps; the best
configuration found is re-evaluated on the fine grid. Seed 20261207.

## Numerics
g_N analytic (Plummer-softened point masses, eps 0.05 for single masses, 0.1 for cloud members). P by FFT on a
zero-padded grid (pad x2). E0: the monopole field of a Plummer sphere of M_tot at the centre of mass is curl-free and
is added back analytically; only the residual is projected. Evaluation region: |x| <= L/2, box half-width L = 4 (E0),
6 (E1). Coarse grid 64^3, fine 128^3.

## Controls (must pass before any word is read)
- K1 off-centre point mass, E0, s = 100, monopole subtracted at the box centre (not the mass): projected field vs the
  analytic F within 0.05 < r < 1.5: max |d| <= 0.02 a0.
- K2 Kuzmin disc (point mass mirrored below the plane; nu g_N is curl-free off the plane, Brada & Milgrom 1995), s =
  100: projected field vs F at |z| >= 0.3: max |d| <= 0.03 a0.
- K3 grid ladder on the best configuration per case: |A(128) - A(96)| <= 0.03.
- K4 box ladder on the best E1 configuration: |A(L = 8) - A(L = 6)| <= 0.03.
- K5 footing: E0, A in a0 units equal on both footings to 1e-12.
A failed control -> GRADER FAILED for the case it guards.

## Words (per case, per footing)
A_max = the largest A found (families and free search together).
- A_max <= 2: CAPPED AT ORDER a0 (no arrangement makes more than twice a0).
- 2 < A_max <= 10: SHAPE-AMPLIFIED, MODEST.
- A_max > 10: SHAPE-AMPLIFIED, LARGE.
Beside each word: A_max x a0 in m/s^2, and the arrangement that gives it.

## Mutation (separate outputs mas1_MUTATE.*)
The engine's nu is replaced by 1/2 + sqrt(1/4 + 2/y) while K1's analytic reference keeps the law's nu: K1 must FAIL.

## By-hand expectation (before any number)
E0: a lone mass at high s gives A -> 1 (the bound). Shapes can push the projected field above its source's bound,
but not by much: guess A_max 1.0 to 1.4, CAPPED. E1: the background term adds up to F(g_e) = 0.76 a0 (canonical) when
the internal field opposes g_e, so guess A_max ~1.5 to 1.8, CAPPED. Either way the effect is ~1e-10 m/s^2.

## Lean
`decide` on integer instances of the printed A_max against the word lines; a MUTATE file that must fail.

## Not covered (stated)
The screened theory (zero in the Solar System by construction); time dependence; relativistic effects; dynamic range
beyond the grid (structure spanning many decades of scale could in principle add slowly, ~log of the range; not
tested beyond the fine grid's ~1:60); tidal (gradient) anomalies, which are what a probe through a saddle would measure.
