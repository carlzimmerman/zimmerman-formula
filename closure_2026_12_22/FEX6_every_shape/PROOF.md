# FEX6, the proof on paper (written before any Lean proof)

Setting as in FEX5. V = K.Df g is the flux, d = 1/(4 pi G), M the mass, k = sqrt(G M a0) = `flat K M`. "Body": measurable, bounded, zero outside a ball. FEX5 is used as proved, never as an assumption.

## 1. Edges and jumps (targets 1 and 2)

FEX5's argument uses continuity of the density f only to know that f is bounded and square integrable: L2 (`regularised`) needs f in L^2, L4 (`decay`) needs |f| <= m near the point. So the same proof gives the decay for every body, and FEX5's C1 to C3 then give the C^1 potential.
One thing is sharpened on the way: the constant is the same for all laws, bodies and places (`UnitDecay`), because the constants of `decay` and `BallPoincare` do not contain K. With f replaced by f times the indicator of B(z,4) only the values near z enter. The error of the regularised solution can be made as small as one likes; c is then taken as the average of V, which is at least as good as any other constant.
Existence (A2) as in FEX1/FEX2 with a source field H for f - f0. For bounded f - f0 (A1): FEX1's construction (integrate along the three axes in turn) is bounded from L^2 to L^2 on a fixed box, so a series of continuous sources adding up to f - f0 gives H; or the same formulas directly, with Fubini. Uniqueness is FEX2's `uniqueCore`, which never asks for a continuous f.

## 2. One estimate at every size (`FluxHolder`)

If g solves the equation with density f, then x -> g(s x) solves it, for the SAME law, with density s f(s x) and potential u(s x)/s. So the unit estimate holds on every ball B(z, rho), with rho^2 m^2 and the mean of |V|^2 over the ball on the right. Campanato's lemma turns the decay r^(25/8) = r^(3 + 1/8) into |V(x) - V(y)|^2 <= C |x-y|^(1/8).

## 3. Far away (target 3)

Finite energy against the round lump's field p means: with q = g - p the integral of |q|^3/(a0+|q|) is finite, so its part beyond |x| > R goes to 0. That bounds V in the mean of power 3/2, not 2: |V|^(3/2) <= C |g|^3/(a0+|g|).

- `LowMean`. On B(z, rho) let h(x) = (rho - |x-z|)^2 |V(x)|, largest at x1, delta = (rho - |x1-z|)/2. On B(x1, delta), |V| <= 4 |V(x1)|. Hence |V(x1)|^2 <= C delta^-3 int |V|^2 <= 2 C delta^-3 |V(x1)|^(1/2) int |V|^(3/2), so delta^3 |V(x1)|^(3/2) <= 2 C int |V|^(3/2), and rho^3 |V(z)|^(3/2) <= 8 delta^3 |V(x1)|^(3/2).
- With rho = |x|/2 and no matter there: |V(x)| <= A/|x|^2, so |g(x)| <= A'/|x|, for all large |x|.
- Outside its matter the round lump's flux is exactly P = M x/(4 pi |x|^3). Suppose |x|^2 |V - P| >= eps at a point x far out. By `FluxHolder` and the bound just found, |x|^2 |V - P| >= eps/2 on B(x, eta |x|), eta depending on eps only. As |V - P| <= C (|g|+|p|) |q| there, |q| >= c eps/|x| on that ball, so its share of the energy is at least a fixed number. But the energy beyond |x|/2 goes to 0. So |x|^2 (V - P) -> 0 (`FluxFar`).
- Reading g back: |g| = (y + sqrt(y^2 + 4 a0 y))/2 with y = |V|/d and |x|^2 y -> M/(4 pi d), so |x| |g| -> sqrt(a0 M/(4 pi d)) = k, along x/|x|.

## 4. Balance of forces (`Stress`)

For h > 0 and a test function phi >= 0 use ((u(x+hv) - u(x))/h) phi as a test function (C^1 with compact support; allowed by smoothing). The energy density Pf is convex, so V(g(x)) . (g(x+hv) - g(x)) <= Pf(g(x+hv)) - Pf(g(x)). Move the shift to phi and let h go to 0 from above: one inequality. From below: the other. So equality, with no second derivative of u. A signed phi is a difference of two nonnegative ones.

## 5. Force, torque, virial (targets 4 to 6)

Take phi_R = 1 on B(0,R), 0 outside B(0,2R), a function of |x| only, |grad phi_R| <= C/R.

- Force: the right side is at most C R^3 . R^-1 . R^-3 -> 0.
- Torque: use x_i phi_R in direction j minus x_j phi_R in direction i. V is parallel to g, so the inner terms cancel. The outer ones are at most C R^3 . R^-1 . R . R^-3 times something that goes to 0, because far away g points along x (target 3).
- Virial: sum over i of x_i phi_R in direction i. Inside: int phi_R (3 Pf - V . g). Outside, with g -> k x/|x|^2, V -> M x/(4 pi |x|^3), Pf -> d k^3/(3 a0 |x|^3) = M k/(12 pi |x|^3): int (V . grad phi_R)(g . x) -> - M k and int Pf x . grad phi_R -> - M k/3. Hence int f g . x = int (3 Pf - V . g) + (2/3) M k. The excess 3 Pf - V . g has derivative d t^3/(a0+t)^2 >= 0 in t = |g| and is at most d t^4/(4 a0^2), so it is nonnegative and integrable.

## 6. Numbers checked before the freeze

- Two unequal lumps on an axisymmetric grid: r g_r / k between 1.0009 and 1.0029 at r = 500 in all directions; net self-force over the sum of its parts 0.040, 0.016, 0.007 on three finer and finer grids (a first run gave 0.60: a sign error in the projection of g on the axis, mended).
- The virial for round balls and hollow shells with sharp edges, five masses and sizes from weak to strong field: both sides agree to 2e-6 or better; two lumps: to 1 per cent on the finest grid.
