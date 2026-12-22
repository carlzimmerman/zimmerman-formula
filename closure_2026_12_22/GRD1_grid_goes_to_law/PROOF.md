# GRD1: the proof on paper

Notation. Rows R (0 to X) and z (0 to Z), centres c_i, faces f_i, widths d_i, gaps e_i = next centre (or wall) - c_i. mu = R dR dz. Two families of face vectors: on R-faces (slope across, slope along),
on z-faces the same. As functions: `fieldR` has the R-face vector on the block dual_i x cell_j, `fieldz` the z-face vector on cell_i x dual_j, and `pot` the cell value on cell_i x cell_j.
P(w) = K.Pf w, D(w) = K.Df w. sigma = Real.smoothTransition(2 s - 1/2), a smooth step from 0 to 1 inside (1/4, 3/4).

## Why it works
Both face families see the same field in the limit, each carries half of the energy, and P is convex. Convexity gives the lower bound for weak limits, sampling smooth functions gives the upper bound,
and the exact gap in the convexity inequality turns convergence of the energies into strong convergence of the fields. No smoothness of the solution is used.

## A. The abstract limit
A1 (pointwise gap). There is k > 0 with P(z) >= P(y) + <D y, z - y> + k min(|z-y|, 1) |z-y|^2 for all y, z. Along the line t -> y + t(z-y) the derivative of P is <D(.), z-y> (`Pf_line`), and
<D(y+tb) - D y, tb> >= (2c/a0^2) (1/2) min(t|b|/(8 a0), 1/2) t^2 |b|^2 (`SOB1.RN.formB_lower`, `SOB1.Df_eq`). Integrate in t, or compare derivatives.
A2 (functional). F(G) = int P(G) on L^2(mu; R^d): finite and continuous (|P(z) - P(y)| <= C(|y|+|z|)|z-y|), D maps L^2 to L^2 and is Lipschitz (`gB_lip`), F(H) >= F(G) + <D G, H-G> + k int min(|H-G|,1)|H-G|^2.
Gap to zero implies strong convergence: |b|^2 <= t^2 + (1/t) min(|b|,1)|b|^2 for 0 < t <= 1, so int |b|^2 <= t^2 mu(Omega) + gap/(k t).
A3 (continuum). A(x) = F(G0 + x.2) + <rho, w0 + x.1> on X0 is bounded below and coercive (P >= c|w|^2/(2 a0^2) - 2c, |x.1| <= C|x.2|). A minimising sequence: the gap at the midpoint makes the fields a
Cauchy sequence, |x.1| <= C|x.2| the potentials; X0 is closed. Unique for the same reason. The first variation along y in X0 gives the weak equation (`Pf_line`, dominated convergence, or: A(x+ty) >= A(x) and the
upper bound P(z) <= P(y) + <D y, z-y> + C|z-y|^2 from the Lipschitz bound of D).
A4 (limit). Let v_n be nearly least. For delta > 0 take r_n for the minimiser x: En(v_n) <= En(r_n) + eta_n, and En(r_n) comes within omega(delta) of A(x). So the fields are bounded (coercivity, and |P v - P r| <= C sum |T v - T r|).
Along an ultrafilter the weak limits exist and lie in w0 + X0, G0 + X0 with one and the same G' for all s. With the gap inequality at G = G0 + x.2:
En(v_n) >= F(G) + sum alpha_s <D G, T_s v_n - G> + <rho, P v_n> + k sum alpha_s gap(T_s v_n - G) - o(1), and the weak equation makes the limit of the middle terms A(x). Hence gap -> 0 and En(v_n) -> A(x).
Fields go strongly; potentials by |P v_n - P r_n| <= C sum |T v_n - T r_n| with delta -> 0. `tendsto_iff_ultrafilter` turns this into convergence along n.
A5 (Gamma, lower half): an ultrafilter on which En(v_n) <= c; bounded; weak limits; P_n(v_n) -> w' strongly, so w0 + x'.1 = w'; convexity gives A(x') <= c.
A6 (Gamma, upper half): the reached pairs form a closed set: choose delta = 1/k and switch k slowly.

## Row facts (used by all)
d_i > 0, c increasing, cells disjoint, duals disjoint, sum d_i = L. For i + 1 < N: e_i = (d_i + d_{i+1})/2; the last e = d/2. Fine e with e <= 1/2: d_i/2 <= d_{i+1} <= 3 d_i/2 (and d_i <= 2 d_{i+1}), d_i <= 2 c_i, c_{i+1} <= 4 c_i.
int over dual_i of R dR = e_i (c_i + next_i)/2; int over cell_i of R dR = ring i = d_i c_i. Integral of a step function = sum of values times products of lengths.

## P. Poincare
u = v - v' has wall value 0: u_ij = - sum_{k >= j} e_k s_ik with s the slopes across the z-faces, so u_ij^2 <= Z sum_k e_k s_ik^2; multiply by ring_i d_j and add up: sum_j d_j = Z.

## W. Weights
z-faces and the plane: the solver's weight is exactly half the block's measure. R-faces: the weight is e_i d_j f_{i+1}/2, half the block's measure is e_i d_j (c_i + next_i)/4. Inside, (c_i + c_{i+1})/2 = f_{i+1} + (d_{i+1} - d_i)/4, so the
ratio is 1 + O(e) with |d_{i+1} - d_i| <= e d_i <= e f_{i+1}; at the wall (c + X)/2 = X - d/4, ratio 1 + O(e/X), and (c + X)/2 >= 3X/4. P >= 0 and P(w) <= c|w|^2/a0^2. Masses: |sum (M_ij - int_cell rho) v_ij| <= e int |pot| <= e (mu + int pot^2)/2.

## D. Sampling
Every lattice slope of a C^1 function is a difference quotient along an axis over at most three cells, so by the mean value theorem it equals the partial derivative at a point within 3e of the block, or, in the first cell of a mirrored
row, that value times (c_1 - c_0)/(c_1 + c_0), which lies in [0, 1]. The gradient is uniformly continuous on the closed rectangle: the error goes to 0 uniformly outside the strips R < c_0, i = 0, j = 0, z < c_0, and is bounded by
2 sup|grad| in the strips, whose measure goes to 0. The wall slopes use the true wall values b = phi.

## F. The lattice has one solution
P is convex and strictly so at midpoints (`Pf_mid_le`, `Pf_strict_mid`), coercive, and all weights are > 0; the slopes across the z-faces with wall value 0 determine v on the cells (sum from the wall). Finite dimension: set v = 0 off the cells;
continuity and coercivity give a minimiser, strict convexity gives only one. DRV1's `formB_lattice_existsUnique` may be used instead.

## N. The smooth state
Abel summation: sum_i u_i hat_i(s) = u_0 + sum_{i} (next value - u_i) ramp_i(s), next value of the last cell 0; the derivative is sum_i slope_i sigma'((s - c_i)/e_i), supported in the duals. hats lie in [0, 1], add up to 1 - ramp_{N-1} <= 1, and vanish for s > L - e_{N-1}/4.
Smooth because Real.smoothTransition is. Bounds: in dual_i x R only slope_i counts; |sum_j s_ij hat_j(z)|^2 <= sum_j s_ij^2 hat_j(z) by convexity; int hat_j <= e_{j-1} + e_j <= C d_j; with R dR: int hat_i R dR <= C ring_i (also for i = 0).

## I. The same weak limit
Fix psi with support in [t, X-t] x [t, Z-t] and put q(R, z) = R psi(R, z), which is C^1 with compact support, so all integrals are plain ones. Everything to be compared is an average of one and the same family of numbers:
cell values v_ij (pot against smooth), slopes across R-faces n_ij (first component of fieldR; of grad smooth; of fieldz through mid and toFace), slopes across z-faces m_ij (likewise).
Each such average has the form sum_ij n_ij K_i(R) L_j(z) with K_i, L_j >= 0 supported within 3 cells of face (or centre) i, j and with int K_i = (1 + O(e)) e_i (or d_i), int L_j = (1 + O(e)) d_j (or e_j), for all i, j near the support of psi
(there are no axis, plane or wall cells there once 4e < t). The list of one-dimensional kernels: 1_cell, hat; 1_dual, sigma'((s-c)/e); the interpolation kernel (1 - wl_i) 1_dual_i + wl_{i-1} 1_dual_{i-1} (integral (d_{i-1} + d_{i+1})/2);
the central-difference kernel l_j 1_cell_j + (1 - l_{j+1}) 1_cell_{j+1} with l_j = e_j/(e_{j-1} + e_j).
Two such averages tested with q differ by at most C e |block| per number; |block| <= (2/t) mu(block) where psi is not zero; Cauchy-Schwarz: sum |n_ij| mu(block) <= (sum n^2 mu)^(1/2) mu(rectangle)^(1/2), and sum n_ij^2 mu(block) <= int |fieldR|^2.
This is where the neighbour condition is needed: with widths h, 3h, h, 3h the kernels keep a wrong integral and the transverse slopes get a wrong weight.

## Join (target 1 and 1b)
Suppose target 1 fails: there are eps and grids g_n, masses M_n, states v_n with e_n -> 0. Apply A with Omega = R x R, mu, d = 2, sigma = Fin 2, shares 1/2, X0 = closure of the pairs (phi, grad phi) of test functions, w0 = b, G0 = grad b, S = N -> N -> R,
P n = pot, T n = fieldR, fieldz, En = energy. Energy: W. Reached: D with phi_total = b + phi (test functions vanish on the wall, so the wall values agree). Weak limits: v_n minus the sample of b has wall values 0 (the faces are linear in (v, b));
N makes its smooth states a bounded sequence in X0, whose weak limit along the ultrafilter lies in X0 (closed subspace); I and density of C^1_c in L^2 give the same limits for pot, fieldR, fieldz. Potential controlled: P.
The bound |x.1| <= C|x.2| on X0: for a test function phi(R, z) = - int_z^Z d_z phi, so int phi^2 <= Z^2 int |grad phi|^2.

## Target 2 (space)
Polar coordinates: for h on R x R, int over the cylinder of h(R, |z|) dx = 4 pi int h dmu. For a test function eta put phi(R, z) = int_0^{2 pi} [eta(R cos, R sin, z) + eta(R cos, R sin, -z)] dtheta: C^1 on the plane, zero near the walls,
d_R phi = int (outward slope of eta), d_z phi = int (eta_z at z minus eta_z at -z). Then int <D(lift G), grad eta> dx = int <D(G), grad phi> dmu because D(lift G) = lift(D G). Weak gradient: for smooth phi, phi(R(x), |x_2|) is C^1 along almost every
line parallel to an axis and continuous, so integrate by parts on lines; then pass to the limit in L^2 with the polar formula.

## Target 3 (boxes)
Extend v by 0. The step function p of v on R^d and its forward slopes: slope_i(x) = (p(x + h_i e_i) - p(x))/h_i. Tested with SOB1's functions chi_(i,m): int slope_i chi = - int p(x) (chi(x) - chi(x - h_i e_i))/h_i dx up to the layer next to the wall, which goes to
- int p d_i chi; `SOB1.Box.H1_of_chi` puts the weak limit in V. Sampling the sine modes (`phi_partial`, `phi_face_zero`) reaches a dense set. Poincare along one direction. Then A with one family.
