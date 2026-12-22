# FEX5: the proof on paper

Setting: d = 2c/a0^2 = 1/(4 pi G). Flux V = K.Df g = d t g, with t = |g|/(a0+|g|), 0 <= t < 1. Equation: div V = f. n = g/|g|. Matrices P_ij = d_i V_j.
hs P = sum P_ij^2, tr2 P = sum P_ij P_ji = tr P^2, dv P = tr P. along P y = sum_i y_i d_i V. normal P y = sum_i <P_i, y> e_i (gradient of V.y with y frozen).

## Why it works
The derivative of g -> d t g is d t (I + (1-t) n n^T): stiffness d t across the field, d t (2-t) along it. The ratio is below 2 everywhere, also where g goes to 0 and the
equation loses its stiffness. So the flux, not the field, is the right unknown: div V = f is bounded, and curl V is small against the whole derivative of V.
No division by t ever happens.

## L1, algebra. P_i = m S_i + tau <S_i,n> n, S symmetric, |n| = 1, 0 <= tau <= m.
Let k = hs P - tr2 P = (1/2) sum (P_ij - P_ji)^2 >= 0 and b = S n, b' = b - <b,n> n. P_ij - P_ji = tau (b_i n_j - b_j n_i), so k = tau^2 |b'|^2.
hs P = m^2 |S|^2 + (2 m tau + tau^2)|b|^2 and |S|^2 >= 2|b'|^2 + <b,n>^2, so hs P >= (2m^2 + 2 m tau + tau^2)|b'|^2 >= 5 k. That is `low`.
`high`, for |y| = 1: let N = normal P y, A = along P y. |N|^2 - |A|^2 = <N-A, N+A>. |N-A|^2 = |(P-P^T)y|^2 <= k. |N|^2+|A|^2 <= hs P + <N,y>^2, and more exactly
<N,y> = <A,y>, and the tangential parts satisfy |N_T|^2+|A_T|^2 <= hs P. With x = |N-A|, z = |N_T+A_T|: x z <= (3x^2 + z^2/3)/2 and z^2 <= 2 hs P - x^2, so
x z <= (4/3)x^2 + hs P/3 <= (4/3)k + hs P/3, and 2k + x z <= (10/3)k + hs P/3 <= hs P. Since 2 tr2 P - hs P = hs P - 2k this is `high`. Equality is reached: the constant 2 is sharp.

## S, the sphere. Polar angle th from an axis, azimuth ph; F(th,ph) = f(r sin th cos ph, r sin th sin ph, r cos th). r^2 |tangential slope|^2 = F_th^2 + F_ph^2/sin^2 th.
Split F = m(th) + h(th,ph), m the mean over ph.
(i) circle: int h_ph^2 dph >= p^2 int h^2 dph. Parseval gives p = 1. Elementary: int h^2 = (1/2) mean over s of int (h(ph+s)-h(ph))^2 <= (1/2)(pi^2/3) int h_ph^2, so p^2 = 6/pi^2, p(p+1) = 1.3876 > 400/289 = 1.3841.
(ii) pointwise: sin h_th^2 + p^2 h^2/sin - p(p+1) sin h^2 = d/dth(p cos h^2) + (sqrt(sin) h_th - p cos h/sqrt(sin))^2, and h = 0 at both poles, so int int (h_th^2 + h_ph^2/sin^2) sin >= p(p+1) int int h^2 sin.
(iii) zonal: with N = m - c, c = (1/2) int m sin, k(th) = int_0^th N sin (k(0) = k(pi) = 0): int N'^2 sin >= 2 int N^2 sin. Either by the two squares
(N' sin + 2k)^2 >= 0 and int k^2/sin <= (1/2) int N^2 sin, or in z = cos th: (1-z^2)N'^2 >= 2N^2 - d/dz(4NK + 4zK^2/(1-z^2)) with K the primitive of N from -1.
The cross terms of m and h vanish. c depends on r continuously. Integrate over r with r^2 q(r^2). Coordinates in space: polar coordinates in the plane, twice.

## F2, identity. For smooth V and any constant or moving W: d_i(V_j d_j V_i - V_i div V) = tr2 - (div V)^2. Multiply by chi, integrate by parts. Weak version by F1.

## F4. chi = Psi(|x-z|^2), y = x - z, grad chi = 2 Psi' y. The right side of F2 is -int 2 Psi' <V, normal P y - (div V) y>. For each j the field Z_i = d_j V_i - delta_ij div V has no divergence,
so int 2 Psi'(|y|^2) c_j(|y|) y_i Z_i = 0 for every continuous c (2 Psi' c_j y is the gradient of a radial C^1 function of compact support). So V may be replaced by V - c(|y|), c from S applied to each component.
2 |Psi'| |V-c| |N| <= |Psi'| ( |V-c|^2/k0 + k0 |N|^2 ), k0 = 17/20, and S gives 289/400 / k0 = k0. (sum over components of |y|^2|grad V_j|^2 - (y.grad V_j)^2 = |y|^2 hs - |along y|^2.)

## L2. chi = 1 on B(R), test function. v = chi u, Gv = chi g + u grad chi, in H1 by FEX2.smoothApprox. In the Hilbert space H (closure of the pairs (phi, grad phi) in L2 x L2) solve
int <K.Df G + eps G, grad phi> + int w phi = int <K.Df Gv, grad phi> + int v phi for all phi (strongly monotone and Lipschitz map: contraction). Test with w - v:
eps |G|^2 + |w-v|^2 + int <Df G - Df Gv, G - Gv> <= eps int <G, Gv>, so |G| <= |Gv|, |w-v|^2 <= eps |Gv|^2, and |Df G - Df Gv|^2 <= C <Df G - Df Gv, G - Gv> pointwise. F = f + w - v.

## L3. Difference quotients: test with eta^2 D_h w shifted back; |D_h w| <= |h| |G| in mean square; so |D_h G| <= C_eps |h| on B(R'). Riesz: G has a weak derivative S in L2(B(R')), symmetric.
Mollify G: K.Df + eps is C^1 with bounded derivative m I + tau n n^T, m = d t + eps, tau = d t(1-t) <= m, so the flux has weak derivative P_i = m S_i + tau <S_i,n> n. L1 gives Good; the equation gives dv P = F.

## L4. For P good a.e., dv P = F, RadialFlux with Psi(t) = (t + r^2)^(-9/16) eta(t), eta = 1 for t <= 1, = 0 for t >= 4: 2 t |Psi'| <= (9/8) Psi + C 1_{1<=t<=4}; |N - F y|^2 <= (1+k)|N|^2 + (1+1/k) F^2 |y|^2; Good:
int Psi tr2 <= int Psi F^2 + (17/20)(1+k)(9/8) int Psi tr2 + C int_{B(z,2)} (tr2 + F^2) + C int Psi F^2, and (17/20)(9/8) = 0.956 < 1.
int_{B(z,2)} hs is bounded by the flux itself and F through F2 with chi = cutoff^2. int Psi f^2 is bounded because |x|^(-9/8) is integrable in space. So int_{B(z,r)} hs <= C r^(9/8), and F3 gives r^(9/8+2) = r^(25/8).
C does not depend on eps, z, r; the errors of L2 enter as r^(-9/8) eta, and eta is sent to 0 at fixed r. So the bound holds for the flux of g itself.

## C1. Campanato's argument: averages over B(x,2^-k) converge uniformly on balls; the limit is continuous and equals V almost everywhere.
## C2. |g| from |V|: |g| = (y + sqrt(y^2 + 4 a0 y))/2, y = |V|/d.
## C3. v(x) = int_0^1 <g'(s x), x> ds; mollify u to see that v is C^1 with gradient g' and u - v is constant.
