# SHO26, part 1a: own derivation, written before any file of SHO13 was opened

Only ADDENDUM_A7.md, FROZEN_CRITERIA.md and the task text (which states SHO13's claim) had been read. So the claim was known; its proof was not.

## 1. Set-up

S = K/2 Int sqrt(-g) [R - 2 J(Y)] + S_m, with K = c^4/(8 pi G). Signature (-+++).
Static metric ds^2 = -N^2 c^2 dt^2 + h_ij dx^i dx^j, clock at rest: a_i = d_i ln N, Y = h^ij a_i a_j, sqrt(-g) = N sqrt(h).
Write J = (a0^2/c^4) j(x), sqrt(Y) = (a0/c^2) x.

**Which sign of J' is gravity.** Weak field N = 1 + phi/c^2: the total static Lagrangian density is -(1/8 pi G)[|grad phi|^2 + c^4 J] - rho phi.
Varying phi: div[(1 + J') grad phi] = 4 pi G rho. So mu = 1 + dJ/dY, and dj/dx = 2x (mu - 1) = -2p with p = x(1 - mu).
The premise dJ/dx = -2p is confirmed, sign included. j(x) = j0 - 2 P(x), P = Int_0^x p. Newtonian pull of the same source: y = mu x = x - p.

## 2. Stress of the J part

S_J = -K Int N sqrt(h) J(h^ij d_iN d_jN / N^2).
- Lapse: rho = -(1/sqrt h) dS_J/dN = K [ J - 2 Y J' - 2 D_i(J' a^i) ].
- Spatial metric: T^ij = -K [ J h^ij - 2 J' a^i a^j ].

Uniform field (the divergence is zero), in units K a0^2/c^4, using Y J' = -x p:

| quantity | value |
|---|---|
| energy density | j + 2 x p |
| pressure along the field | -(j + 2 x p) |
| pressure across the field | -j |
| minus the trace | 4 j + 4 x p |
| active mass density, rho + sum of pressures | -2 j |

Zero field: rho = K j0, pressure = -K j0. So j0 > 0 is a positive cosmological constant, Lambda = J(0), and kappa^2 = 8 pi / j0.

**The divergence term.** -2 D_i(J' a^i) = +2 div p is the ordinary "phantom" mass density. It is of order a0/(c^2 r), against (a0/c^2)^2 for the rest,
so it is larger by c^2/(a0 r). In a real field "the energy density" of the J part is not j + 2xp but mostly this term. No constant can set it to zero.
The uniform field is an idealisation that drops it. With the redshift weight it is a boundary term: Int N rho = K Int N J + surface.

## 3. "Zero energy at strong field"

| quantity set to zero as x -> infinity | derivative in x | j0 it gives | rising p with finite level L | p = x/(1+x) |
|---|---|---|---|---|
| E1: energy density j + 2xp | 2 x p' | -2 Int x p' | finite, **negative** | j0 + 2 ln(1+x) - 2x/(1+x): minus infinity |
| E2: j (Lagrangian, active mass, pressure across) | -2p | +2 Int p | plus infinity | plus infinity |
| E3: trace, j + xp | x p' - p | Int (p - x p') | plus infinity | plus infinity |
| E4: average pressure, j + (2/3) x p | (2/3)x p' - (4/3) p | positive | plus infinity | plus infinity |
| E5: j with the level taken off, j + 2 L x | -2 (p - L) | -2 Int (L - p) | negative or minus infinity | minus infinity |

General j + k x p with p -> L > 0: finite only for k = 2, that is only for E1. Then the sign is negative because x p' >= 0.
If p rises as x^s without a level, the finite choice is k = 2/(1+s).

## 4. Gravitational field energy

A bound static system on shell: E = -L = (1/8 pi G) Int [x^2 + j] + Int rho phi, and Int rho phi = -(1/4 pi G) Int mu x^2. So
E = (1/8 pi G) Int [ -x^2 + j + 2 x p ]. The J part is j + 2xp again (consistent with E1) on top of the usual Newtonian -x^2.

But "against Newton" needs a choice of what is held fixed:
- **same field x**: excess = j + 2xp. This is E1, negative.
- **same source y**: excess E6 = -x^2 + y^2 + j + 2xp = **j + p^2**. Derivative -2p(1 - p') = -2 p dy/dx, which FALLS when y rises with x. Then j0 = +2 Int p dy:
  **the sign is reversed**, and for a p that does not fall the value is plus infinity, not a finite number.
- E7: Lagrangian (without the source term) at the same source: x^2 + j - y^2 = j + 2xp - p^2. Derivative 2 y p' >= 0, j0 = -2 Int y p' <= 0.
- E8: interaction of the extra pull with the Newtonian one: j + 2 y p = j + 2xp - 2p^2. Derivative 2 p'(x - 2p), which has both signs.
  j0 = 2 L^2 - 2 Int x p'. This **can be positive and finite**: p = x - x^2 up to x = 1/2, then level at 1/4, gives j0 = 1/8 - 1/12 = 1/24.

General j + 2xp - n p^2, p rising to L, p <= x: Int x p' >= Int p p' = L^2/2, so **j0 <= (n - 1) L^2**.
So n <= 1 is never positive. For n = 2 a positive value is possible but at most L^2; kappa in 0.45 to 0.63 needs j0 >= 63, so L >= 8 a0.

## 5. What I expect the true statement to be

1. For p that never falls and has a level L > 0: every combination j + k x p gives either an infinite j0 or (k = 2) a negative one.
2. "Zero or negative" is NOT true of all natural choices. The Lagrangian, the trace, the pressures and the total mass at fixed source give PLUS INFINITY.
   They fail because the value is not finite, not because of the sign.
3. A finite positive value needs a p^2 term with coefficient below -1. Bounded by (n-1) L^2.
4. The conclusion "no kappa in the window from a law with a level near a0" survives. The reason has two halves, sign and infinity.
