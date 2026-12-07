# MAS1 D1 (POST RESULT, not blind): method fix after the frozen run's controls failed

Written after the frozen run (`run_mas1.txt`) and before any D1 number. The frozen words stay as printed: **GRADER
FAILED** on every case, both footings (K1 0.114 vs 0.02; K3 0.034-0.119 vs 0.03; K4 0.042-0.115 vs 0.03). The frozen
A_max (1.737-1.793 a0, all below the CAPPED line of 2) are information only.

## Diagnosis (from the frozen run's own numbers)
1. K1: the frozen K1 subtracts the monopole at the box centre while the mass is off-centre. At high s the residual
   then falls as 1/r and the box edge cuts it (~a0 x offset / L). Production runs subtract at the centre of mass.
2. K3 / K4: A rises with resolution (E0 1.657 / 1.712 / 1.762 at n 64 / 96 / 128). The softened masses (eps 0.05) are
   narrower than the grid spacing (0.0625 at n 128), so the residual handed to the FFT carries unresolved structure
   at every mass.

## The fix (engine v2)
Every member's own near field is removed analytically before the FFT and added back after it:
  S_j = F_Plummer(m_j, x_j, eps_j) - F_Plummer(m_j, x_j, 0.5)   (curl-free, local: zero well outside 0.5)
  E0: residual = F - F_Plummer(M, COM, 0.5) - sum_j S_j;   E1: residual = [F(g_N + g_e) - F(g_e)] - sum_j S_j.
Curl-free parts project to themselves, so this is exact in the continuum; the residual is smooth on the scale of the
arrangement, not of eps. Search space, seed, families and grids exactly as frozen; the free search is re-run from the
frozen seed under v2.

## D1 checks (lines fixed here)
- D1a: the frozen K1 at L = 4, 6, 8 (fixed h): diagnosis 1 CONFIRMED if err(8) <= 0.6 err(4).
- D1b grid ladder (replaces K1 and K3): best configuration per case, v2, n = 96, 128, 160 at the frozen L:
  |A(160) - A(128)| <= 0.03.
- D1c box ladder (replaces K4, and now also run on E0): same h, L = 4 vs 8 (E0) and 6 vs 8 (E1): |dA| <= 0.03.
- D1d: K2 (Kuzmin) and K5 (footing, SI) re-run under v2, frozen lines.
- D1e: the bound in the cancellation-free form f(y) = 1 / (sqrt(1/4 + 1/y) + 1/2): max < 1 and strictly rising.
Words via D1: the frozen word lines (CAPPED <= 2 < MODEST <= 10 < LARGE), read only if D1b-D1d pass for that case;
otherwise GRADER FAILED (D1) with the ladder trend printed. Adopts nothing.
