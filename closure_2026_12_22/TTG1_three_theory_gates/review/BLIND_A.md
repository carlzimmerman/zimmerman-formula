# BLIND_A: written before opening anything of the lane except FROZEN_CRITERIA.md

2026-12-22, 13:47. Read so far: FROZEN_CRITERIA.md, ARA3 frozen criteria (gate table), ARA2 frozen criteria lines 59 to 61, SYN11A RESULT, SHO31 RESULT.
My programs: `a_layer.py`, `a_layer_run.py` (+ `.out`), `a_frw.py` (+ `.out`), `a_zero_point.py` (+ `.out`).
Order of thinking, stated honestly: the sorting in section 2 follows from the derivation in section 1 and was made before my own numbers of section 4 came out; this file was written after them.

## 1. Static weak field, key and filter in

N = 1 + Phi, h = (1 - 2 Psi) flat, 16 pi G = c = 1, V = T_ee/2 = xi K0^2 (K/K0)^n. The static Lagrangian is
-4 dPhi.dPsi + 2|dPsi|^2 + 4 dPhi.deta - 2|deta|^2 - 4 deta.dphi + 2 W_Q(|d K phi|) - V eta^2 - rho_b Phi - rho_c (Phi - eta).

- Psi: lap Phi = lap Psi. Light and ordinary matter see one potential.
- Phi: lap(Phi - eta) = (rho_b + rho_c)/4 = 4 pi G (all). **Ordinary matter and light feel Newton(all) + eta. The cold component feels Phi - eta = Newton(all).**
- eta: lap phi = rho_b/4 + (V/2) eta = 4 pi G rho_b + (T_ee/4) eta. The cold density drops out because it sits on N e^-eta.
- phi: 4 lap eta = 2 K div(W_Q'(|v|) v/|v|) + **C div[ (dl^2/dX)/a0 n J ]**, v = grad K phi, n = unit vector of grad C phi, J = Int_0^1 ds grad(exp((1-s)A) P) . grad(exp(sA) phi), P = div(W_Q' v/|v|), A = (1/2) D l^2 D.
  The extra term is a pure divergence smoothed over 1 kpc: it adds no total mass. Checked in one dimension against differences of the energy (the change is 0.1148, my formula 0.1142 on a grid whose law part is off by the same amount).
- Without key and filter: (1/2) W_Q' = g - g_N, that is g^2/(a0+g) = g_N.

## 2. What must be positive, and which lines the gate needs

(a) Expanding universe. Eliminating lapse, curvature, eta and phi on slices of uniform p (own algebra, linear terms cancel, determinant exact):
  det = 256 S k^8 (1+e)^2 R, **R = 1/S + V/(2k^2) + (1+c) - (1+c)^2 (1-r)/(1+e)^2**, S = (W''/2) x filter^2, e = 3(rho+P)/(4k^2), c = rho_cold/(4k^2), r = rho_rad/k^2, k physical.
  eta R = -rho_b D_b/(4k^2) at short waves. Because e >= 3c, R > 1/S + V/(2k^2) > 0 always: no zero for any S > 0, any z, any k.

(b) Static field. eta can be eliminated point by point (V > 0). What is left is one functional of phi: Int [ (4 lap phi - rho_b)^2/(4V) + 2 W_Q(|d K phi|) ].
  One answer needs its second variation positive: **lambda(a) + 2 k^2/V > 0**, lambda = half the law's second variation over Int |grad a|^2.
  With V -> 0 phi is fixed by rho_b alone and eta follows explicitly: one answer whatever the sign of lambda. So a negative lambda is not by itself a sickness. For matter waves the growth rate squared is 4 pi G rho_b (1 + lambda): a negative lambda means weaker pull, not a runaway.
  The runaway to fear is lambda growing without limit with k. It cannot come from the key: the key only sees C phi (1 kpc), and the filter's derivative with respect to l^2 is a bounded operator, so the key adds a bounded piece that dies for waves shorter than about 2 kpc. At points where the filtered pull changes sign lambda stays finite because l > 0: lambda_max = 0.636/sqrt(g' l), g' in a0 per length.

| line | needed for the gate's own text? |
|---|---|
| H1a | needed (an extra mode has no guaranteed sign; the condition must stay second class with the filter in) |
| H1b | needed |
| H2a | needed |
| H2b, first half (law's own second variation with the key live above 0) | **stricter**. ARA2's bracket "strict convexity, d(x mu)/dx > 0" is the pointwise law, W'' > 0, which holds; here two fields share the constraint and the pair is elliptic through 4 deta.dphi whatever the sign of lambda |
| H2b, second half (reduced operator with the range term positive) | **needed**, and at every redshift, not only today: 2k^2/V falls as E(z)^-n |
| H2c, factor 1.05 | **stricter**; the text needs only: finite, converged once the near length is resolved, not rising at short waves |
| H2c, not rising with resolution | needed |
| H2d | sufficient, not necessary. Stricter; if missed the real operator must be shown positive |
| H2e, one solution for the lapse | needed (second lapse = extra mode) |
| H2e, the 10 per cent share | a sufficient sign, stricter |

H3 as for form B: one global time, so it holds in that reading; light cone line FAILS beside it.

## 3. My rule, before seeing any number of the lane

- **FAILS**: an extra mode or a wrong-sign kinetic term with filter and key in; R <= 0 anywhere; a zero or negative mode of the reduced operator for a field that can exist; growth rate squared rising without limit at short waves; a second lapse at real sizes.
- **NOT DECIDED**: a needed line was not computed for this action, or only by a program with an error that touches it, or not converged, or I find a plausible case where a needed line may break and cannot settle it.
- **PASS**: every needed line computed with the key live and holding, my own attack finds nothing, even if a line marked "stricter" is missed; the miss must then be a finite, grid-independent change and be printed beside the word.
- By the letter: one missed line of H1a to H2e means "not PASS by the letter".
- Where I expect trouble, if any: the second half of H2b at high redshift. If clumps make lambda about -0.05 for waves of 2 to 6 kpc, 2k^2/V drops to 0.05 at E = 17 to 22 (z about 9 to 10) for n = 8 and at E = 10 to 12 (z about 6 to 7) for n = 10.

## 4. My numbers for the layer (6 kpc, mean pull 0.12 a0, l_lo 0.0338 pc, l_hi 30 pc, X_c 0.12, L_c 1 kpc)

W'' is infinite where v = 0 but integrable. On every cell I use its exact mean for v linear in the cell, [W'(v+) - W'(v-)]/(v+ - v-). Known answer: uniform field 1 + lambda = 2.0076 (closed form 2.0072 + the key's small part). The hand-written second variation agrees with differences of the energy to 7e-5, its key part to 0.1 per cent.
"Bump" = a Gaussian bump in the pull; "mass sheet" = the pull steps by that amount. The task's words allow both.

| case | dx 4 / 2 / 1 pc: 1+lambda, key frozen | key live | live/frozen | lowest lambda, live |
|---|---|---|---|---|
| (i) bump | 2.0072 on all three | 2.0077 | **1.0002** | 0 |
| (i) mass sheet | 9.4186 / 9.4185 / 9.4184 | 9.4168 / 9.4167 / 9.4166 | **0.9998** | 0 |
| (ii) bumps, draw 1 | 3.071 (dx 2) | 3.057 | 0.996 | -0.037 |
| (ii) bumps, draw 2 | 2.341 / 2.347 / 2.341 | 2.690 / 2.688 / 2.690 | **1.149 / 1.146 / 1.149** | -0.047 / -0.047 / -0.048 |
| (ii) bumps, draw 3 | 2.573 / 2.565 / 2.563 | 3.070 / 3.070 / 3.068 | **1.193 / 1.197 / 1.197** | -0.008 |
| (ii) bumps, draws 4 to 8 | 2.37 to 2.57 | 2.84 to 3.04 | **1.16 to 1.23** | 0 to -0.079 |
| (ii) mass sheets, 8 draws | 3.7 to 37 | same to 1e-5 | 1.0000 | 0 to -0.044 |

- So a mixture of clumps raises the largest growth rate squared by up to 23 per cent, and gives the law's own second variation small negative values. Both are finite and do not depend on the grid.
- Waves shorter than 2 kpc: live and frozen agree to five digits, and 1 + lambda falls with the wavelength (2.49, 2.27, 1.93, 1.35 for waves under 2000, 500, 200, 100 pc). No rise at short waves.
- The mass-sheet cases put the top wave where the pull changes sign inside a region of short l; there my grid does not resolve l = 0.034 pc and I use lambda_max = 0.636/sqrt(g' l) instead (19 for a pull changing by 1 a0 over 30 pc).

## 5. H2a

R above. Smallest value over z 0 to 1100, k from 1e-3 of the horizon to 1/kAU, S from 2e-33 to 1e3, both footings, n 8 and 10: 1.0e-3, which is 1/S at S = 1e3. Always above 1/S + V/(2k^2) by algebra.
