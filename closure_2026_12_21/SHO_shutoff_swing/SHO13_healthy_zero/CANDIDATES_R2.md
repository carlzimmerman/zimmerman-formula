# SHO13 candidates, round 2

Written after round 1 was run and before any number of this round. Not edited afterwards. Same conventions; D = Int (p_inf - p) dx.
Each entry changes exactly one premise of a round 1 entry that died.

What round 1 showed: Z1, Z6, Z7, Z8 all give the same V = -2D < 0 for a law with finite D. Zero of J at a finite field has the right sign but
V = 2G(field) trades kappa for the field. Zero average over a volume has the right sign and is a pure number, but is far too small.

| id | from | premise that killed it | changed to |
|---|---|---|---|
| M1 | Z1 | the removed term is linear in the total pull x | linear in the Newtonian pull y (P1 speaks of the Newtonian regime). V = 2 p_inf^2 - 2D |
| M2 | Z1 | the energy is compared at equal total pull | at equal source, so both the integral and the removed term are in y. V = -2 Int (p_inf - p) dy = p_inf^2 - 2D |
| M3a | Z2 | log scale a0 | the de Sitter acceleration c^2 sqrt(J(0)/3) of the state itself. V = -ln(V/3) |
| M3b | Z2 | log scale a0 | c sqrt(G rho), rho from J(0). V = -ln(V/(8 pi)) |
| M4 | Z10 | the volume is the sphere around a body | the static patch of the de Sitter space made by V itself, clock at rest in it, no back-reaction: x = sqrt(V/3) r/sqrt(1-r^2), V = 3 Int_0^1 2G(x) r^2 dr |
| M5 | Z10 | the averaged quantity is the Lagrangian | the energy density V + 2W, same sphere |
| M6 | Z10 | the sphere ends at gN = a0 | it ends where the extra pull equals the Newtonian pull, y = 1/2 |
| M7 | Z1 | the level pull stays in the law | it is taken out of the law itself: p - p_inf is the extra pull, and P1 is used unchanged |

By hand while writing: M1 needs p_inf >= about 7 for kappa = 1/2, since D >= 0; with mu >= 0 I expect D >= p_inf^2/2, so M2 <= 0 and
M1 <= p_inf^2. M3a and M3b should give V of order 1. M7 gives -2D again and makes the pull negative. For law S (D infinite) M1 and M2 need the
log removed as well; the scale is taken as a0.

Not new, not counted: removing the level pull only above the field x = p_inf equals M1; a falling pull (RAR kernel) in Z6 gives back
P1 and SHO1's 0.984; zero at the de Sitter acceleration is SHO2 section E (no solution).
