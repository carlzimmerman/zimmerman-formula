# SHO35 round 1: media, written before sho35.py was run

Units a0 = 1. x total pull, p extra pull, y = x - p Newtonian pull. Adopted law p = x/(1+x).
Premise 1: the extra pull is what is left of the total pull. Premise 2: the loss goes as the square of the pull.

**Not blind.** The law is known, and the hand algebra in the "expected" column was done while this list was drawn up. No fit to rotation curves and no
kappa had been computed.

**First remark, true for every medium.** Given premise 1, the lost part is x - p = y, the Newtonian pull. So "the loss is quadratic at weak field" and
"y = x^2 at weak field" (flat rotation curves) are the same statement. Premise 2 is not a new fact about a medium; it is the weak-field law. What needs explaining is
(a) premise 1, (b) why the weak-field law has the power 2, (c) why the response is repeated many times.

**Restatement test** (SHO14): if the premises, before the weak-field law is used, already read x = c p/(A - p), they restate the answer.

| id | medium | equations | expected |
|---|---|---|---|
| M1 | gas of pull carriers that destroy each other in pairs | n = \|P\|, n(0) = x, dn/dt = -b n^2, one fixed time T | n(T) = x/(1 + bTx); a0 = 1/(bT) |
| M2 | flux lines that reconnect or cancel in pairs | dn+/dt = dn-/dt = -b n+ n- ; pull = n+ - n- | net flux does not change: no loss at all |
| M3 | scalar amplitude with a non-smooth loss fixed by a symmetry: the loss energy is unchanged when lengths are stretched, phi(X) -> phi(sX) | loss energy F(\|grad phi\|), F(s x) = s^D F(x) in D space dimensions; layer: q = x - e F'(x) | F ~ x^D, loss x^(D-1): the square for D = 3 only |
| M4 | relaxation along the clock's time | dP/dt = -(b)\|P\|P, P = g at the start, b made of c only: a0 = c/T | shape as M1; a0 follows the age |
| M5 | relaxation along the radius | dq/dr = -q^2/(a0 l), start at the centre or at a radius r0 | a0 ~ 1/(path length): differs from place to place |
| M6 | finite number of carriers (two states) | dp/dt = r x (1 - p) - d p, steady | p = x/(1+x) with r = d: SHO14 C2 |
| M7 | carriers made by the Newtonian pull, destroyed by the total pull | dp/dt = r y - d p x, x = y + p, steady | p = (r/d) y/x: law with one scale A = r/d; weak-field law comes out |
| M8 | gradient flow of the scale-free cubic energy | dP/ds = -grad_P(\|P\|^3/3), P(0) = g, unit s | Riccati: x/(1+x) |
| M9 | stack of n identical layers with one joint action | E = Sum e(p_(k-1), p_k) + t(p_n), p_0 = g; pull on matter side = -dE/dg = p_n | does it exist? to be proved or refused |
| M10 | Gaussian mode whose stiffness is raised by the pull | free energy ln(1+x) per mode, less the linear term x | U = x - ln(1+x): only after a term is removed by hand (SHO28 S4) |

Questions for each: premise supplied, premise assumed, what the depth is, why it is the same in every galaxy, curl-free total field and momentum, healthy action
(0 < 2p' < 2), where the lost part goes.

## kappa trials fixed now

| id | premise | value |
|---|---|---|
| T1 | M4 with T = age of the universe, 13.8e9 yr | a0 = c/T |
| T2 | M1 with T = 1/sqrt(4 pi G rho), the collapse rate of a medium of the dark energy's density | a0 = c/T |
| T3 | M7: A = r/d | free |
T = 1/H is SHO22's B6 and is not counted again.
