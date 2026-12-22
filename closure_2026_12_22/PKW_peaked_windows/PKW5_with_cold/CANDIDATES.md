# PKW5 CANDIDATES: the peaked-window law joined with cold dark energy

Committed alone, before the lane's first number. Rules: `../FROZEN_CRITERIA_PKW5.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED; m is chosen by hand (3 decides, 4 beside). Footings canonical / alt, never pooled. Cold dark energy is a gravitating component, not a particle.
Known before this file: BLW6 (own lane), PKW's quick looks, PKW3's RESULT, PKW4's CANDIDATES. Nothing here is blind.

## 1. Notation

b, k = ordinary matter and cold dark energy smoothed over variance s per axis, cosmic means included. q_b = Lap b, q_k = Lap k. c = -s q_b/(3 b), w = max(c,0)^m.
A = a0/(G sqrt(s)), u = b/A. e(u) is PKW's. Phi0(u) = u^2 e(u), phi = dPhi0/du. The extra slope at fixed c is x = d[b^2 e w]/db = A w phi(u). Newton's slope in the same units is d(n^2)/dn = 2n, so a cold part k stands for 2k.

U = -2 pi G Int ds Int d3x (b + k)^2 - 2 pi G Int_{sqrt(s) >= L} ds Int d3x V. The first term is Newton of everything. L = 84.4 / 89.5 pc.

## 2. The three energies

- **J0:** V = b^2 e(u) w(c).
- **J1:** V = Int_0^b [x(beta, c) - 2K]_+ dbeta at fixed c, with K = k.
- **J2:** the same with K = max(-s q_k/3, 0). An even cold background has K = 0. The mean of the ordinary matter stays inside b, so it still lowers c.

phi should rise with u (PKW4's convexity; checked first). Then the bracket is open from u1 on, where phi(u1) = t = 2K/(A w). Write **Lb = (b - A u1)_+**, the ordinary matter that acts, and **Q = Phi0(u) - Phi0(u1)** (0 if u < u1).

## 3. Both variations

At fixed c and K: dV/db = [x - 2K]_+. dV/dc = A^2 w'(c) Q (the terms in dt cancel). dV/dK = -2 Lb. With dc/db = -c/b and dc/dq_b = -s/(3b):

| | V_b | V_qb | cold part |
|---|---|---|---|
| J0 | A w phi - (c/b) A^2 w' Phi0 | -(s/3b) A^2 w' Phi0 | nothing |
| J1 | [x - 2k]_+ - (c/b) A^2 w' Q | -(s/3b) A^2 w' Q | V_k = -2 Lb |
| J2 | [x - 2K]_+ - (c/b) A^2 w' Q | -(s/3b) A^2 w' Q | V_qk = +(2s/3) Lb where q_k < 0, else 0 |

Extra potential on ordinary matter and light: -2 pi G Int ds S_s[V_b + Lap V_qb]. On cold dark energy: -2 pi G Int ds S_s[V_k + Lap V_qk]. S_s is the smoothing itself. The potential on ordinary matter is also what light reads.

**Where the reaction goes.** All forces come from one U that depends on relative places only, so force and counterforce agree in all three (checked by numbers: galaxy moved inside its halo, both pulls worked out separately).
- J0: only between ordinary matter and ordinary matter.
- J1: the cold part loses the pull of the ordinary matter that acts, window by window. The reaction has a net charge -Lb.
- J2: the reaction is a Laplacian, so its **net charge is zero**: cold dark energy is pushed out in the middle of a window (inside sqrt(3) widths) and pulled in further out. The outskirts of a halo are therefore pulled harder than by Newton, not less. Its size at 0.5, 1 and 2 R200 is printed.
- In J2, when the law wins outright, ordinary matter still feels 2(k - K), the part of the cold that is no lump. That is more than "the stronger wins". It helps the lenses and may cost SPARC.

**Small ripples.** On an even mixed background (k = X b, X = 5.41) with contrast ripple c: J1 opens only if c^m phi/u > 2X, J2 only if c^(m-1) phi/u > 2X. For small c both are shut and nothing changes, reaction included. To be proved (Lean). A lumpy web opens J2 before J1.

## 4. How each row is graded

- **Halos, lenses (KRR, Li), X-COP, groups:** BLW6's graders, halos and answer formula, the galaxy a point for the lenses. Lone lens sums, as BLW6; the shared-window sum is left open.
- **SPARC:** discs in the plane with quick_look's method; every point gets a factor on the hand rule max(law, b + c) as in BLW6, from the same ring model; UGC02953's gas as an exponential disc of the measured mass; printed also without that galaxy. Mass-to-light free per galaxy.
- **Growth, lumpy box:** lognormal web as BLW6, 128^3, ordinary matter mixed with the cold part; boxes of 120 and 60 Mpc for k 0.05 and 0.2; responses at z 0, 0.5, 1, 2, 4, 8 put into the growth equation. Two readings: (i) BLW6's, the long wave of the extra **potential**; (ii) the long wave of the extra **force on the matter**, density times pull, summed over both kinds. (ii) is the one that respects momentum. **Growth holds only if the total is within 2 per cent in both.** Left out: windows under a cell, ordinary matter lagging or gathering, the web's own change of shape. A linear pass is exact (section 3).
- **Order and stop:** lenses and SPARC, then growth. If J2 fails SPARC or growth, the later rows (groups, X-COP, discs) and soundness are not run for J2, and that is said.
- **The question:** YES if on that footing, m = 3, J2 is lower than J1 on both KRR and Li **and** J2's growth holds. Else NO, with the reason.

Controls: no cold part gives PKW (a point mass the law within 2 per cent); e = 0 gives Newton with halos; pulls match the energy's differences; J1 at K = 0 equals J0. MUTATE: e's deep constant times 2/3; exit 1.
Candidates in all: J0, J1, J2 times m = 3, 4: six.

## 5. Odds, now

J2 lower than J1 on both lens rows 0.75; Li passes for J2 0.3, KRR 0.07; J2 SPARC 0.6; J2 growth 0.4 (mixed lumps of the web open its windows); YES 0.35; JOINS 0.02; JOINS BUT FOR 0.4; DOES NOT JOIN 0.58.

Termination line: PKW5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
