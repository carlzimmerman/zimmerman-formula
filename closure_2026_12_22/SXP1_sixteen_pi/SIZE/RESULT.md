**NO SELECTION canonical / NO SELECTION alt.** Given S1 to S4, none of the five ways fixes s. The reason is short: in the unit that empty space itself sets, s is only the strength of the law's cubic term, so nothing about empty space can know it.

**After review (BREAKER2, `../../SXP2_five_other_premises/BREAKER/SIZE.md`): UPHELD WITH CORRECTIONS.** Added by the lead; where this page differs, the review holds. In way 4 the running of xi is missing; with it s runs as well, d ln s/d ln mu = -al/(4 pi^2 xi), and no value is picked, which strengthens the word; in way 5 cuts of 8.9 to 11.3 k0 land in the window, so the three listed cuts step over it; ripples of third order do see s, together with hbar; NO SELECTION is the lane's word and TRADE is the word of the row H = 2 pi A. The strong-field joins of way 1 were not redone by the reviewer.

SXP1, route SIZE, 2026-12-22. Not blind: 16 pi was known, and part of the algebra was done by hand before the plan was on the board. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Units c = 1, K = 4 pi G.

## 1. The general reason

Energy (A^2/K)[w(x) + s], x = K|P|/A, w = -x - ln(1-x). Put **B = A sqrt(s)**. Then

energy = (B^2/K)[1 + w(sqrt(s) K P/B)/s] = B^2/K + K P^2/2 + sqrt(s) K^2 P^3/(3B) + ...

- H^2 = 2 B^2/3. The number s is gone from empty space. **It first appears at third order in P.** (Lean: `rescale`, `empty_blind`.)
- B is a constant of integration and can have any value. So a condition on empty space or on its small ripples holds for every s > 0 or for none. The other pure numbers go along as m^2/s, l^2 s and beta/s (m = mu_K/A, l = L* A, beta the blend's scale found by BUILD).
- Slow weak galaxies: (s, m, l, beta) and (s/t^2, m/t^2, l t^2, beta/t^2) have the same solutions, with masses times t^3. There s appears only in m/s, l s and beta/s.
- What is left: the law at work at horizon strength and near the speed of light (way 1), and quanta (ways 3 to 5).

So "why is the vacuum energy s units?" and "why is the cubic term this strong?" are one question. kappa = sqrt(4 pi/s) canonical, sqrt(4 pi 0.685/s) alt.

## 2. The five ways

**1. Existence: NO SELECTION.** Steadily expanding empty space exists for every s > 0 and for no other s. P is zero at its horizon. The energy is convex in (P, A) together for every s >= 0: that fixes a sign, not a size. ONEMU's join for every kappa reads here: light enough bodies are joined for every s and every m; its limit is a speed, V/c < 1.485 sqrt(2s/3)/m, so it trades s for m.
*The piece ONEMU leaves open.* Full metric, m = 0, bodies of radius 4, 10 and 30 GM, law at work out to the horizon scale, 14 values of s from 0.001 to 100000. Bodies are joined at every s, without gaps in mass. The largest mass, in units of the one whose pull at the surface is cancelled by the expansion, rises steadily with s. No s is marked. Examples (mass = whole pull at the surface):

| s | 4 GM | 10 GM | 30 GM |
|---|---|---|---|
| 0.001 | 0.26 | 0.21 | 0.18 |
| 1 | 0.63 | 0.55 | 0.48 |
| 34.4 | 0.81 | 0.75 | 0.68 |
| 50.3 | 0.82 | 0.76 | 0.70 |
| 100000 | 0.97 | 0.95 | 0.94 |

Beyond that mass the clock would let go inside the body; that case was not solved. The limit moves with the body, so it cannot select.

**2. Duality with the flux: NO SELECTION.** Let q be the slope of the energy in A. The energy has degree 2 in (P, A), so its full transform E*(g, q) has degree 2 as well, and an exchange P <-> pull, A <-> c K q is possible. This is new beside OFFSET, where the mirror of the law alone forced s = 0. At zero pull the exchange needs c = 1/(2s), which any s can meet. With the mirror sign it then holds through fifth order **for every s**, and fails at sixth order by x^6/(36 s), which is zero for no finite s. Without the mirror it fails at third order by -2/3, free of s. So form B has no exact duality of this kind at any s. Taking c = 1 by hand gives s = 1/2, a MISS, and still no duality.

**3. The flux: NO SELECTION; hbar stays.** On the four-sphere, A times the flux is 8 pi^2/(K H^2), twice hbar times the horizon's entropy, and the sphere's action is minus once that. Both hold H alone (Lean: `flux_blind`). The flux by itself, 12 pi^2/(K s A^3), does hold s, but only together with A. A quantum of flux makes s A^3 come in steps whose unit holds hbar and one more free constant. It fixes A at best, not s. The weight exp(+entropy) pushes H to zero and also sees B alone. I stop there.

**4. G carried by a field f: a new row, not S1 to S4. NO SELECTION / NO SELECTION.** Exact symmetry allows V = lam A^2 f^2 + al f^4 + be A^4, so it no longer forbids a separate vacuum constant (al f^4).
- *Steady G in empty space forces lam A^2 f^2 + 2 be A^4 = 0* (Lean, for be = 0: `steady_G`). With be = 0 that is **s = 0**. With be < 0 a second number balances the rest energy.
- If G may drift (al = be = 0): H is constant and f grows as exp[2 xi/(1+4 xi) H t]. This works for every s and adds a free number xi.
- *Running*, one loop of f, flat space: d lam/d ln mu = +3 al lam/(2 pi^2), d al/d ln mu = +9 al^2/(2 pi^2), d be/d ln mu = +lam^2/(8 pi^2). A resting point of lam with lam > 0 needs al = 0; then **every** lam rests, though be still runs. No s is picked. Loops of gravity and of P are not computed, and no sign is claimed for them.

**5. A loop or geometric factor: NO SELECTION if the cut reads only A; MENU otherwise.** Then a term with L loops is c_L eps^L units of A^2/K, eps = hbar K a0^2/c^7 = 3.6e-123 (canonical), 5.2e-123 (alt). Only L = 0 is free of hbar, and that is s itself, put in. A cut at the law's own strong-coupling scale k0 loses hbar, but it is a choice, and s goes with its fourth power: three usual cuts give 0.0063, 9.9 and 158, on both sides of the window.

## 3. Every value tried (nothing dropped)

| reading | s | kappa canonical / alt | errors off |
|---|---|---|---|
| duality, c = 1 by hand | 1/2 | 5.01 / 4.15 | +86 / +86 |
| Lambda = A^2 | 1/2 | the same | +86 / +86 |
| rest term A^2/(16 pi G) | 1/4 | 7.09 / 5.87 | +125 / +125 |
| rest term A^2/(4 pi G) | 1 | 3.55 / 2.93 | +58 / +58 |
| rest term A^2/G | 4 pi | 1 / 0.83 | +10 / +10 |
| H = A: equal temperatures | 3/2 | 2.89 / 2.40 | +46 / +46 |
| H = 2A | 6 | 1.45 / 1.20 | +19 / +19 |
| **H = 2 pi A** | 6 pi^2 = 59.2 | **0.461 / 0.381** | +0.1 / +0.1 |
| cut k0, 2 pi k0, 4 pi k0 | 0.0063, 9.9, 158 | 44.5, 1.13, 0.282 / 36.9, 0.93, 0.234 | +832, +13, -3.3 / +829, +13, -3.3 |
| steady G (new row) | 0 | none | |

Twelve readings, eleven different values, one inside 2 errors. **That one is no result.** It is the old value a0 = cH/(2 pi). Its 2 pi is put in by hand, and the same premises give 2.89 when the two temperatures are set equal. By the criteria it is a MENU and reads TRADE. The 14 values of s in way 1 are inputs, not proposals.

## 4. Walls

1: s is kappa in other words, and stays so. 2: premises were on the board before the program; section 1 and parts of ways 2 to 4 were known by hand. 3 to 6: no number is claimed, and form B at fixed A is unchanged.

## 5. Weakest steps

1. **Strong fields are numbers, not a proof**: round, steady bodies, m = 0, charge not negative. With m > 0 near the speed of light only the trade is argued. Collapse, rotation and a changing universe are not covered.
2. Way 2 tests one kind of exchange. A map that mixes in the metric or the clock was not tried.
3. Way 4's running leaves out gravity and P.
4. A complete quantum theory, or another reason from outside the action, could still give s. That would reopen this.

## 6. Checks and nearest rows

`size.py`: all checks pass, exit 0 (`size.out`); it repeats ONEMU's join radius (0.7371 against 0.7368). The control exits 1 with five failures (`size_MUTATE.out`). **The first run failed that one check** (`size_first_run.out`): I had compared radii using the whole pull at the surface in place of the ordinary mass. Only the comparison was changed; the tables came out the same.
`SIZE.lean`: 5 theorems, exit 0, standard axioms, no sorry; it does not cover ways 1, 2 and 5. Statements for a prover: `../board/SIZE.md`.
Nearest: KDL1 C1, C4 and C6 (blind to a0 through second order), K293, K594, K144 and K329 (flux quanta), K626 and K755 (two-field scale symmetry), K754, K768 to K772, OFFSET, QUANTUM section 5, NOGO theorem 1. New at most: s as the cubic term in the vacuum's unit, the duality with the flux, steady G forcing s = 0, joins at horizon strength for every s tried.

*With this symmetry kappa is one free pure number, to be measured.*

Termination line: SXP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
