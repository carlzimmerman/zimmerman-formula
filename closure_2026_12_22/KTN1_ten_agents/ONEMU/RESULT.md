**Canonical: NO SELECTION. Alt: NO SELECTION.** The answer is split. At the adopted mu_K = 1e9 per Mpc no steady galaxy is at work, at any kappa. At mu_K below about 83 km/s/V per Mpc (V the galaxy's flat speed) one exists at every kappa tried, 0.05 to 5, in an expanding space with an empty zone round the galaxy. Neither half picks a kappa.

2026-12-22. ONEMU of KTN1. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled. Not blind: the count and the scaling were done by hand first (`../board/ONEMU.md`). Reviewed by BREAKER: UPHELD WITH CORRECTIONS (`../BREAKER/ONEMU.md`); its six points are taken over here.

## Read this first
1. **The runs show that solutions exist. The scaling shows that nothing is selected.** Slow, weak galaxies see kappa only together with the mass, so no run at 6 to 3,000 km/s could have shown a selection. **Not run, and still open: a law at work at horizon strength** (V H/a0 or V/c of order one). Only there could one kappa be singled out.
2. At mu_K = 1e9 per Mpc the largest speed would be about 8e-8 km/s.
3. **This is not our expanding space.** In the steady solutions the outside holds Lambda and no cold dark energy. The changing runs have the smooth cold component only from about 3 join radii outward, with an empty zone put in by hand. What cold charge does when it falls onto the held clock was not computed.
4. Existence at every kappa rests on numbers and on a paper sketch for light galaxies (`PROOF.md` 5). It is not a full proof.

## Premises
The adopted action (QX17, stress of QX17D), one constant mu_K, Lambda, a round ordinary mass. L* left out inside (it moves a smooth galaxy by 3e-6, QX17B); outside it is off by itself. Lapse, metric and the clock's slope continuous. Clock charge at rest not negative: my choice, the stricter one. No premise names a value of kappa.

## What follows
- **Equations** (`onemu_derive.py`). At rest, the known static ones with both mu_K terms. Flowing: (r^2 K P)' = k r^2 mu_K^2 (n - 1)/n^3, n the clock's lapse, k a constant near 1. The metric function is not in it, so the clock passes the cosmological horizon smoothly at every a0. The trouble VAC1 GAP met there belongs to a clock held out to the horizon.
- **Count.** Two free numbers, the level of the clock and the place where it lets go. One condition: the lapse settles far out. That leaves one free number, the charge the galaxy holds. If charge must not be negative, single solutions are left. In neither case is a condition left over for kappa.
- **Where it lets go** is forced: only where its charge at rest is not positive.
- **Scaling.** (kappa, mu_K, M, r, X) -> (t kappa, mu_K/t, t^3 M, t r, t^2 X) turns slow, weak solutions into solutions, changing ones too. A rule for all masses can fix at most kappa mu_K c/H: a trade, not a value. The unchanged number is mu_K^2 X r/a0. My board first had mu_K to the first power, which is wrong (PROVER). The wrong form was in no program and in no conclusion.
- **The limit.** H_L = 55.8 km/s/Mpc is the rate of Lambda alone. Deep in the law a join exists up to mu_K V/H_L = 1.485; there two solutions meet, beyond it there is none. At V H_L/a0 = 0.001, 0.01, 0.1 the limit is 1.58, 1.69, 1.84. **So V_max is about 83 km/s divided by mu_K in 1/Mpc at nearly every kappa: to about ten per cent up to 0.001, more above it** (up to a quarter at 0.1). The small rest does move with kappa. At fixed mu_K the forbidden mass goes nearly as 1/kappa, so the forbidden kappa moves with the mass and selects nothing. With charge of either sign the deep limit is at least 2.46. BREAKER's own program finds the same radii and the same end.

## Numbers
**Full metric, centre to 1.3 horizon radii** (`onemu_full.py`): 17 of 17 solved, remainder in the equations below 3e-6, clock speed squared not negative (down to -4e-9 of its scale, rounding), horizon crossed near 5,380 Mpc. Join radius in Mpc for V = 200 km/s:

| kappa | canonical, mu_K 0.05 / 0.2 per Mpc | alt, 0.05 / 0.2 |
|---|---|---|
| 0.05 | 0.916 / 0.962 | 0.858 / 0.901 |
| 0.5 | 0.418 / 0.439 | 0.392 / 0.412 |
| 5 | 0.193 / 0.203 | 0.181 / 0.191 |

Also V = 3,000 km/s at mu_K 0.02 and 60 km/s at 0.5.

**A changing universe, with an empty zone round the galaxy** (`onemu_time.py`, weak field, scale factor 0.5 to 2): 12 of 12 for kappa 0.1, 0.5, 2, both footings, mu_K 0.5 with V = 60 km/s and mu_K 5 with V = 6 km/s. No clock lines cross. The galaxy's shells move by at most 2 per cent. Pull over form B's law: 1.000, 0.996, 0.955 at 0.1, 0.3, 0.6 of the join radius. All are at mu_K V/H_L = 0.54, well below the limit. **The two solutions that meet at the limit were not run in time;** one of such a pair is often unstable.

**How far the law holds** (`onemu_table.out`, canonical, half the largest V): join at 11 to 257 r_M for mu_K 0.5, law within 10 per cent out to 9 to 210 r_M (r_M: where the ordinary pull is a0). The table was stopped to free the queue. The canonical rows are complete; at mu_K 1e9 only the largest V is given, no join was run. Missing: all alt rows.

**How far a clock can be held at all** (`onemu_hold.out`, no Lambda, no join asked for, charge not negative): at most 3.0/mu_K, for mu_K r_M from 0.01 to 1e5. The law holds within 10 per cent to at most 0.85/mu_K.

## At mu_K = 1e9 per Mpc, and for HALO and NOGO
- 1/mu_K is 206 AU. **So the clock is held to about 600 AU at most and the law to about 175 AU,** while r_M of a 200 km/s galaxy is 14 kpc canonical, 12 kpc alt (kappa 1/2). The run ends at mu_K r_M = 1e5; the galaxy has 1e7, and the numbers have settled by then. On paper: held radius below pi/mu_K while the clock's potential is below its far value (`PROOF.md` 7). This agrees with BHS1 (4c), FPC1 A5 and CLF1.
- V = 200 km/s asks for mu_K below about 0.4 to 0.5 per Mpc. The pairs ask for 2 or more (WGH1's floor: 2.28 / 2.58). **As a reason against stiffness 2 this is conditional:** it holds for steady, single, round halos with no cold charge around them.
- Above the limit the empty clock just outside should fall back on the halo in about one turning time. This is from the sign of (v^2/2)'', not from a run.
- **Escape:** a halo that is still being fed is not steady. Not solved here.

## Values tried
kappa put in: 0.05, 0.1, 0.25, 0.5, 1, 2, 5 (0.456 was planned and not run). None proposed, none came out. mu_K: 0.02 to 50 per Mpc in solutions (50 only in the weak field table, canonical); 1e9 only through the limit and the held radius.

## Walls
No value of kappa is given, so walls 1, 2, 4, 5 and 6 have nothing to act on. Wall 3 (time): the joined state is kept while the universe grows fourfold, for halos well below the limit only.

## Checks and faults
- Controls that must fail do: `onemu_derive`, `onemu_deep` (Lambda left out: no join at any mu_K), `onemu_join`, `onemu_time`.
- `onemu_full`: my first control did not bite. It flipped a second-order term, and four of four rows still passed (`onemu_full_MUTATE_weak_control.out`). The new one leaves the first-order mu_K term out inside the galaxy and tests with it in: remainder 2.3e-2 against a line of 1e-4, exit 1. It was run on one row only.
- `onemu_join.py`: a first run was stopped (exit 143). A complete run now exists (exit 0) and is the one in the folder.
- My first scan for the limit stepped over the two solutions where they nearly meet (it gave 1.60 and 1.36 for one row on two grids). Repaired; the limits above are from the repaired scan.
- My first board note said the record demands charge that is not negative. It does not (HLT1).
- `onemu_hold.py` and `onemu_table.py` have no control of their own; they use the equations and solver of `onemu_join.py`.

## Not shown
A law at work at horizon strength; shapes that are not round; cold charge flowing in; halos above the limit; the pair of solutions at the limit in time; strong bodies; L* together with the join; a rigorous existence proof.

## Nearest rows
K111 (a regular solution always exists, weak field), K266, K268, K269 (flowing clocks, another action), K024 (Lambda cancels), VAC1 GAP and REVIEW_D's repair (a). New: the same mu_K inside and outside, the join, the way through the horizon, the limit on mu_K V.
