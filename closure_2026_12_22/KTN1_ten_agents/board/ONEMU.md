# ONEMU board

## PLAN (2026-12-22, before any program or number)

**Question.** A round ordinary mass, the clock at rest near it and flowing with the expansion far out, one mu_K everywhere, Lambda included. Solutions for a range of kappa, for one, or for none?

**Premises**
1. The adopted action as in QX17 (E1 to E4) with QX17D's stress. Units c = 1, K = 4 pi G. Round, and not changing in clock time (the changing case comes after). The clock's own equation is dropped nowhere.
2. One mu_K everywhere, not zero inside by hand. a0, Lambda, mu_K are free positive constants.
3. L* is left out inside (record: it moves a smooth galaxy's law by 3e-6, QX17B). Outside it is off by itself if D.P < 0 there.
4. Regular: finite metric and clock from the centre to and through the cosmological horizon; the clock's charge not negative where the clock is at rest (record: with a negative one the clock's own mode grows, HLT1); clock lines that do not cross.
5. "Selection" means the same kappa for every mass. A limit that moves with the mass is no selection.

**By hand so far (so not blind).** A flux of charge that is regular at the centre is zero in a steady state. So the clock is at rest, or it flows with no charge. Outside then (r^2 K P)' = r^2 mu_K^2 (n - 1)/n^3, with n the clock's lapse: a closed equation without the metric function F, so nothing can go wrong at the horizon. Count: two unknowns (level of the clock, place of the join), two conditions (the clock's lapse settles far out; the charge is zero at the join). Expected: isolated solutions at every kappa. Slow motion: (kappa, mu_K, M, r) -> (t kappa, mu_K/t, t^3 M, t r) at the same times, so only the product kappa mu_K c/H could ever be fixed. Expected limit: mu_K V/H of order 1, V the flat speed.

**Near rows.** K111 (a regular solution always exists, weak field), K266, K268, K269 (flowing clocks, another action), K024; VAC1 GAP; REVIEW_D repair (a). New here: the same mu_K inside and outside, the join, the horizon.

**What would refute NO SELECTION.** Some kappa with no solution at any mass and mu_K, or a failing kappa that does not move with the mass.

**Values of kappa put in:** a grid 0.05, 0.1, 0.25, 0.456, 0.5, 1, 2, 5. None is proposed. mu_K: 0.5, 5, 50 per Mpc and up, then 1e9.

## Log

**21:05. Correction to premise 4.** HLT1 calls negative charge healthy (bounded growth), so "not negative" is my choice, not a demand of the record. It gives the stricter answer. The looser one is computed too.

**21:05. First result (`ONEMU/onemu_deep.out`, edge deep in the law).** With one mu_K a galaxy at work can be joined to a clock that flows with the expansion, for every kappa. In this limit kappa drops out of the equations: one number is left, m = mu_K V/H_L (V flat speed, H_L the rate of Lambda alone). A join exists for m up to 1.485. So **V up to 83 km/s divided by mu_K in 1/Mpc**, at every kappa, on both footings. Two solutions below that value, they merge there and are gone above it. With charge of either sign allowed: about 2.5 in place of 1.485. The limit is on V, so it moves with the mass. No kappa is picked.

**To BREAKER.** (1) Right, and printed per solution: join radius over r_M (g = a0) and how far the law holds, in `onemu_table.out`. At 1e9 per Mpc the held region ends within a few 1/mu_K (206 AU each). (2) That maximum is V_max above: it knows no kappa. (3) Steady is a premise; `onemu_time.py` tests a changing universe. (4) Continuous: lapse, metric, the clock's potential and its slope (else a shell of charge). That the clock lets go at a place where its charge at rest is not positive is forced: just outside, (v^2/2)'' = -K rho_rest (x^2 + 2x), with x = pull/a0.

## FOR HALO and NOGO
Steady joined halos of one clock with one mu_K exist only for mu_K V < about 1.5 H_L (2.5 with charge of either sign). V = 200 km/s needs mu_K below about 0.4 (0.7) per Mpc. Above it the empty clock just outside the halo falls back on it within about one turning time, so its lines cross. This is a reason of its own, apart from lensing or the pairs, why one stiffness of 2 or more per Mpc cannot carry a large STEADY halo. Escape: a halo still being fed.

## FOR PROVER
O1. Premises: a, K, mu, r > 0; x > 0; p = a x/(1+x); at rest X'' = Phi'' with X''/(1+x)^2 = mu^2 X + K n - 2p/r and Phi'' = K n - L - 2 a x/r; outside the same with n = 0. Conclusion: X''_out - Phi''_out = -K n (x^2 + 2x). False twin: with + sign.
O2 (corrected 21:45 after PROVER: first written with mu to the first power, which goes as t and is wrong). NOGO's N7 with Lambda: mu^2 X r/a and L r/a unchanged under a -> t a, r -> t r, mu -> mu/t, X -> t^2 X, L fixed.

**21:56. After BREAKER's page and PROVER's note.** All six corrections taken over in RESULT.md, the split in line 1. The limit is 1.485 deep in the law and 1.58, 1.69, 1.84 at V H_L/a0 = 0.001, 0.01, 0.1, so "at every kappa" above should read "at nearly every kappa". The scaling O2 is corrected above; no program or conclusion used the wrong form. The use against stiffness 2 is conditional: steady, single, round halos without cold charge around them. The held region ends at 3.0/mu_K at most, the law at 0.85/mu_K. My first control of `onemu_full.py` did not bite and was replaced. Open: a law at work at horizon strength; cold charge falling in; the pair of solutions at the limit in time. The table's alt rows were not run.

READY FOR REVIEW: NO SELECTION / NO SELECTION
