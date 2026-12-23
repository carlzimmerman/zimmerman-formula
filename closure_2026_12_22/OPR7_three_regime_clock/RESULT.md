# OPR7: one written action with three regimes of the clock's stiffness, graded at the same numbers

**Canonical: FAILS AT G6 (lensing of lone galaxies), for the halo that ends where the stiffness sets in. Alt: FAILS AT G6, for the same halo.** Graded apart, never pooled.

**Read this with it (addendum A2, below): ordinary halos fail G6 too, on both footings.** So G6 alone does not rule this clock out. The clock misses by more (4.6 to 5.1 errors with neighbours, against 2.5 to 4.2).

2026-12-22. Criteria frozen in 572d0751d6 before any scan. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Cold dark energy.

## In plain words

One action with all three regimes can be written down, and it is healthy: no ghost and no runaway from redshift 1e9 to today, through the switch. It meets the early-universe, growth and forest limits, and rotation curves on the two counts that vote. It then fails on light. Its halo ends where the stiffness sets in, so far out a lone galaxy bends light too little: outside, the model has 0.10 to 0.25 of its inner signal, the data 0.81. That is 4.3 to 5.3 errors at every member of the grid. A softer clock outside today would help, but not enough at 1 per Mpc, the softest tried.

**Which halo.** G5, G6 and G8 rest on CLF3's halo: one piece, ending where the stiffness sets in, nothing beyond. If the same equations also allow charge at rest further out, behind an empty gap, this word does not cover it.

## The action (weak field)

L = -|grad phi|^2/(8 pi G) - rho_b phi + (a0^2/4 pi G) [u^2/2 - J(u) + eta(u, S)], with Xi = phi + chi_t + |grad chi|^2/2, u = |grad Xi|/a0, S = mu(tau)|Xi|/a0, tau = t - chi/c^2, and mu(tau) falling from mu_E to mu_L round redshift z_s.

- J, form B's law. eta, CLF3's soft-where-held term. mu(tau), CTS1's stiffness in the clock's own time. The action joins repository pieces; it is not claimed as published or as new.
- **Five numbers chosen by hand, none derived: theta, mu_L, mu_E, z_s, w.**
- Its equations were derived and agree with differences of the action in all three branches to 4e-7 (`opr7_action.out`).
- Below the term's second branch, u and S separate: eta = S^2/2 - theta (u - ln(1+u)). This is why AKD1's ghost does not appear.

## Gates

| gate | canonical | alt | number |
|---|---|---|---|
| G1 health | **PASS** 144 of 144 | **PASS** 144 of 144 | least inertia 0.050 of (mu^2 + k^2), positive throughout; terms made by the switch at most 1.3e-4 (line 1e-2) |
| G2 early universe | **PASS** 144 | **PASS** 144 | mu 8.900e6 at T = 0.1 MeV (line 8.890e6 / 8.889e6) and at z 3400 (line 198); passes because mu_E was chosen to |
| G3 growth, CMB lensing | **PASS** 133 of 144 | **PASS** 133 of 144 (no footing enters) | all members with mu_L 2 and up pass: dchi2 at most 0.01 (line 4), amplitude at most 0.05 per cent (line 7.2), T^2 at least 0.843 (line 0.835). The 11 that fail all have mu_L 1, on T^2 |
| G4 forest | **PASS** 144 | **PASS** 144 | smallest comoving k_c at z >= 2.2 is 8.1e3 per Mpc (line 200) |
| G5 rotation curves | passes at mu_L <= 6.3 / 8 / 10 for theta 0.5 / 0.8 / 0.95 | <= 6.3 / 8 / 8 | at mu 6.3, theta 0.8: 0.7 per cent of 153 galaxies on (a), 0 on (c), line 5. [FAILS THE STRICT COUNT] (b) from mu 3 to 4 up |
| **G6 lone-galaxy lensing** | **FAIL, 144 of 144** | **FAIL, 144 of 144** | worst difference 4.3 to 5.3 / 4.4 to 5.3 errors (line 2) |
| G7 groups, at their own depth | only mu_L 3, theta 0.95 | the same | passes between about 2.1 and 3.2 (canonical, all theta); at mu 4 to 10 the pull is 0.3 to 1.1 dex too strong |
| G8 the switch | see below | see below | not decided; cannot change the word |

- **Neighbours' halos** do not rescue G6 (theta 0.8): 4.56 / 4.62 errors at mu 2, 5.06 / 5.08 at 6.3.
- **Which gate decides.** Before G6, 115 (canonical) and 109 (alt) of 144 members are left; after it none. G6 is the only gate that empties the region alone.
- **Same word with G5's strict count (b)**, from 37 and 25 members left.
- **With G6 failing only at 5 errors, the word is FAILS AT G7** on both footings: 19 members are left (mu_L 1 and 2), and none of them passes the groups. The groups' window lies between the grid's steps, so this second word is FRAGILE to the grid.
- **Pairs, quoted and not voted:** OPR5's floor is 2.28 / 2.58 per Mpc.

## G8: what the switch does to a halo

- **Bookkeeping, derived.** While mu falls, the action puts energy into the halo at the rate -(a0^2/4 pi G) times the integral of eta_S |Xi|/a0 mu'. It is paid from the clock charge's rest energy: N c^2 + E is kept. The charge lost is about 1e-6 of dilution. The energy lifts the halo. This identity was not checked numerically through the switch.
- **Time program, checks only.** A static halo stays put for 5 Gyr. Small ripples ring at the expected rate (232.7 against 232.6 per Gyr^2). A halo stretched by 3 per cent rings and its shells cross after 1.5 Gyr, at constant mu; beyond a crossing these equations say nothing. Shell number was not varied, so this crossing is not shown to be physical.
- **NOT RUN:** a halo followed through the switch, the infall of a cloud after it, 1e11 Msun, the largest charge. So whether a halo survives the switch is **open**.
- A halo with only the cosmic share of charge, 5.41 M_b, ends at 5.89 r_M: 22 per cent (canonical) and 31 per cent (alt) of the SPARC galaxies have points beyond it.

## Controls

CLF3's stored counts 32 of 32; CTS1's stored values; MK1's lensing at mu 0 and 3 on both footings; MK1's group bracket and interval; AKD1's ghost at redshift 3400; static halo, energy and ripples. All PASS.
Sabotage (`opr7_join_SABOTAGE.out`): with the switch removed, the word moves from G6 to G2 on both footings, as it must. G3 was not recomputed without the switch; G2 comes before it.
Rerun from nothing after a reboot: all 48 own-halo lensing points agree with the first run (largest difference 0e+00 errors, every PASS or FAIL the same), and the groups' output is identical.

**Second look by the lead session, with its own code** (halo built outward by trial, not inward from a table; own projection; from the lane only the measured ratio 0.811 +- 0.137 was taken): the halo's edge agrees to about 1 per cent at 14 of 15 places, and at the fifteenth (theta 0.5, mu r_M 0.3, larger than any lens here needs) once a table of the check that ended too early is allowed for. Far out the light is 0.13 to 0.20 of its inner share at every theta and mu_L from 1 to 10 on both footings, which is 4.5 to 4.9 errors short. No halo at all gives 0.13, an endless one 1.00. So G6's failure does not hang on this lane's program. All galaxies together only; types and neighbours were not redone.

## Weak points

- The word holds for the one-piece halo only.
- G6 has 2 errors as its line. At 5 errors instead, the word moves as printed above; members at mu 1 to 3 lie close to that line, and the grid's steps matter there.
- The neighbours' halos were run at four points, not on the grid.
- G2 is met by choice, not by a prediction.
- Inside a host of 300 km/s at mu 6.3, theta 0.8, the law would reach only 5 kpc round 1e10 Msun, if the clock is held at the host's depth (reported, no vote).

## Not tried

Charge at rest beyond a gap. (The equations here do not settle it: far outside a lone halo a small extra charge is pulled inwards, since the clock's pull is screened and gravity is not, but a heavy outer shell changes the clock's depth and is not excluded by that.) Motion in pairs and round hosts; clusters; the CMB's own spectra; rotation curves above z_s; health beyond leading order; what follows once shells cross; mu_L below 1.

## What would decide it

Whether a heavier halo with charge beyond a gap exists at rest and is reached; then G6 again with it.

Files: `opr7_*.py` with their `.out` and `.json`, `DEPARTURES.md`. The smooth history of `ADDENDUM_A1.md` is in the last section; its word stands beside the one above, not in its place.

## Addendum A1: the stiffness falls smoothly, mu = mu_L (1+z)^p

**Canonical: FAILS AT G6. Alt: FAILS AT G6. Both for the halo that ends where the stiffness sets in.** Not blind; the addendum was committed alone (de8fd9bd31) before any of its numbers. 36 members per footing: p 1.5, 2, 2.5; mu_L 5, 6.3, 8, 10; theta 0.5, 0.8, 0.95. Three hand-chosen numbers in place of five.

| gate | members that pass, canonical / alt | number |
|---|---|---|
| G1 health | 36 / 36 | least inertia 0.050; terms made by mu' at most 5.5e-6, inside held halos today (theta 0.8, mu_L 5, p 2.5) |
| G2 early universe | 36 / 36 | mu at T = 0.1 MeV at least 4e13 (line 8.9e6); at z 3400 at least 9.9e5 (line 198) |
| G3 growth, CMB lensing | 36 / 36 | dchi2 at most 0.001; T^2 at least 0.991 |
| G4 forest, line 30 (gas temperature free) | 33 / 33 | equal-loss k_c, theta 0.8, mu_L 5 / 6.3 / 8 / 10: p 1.5: 27 / 34 / 43 / 54; p 2: 79 / 99 / 126 / 157; p 2.5: 191 / 241 / 306 / 382 per Mpc |
| G4, line 100 (temperature known) | 18 / 18 | p 1.5 never; p 2 from mu_L 8; p 2.5 always |
| G5 rotation curves | 27 / 24 | the frozen table, mu today |
| **G6 lone-galaxy lensing** | **0 / 0** | 5.2 to 5.3 errors at every mu from 5 to 10, and 5.33 with no halo at all (line 2) |
| G7 groups | 0 / 0 | the pull is already too strong at mu 5, and more so at higher mu |

- **The word is the same with the forest line at 30 or at 100**, with 24 / 21 members left before G6 at line 30 and 12 / 10 at line 100.
- **Why G6 needed no run with mu at each lens's redshift.** An earlier lens sees a stiffer clock, so mu is never below mu_L. The gate fails at every tabulated mu from 5 to 10 and at the end point of no halo. That it fails between 10 and that end point is read from the levelling off, not computed.
- **Check from outside.** The equal-loss k_c agrees within 1 per Mpc with the second of the two programs quoted in the addendum, wherever both have a value; the first is about 10 per cent lower.
- **Not run:** G8 for this history (a gate before it had emptied all members); a sabotage run of its own; FRS1's flux program with a history; the neighbours' halos at the redshift of the lenses. While mu falls, the switch-free history still puts energy into held halos, 1 to 5 per cent of a halo's own per Gyr today at p 2.5.

## Addendum A2: ordinary halos through the same gate. G6 DOES NOT SEPARATE, on canonical and on alt

Rule committed alone in cdcf489029, after OPR7's word was known and after a rough estimate by the lead; not blind. Program `opr7_a2.py`, output `opr7_a2.out`. The gate's own program and lines, with ordinary (NFW) halos in place of this action's halo.

Largest miss in errors, canonical / alt (line 2):

| halo | own halo only | with neighbours' halos | outer over inner light, with neighbours (sky 0.811 / 0.809) |
|---|---|---|---|
| ordinary, cut at R200 | 4.57 / 4.57 | 4.18 / 4.19 | 0.258 / 0.257 |
| ordinary, out to 3 R200 | 3.22 / 3.22 | **2.52 / 2.53** | 0.492 / 0.490 |
| ordinary, masses doubled, out to 3 R200 | 3.25 / 3.25 | 2.51 / 2.52 | 0.491 / 0.490 |
| this clock, theta 0.8, mu_L 2 | 4.89 / 4.93 | 4.56 / 4.62 | 0.212 / 0.203 |
| this clock, theta 0.8, mu_L 6.3 | 5.28 / 5.30 | 5.06 / 5.08 | 0.142 / 0.139 |

**What it means.**
- All three ordinary forms fail, so FAILS AT G6 is not by itself a reason to drop this clock. The frozen words of this page and of addendum A1 stay as they are.
- **The misses are not equal.** Ordinary halos that go on to 3 R200 miss by half an error past the line and meet the gate's chi-square (5.9, line 9.49); this clock misses by 2 to 2.5 errors more. A2's sentence that OPR7 would then be "no evidence that this clock does worse than ordinary halos in light" goes too far. What this gate says is: worse than ordinary halos that reach far out, about as bad as ordinary halos cut at R200. No significance was worked out for the difference.
- So far out (0.8 to 2.6 Mpc for the median lens) much of the light belongs to the surroundings. The gate counts only catalogued neighbours.
- The like-for-like light tests, with ordinary halos and surroundings in the same fit, are CLF5 and KWH1: the one-piece halo is ruled out at 5 per Mpc and above and strained at 3.5; the whole halo with its shell is not objected to by light at 3.5 and 5.

**Limits.** The two narrow fails depend on the halo recipe (Moster et al. 2013 with Duffy et al. 2008, no scatter, taken at redshift 0.25 while the lenses' median is 0.31; satellites get a central galaxy's halo). The doubled masses are not an independent form: the gate's free mass factor falls from 0.84 to 0.61 and undoes most of it. The lead's rough estimate (3.6 to 4.9 on own halos) was too high for the far-reaching form. No sabotage run. The output's KWH1 row is not to be used (DEPARTURES.md 16c). **A blind second program agrees (OPR7B, f66690280b, asked without these numbers):** ordinary halos cut at R200 fail there too, by 4.5 errors on own halos and 4.1 with neighbours, on both footings. There this clock's best member (theta 0.95, mu_L 1) misses by 3.8 / 3.9, no worse than ordinary halos; its three other members by 4.5 to 5.1. OPR7B did not run ordinary halos to 3 R200 with neighbours. So: not separated, and no firm ranking.

**Checks.** MK1's own-halo numbers at mu 0 and 3 return within 2.2e-5 errors on both footings; the neighbours' kernel agrees with the own-halo projection within 2.3e-5.
