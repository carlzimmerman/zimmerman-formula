# OPR7 ADDENDUM A1: a stiffness that falls smoothly, mu(z) = mu_L (1+z)^p, in place of the sudden switch

2026-12-22. Written after the frozen grid's gates G1, G2, G4, G6 (own halos) and G7 had been seen, and committed alone before any number of this history from this lane. The frozen criteria, grid and word stand unchanged; this history gets its own word beside them.

## Not blind

- Seen in this lane before writing: G6 with own halos fails at every mu_L from 1 to 10 and every theta (worst difference 4.3 to 5.3 errors, growing with mu and levelling off at the bare law's); G7 passes only for mu between about 2.1 and 3.2 (canonical; alt nearly the same); G5 for theta 0.5 fails above 6.3.
- Also seen: G6 with the neighbours' halos at theta 0.8, mu 2, canonical (4.44 / 4.56 errors, FAIL). Still running or waiting when this was committed: the other three neighbour points, most of G5 at theta 0.8 and 0.95, G3, and the time runs of G8. The frozen word is therefore not yet written down.
- No number of this history had been computed by this lane at the commit. The program file `opr7_a1.py` (growth part) and a mode `power` in `opr7_time.py` were already written, but neither had been run.
- Told to this lane, from two other programs: the equal-loss k_c for mu_L 6.3 / 8 / 10 is 31/40/50 and 35/44/55 per Mpc at p 1.5, 90/115/143 and 99/126/158 at p 2, 242/307/383 (one program) at p 2.5; theta 0.8 moves it by about 1 or less.
- So I expect this history to FAIL AT G6, or at an earlier gate for p 1.5.

## The action

As in FROZEN_CRITERIA.md with mu(tau) = mu_L (1+z(tau))^p. Hand-chosen numbers: theta, mu_L, p (three, against five). Grid: p 1.5, 2, 2.5; mu_L 5, 6.3, 8, 10; theta 0.5, 0.8, 0.95 (36 members per footing).

## Gates, where they differ

- **G1.** (a) unchanged. (b) inertia for z 1e9 to 0 with this history. (c) the terms made by mu' now act at all times: the same two ratios over all redshifts, and today inside a held halo, where charge is lost at p |Xi|/c^2 per e-fold and the clock's extra mass term is compared with its gradient at the halo's edge. Line 1 per cent.
- **G2.** Same lines, at z 4e8 and z 3400.
- **G3.** Same program and lines.
- **G4.** The constant comoving k_c that loses as much power at k = 2, 5, 10 per Mpc and z = 2.2, 3, 4.2, smallest of the nine, with this action's own growth law. Two words: at least 30 (gas temperature free) and at least 100 (known). Members lying between FRS1's tabulated 14.2 and 30, or 30 and 100, are printed as such. FRS1's flux program was not run with a history. The word below uses the easier line, 30; the word with 100 is printed beside it.
- **G5.** mu today, so the frozen table at the same theta and mu_L is used as it stands.
- **G6, G7.** mu at each object's own redshift, never below mu_L. If the frozen table fails at mu_L and at every larger mu, up to the limit of no halo at all, no redshift can help and the gate fails without a new run. The no-halo limit (mu 1000) is run as the missing end point. If the frozen table leaves room anywhere above mu_L, the gate is run with mu at each redshift.
- **G8.** The same program, started from the static state at redshift 3 and followed to today with mu falling as (1+z)^p. Same outcome rule. p 2, theta 0.8, mu_L 6.3, 1e10 Msun, 5.41 M_b first, both footings; other cases as time allows, listed if not done.

Word rule: as FROZEN_CRITERIA.md section 6, on this history's own 36 members.

Termination line: OPR7 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
