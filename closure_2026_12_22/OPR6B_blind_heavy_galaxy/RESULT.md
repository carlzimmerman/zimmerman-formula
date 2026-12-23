# OPR6B blind result: heavy galaxies CANNOT TELL whether a clock with mu_K of 2 to 6 per Mpc is allowed

2026-12-22. A second program for OPR6, written from its criteria (2ac366359a) alone. No program, output or result of that lane was opened, so **nothing here is compared with it yet**. Plan: `PLAN.md`. Changes: `DEPARTURES.md`. Curves in more detail: `BLIND.md`.

| | canonical | alt |
|---|---|---|
| **Word** | **CANNOT TELL, FRAGILE** | **CANNOT TELL, FRAGILE** |
| Why: lensing misfit at the best mu_K, 14 points | chi2 61.5 (p 7e-8) at 3 | chi2 66.1 (p 1e-8) at 2.58 |
| Lensing at mu_K = 0 | chi2 75.1 | chi2 76.8 |
| Rotation curves alone | GAP LEFT [NO TEST THERE] | GAP LEFT [NO TEST THERE] |

## In plain words
- **The lensing profile fits no value of mu_K.** At 0.035 Mpc the data show about half the model's signal in both mass bins; at 0.223 Mpc the heavier bin shows twice as much. The extra pull changes neither enough. The criteria say that a best fit this bad gives no verdict.
- **Extra pull does help the lensing a little:** chi2 falls by 13.6 / 10.6 at the best joint mu_K. A shift in mass does not do the same job: mu_K = 0 already takes +0.16 / +0.10 dex and stays worse. This is not evidence for such a clock; any unseen matter round the lenses looks the same.
- **The curves stop too far in.** Half end before 0.40 of R_3. They turn against the extra pull only above about 4 to 5 per Mpc.

## Curves and lensing together (Z: distance from the best value, in errors; Zf: what these data could show)
| mu_K | canonical chi2_L | D_S | Z | Zf | alt chi2_L | D_S | Z | Zf |
|---|---|---|---|---|---|---|---|---|
| 0 | 75.1 | 0 | 3.1 | 0 | 76.8 | 0 | 2.3 | 0 |
| 2.28 | 65.6 | 1.9 | 1.4 | 1.1 | 67.8 | 4.0 | 0.5 | 1.2 |
| 2.58 | 63.8 | 2.6 | 1.0 | 1.3 | 66.1 | 5.5 | 0 | 1.5 |
| 3.5 | 59.2 | 6.6 | 0.5 | 2.4 | 61.9 | 12.5 | 1.7 | 2.8 |
| 4.2 | 57.3 | 12.2 | 2.0 | 3.4 | 59.9 | 22.0 | 3.2 | 3.9 |
| 5 | 56.5 | 23.6 | 3.8 | 4.8 | 58.8 | 40.2 | 5.2 | 5.6 |
| 6.3 | 56.8 | 63.0 | 7.4 | 7.9 | 57.4 | 100.2 | 9.3 | 9.2 |

If the bad fit were waived (post hoc, not the frozen word), the word would be GAP LEFT, with 2.28 to 4.64 (canonical) and 2.58 to 4.11 (alt) allowed. The upper end comes from the curves; lensing alone would allow nearly everything up to 10.

## What it hangs on
- **The word turns** to GAP LEFT with lens bin 3 alone (p 0.040 / 0.013) and with the curves alone. It stays with bin 4 alone, any one lensing point out, any one galaxy out, both other mass definitions, prior 0.1, arm N and arm E.
- **Arm E is close to the line:** p 0.0023 / 0.0010 against 0.0027.
- **The curves' errors come from a rule.** Single galaxies disagree wildly (A from -37 to +33 at mu_K = 2.5), and the frozen rule turns that into added scatter. Without it one galaxy, UGC09133, would carry 91 per cent of the weight (post hoc).
- **All curve radii inside R_3** (information): curves alone go to STRAINED on alt; the joint word stays.

## Checks
- CLF2's table to 0.006 per Mpc; the law at mu_K = 1e-3 to 1e-7; closed forms to 0.1 per cent; table against direct solution 0.27 / 0.29 per cent (line 0.3); lensing chi2 by a second route within 0.2.
- **One known answer failed at first** (my misreading of its neighbours) and was repaired after I had seen the joint word; model, data and fit were not touched, and every row repeats exactly.
- Mocks: planted 0 puts 2.5 at 3 errors in 1.3 / 4.3 per cent; planted 2.5 puts 0 there in 9.5 / 14.2; the planted value itself never.
- Sabotage: the lensing one turns the word to SHUT on both footings. My first curve sabotage did not turn the word (badly designed, output kept); its replacement does.

## Not covered
Why the profile misfits (surroundings, lens centring, the released errors). Discs in lensing: each lens is one round body. The comparison with OPR6.

Expected before: GAP LEFT 0.55, CANNOT TELL 0.25. The less likely one came out.

Termination line: OPR6B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
