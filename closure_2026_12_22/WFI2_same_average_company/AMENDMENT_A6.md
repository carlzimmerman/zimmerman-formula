# WFI2 addendum A6, amendment: lower limits of the simulated galaxies

2026-12-22. Committed alone, before any speed, place or word at another area was read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.

**What was found.** A first start at 2600 stopped with an error: one class of simulated hosts was empty. The main program loads simulated companions above 9.5 and hosts above 10.35 (log star mass, simulation's scale). At the right area the matched limits lie lower:

| area | near, companions 9.5 / hosts 10.3 on DESI's scale | far | deep |
|---|---|---|---|
| 3833 | 9.82 / 10.40 | 10.26 / 10.48 | 10.53 |
| 2720 | 9.5 (stuck at the floor) / 10.20 | 10.03 / 10.30 | 10.36 |
| 2600 | 9.5 (stuck at the floor) / 10.17 | 10.00 / 10.28 | 10.34 |

At 3833 the floors did no harm. At 2720 the program would have run without a word and lost hosts and companions. The first start was stopped; only its exit codes and the table above were read. Its outputs are not used.

**Change.** UniverseMachine: companions from 9.1, hosts from 9.95 (`wfi2_lib.py`, `wfi2_a4.py`, `wfi3.py`). Simba: hosts from 9.7 (companions already from 9.0). The second program loads from 8.8 and stays as it is. Everything else as in A6.

**Two controls more.**

1. Before anything is read: at every area the matched limits lie at least 0.05 above the floors.
2. The lower floors at 3833 must give A5's words, with every x within 0.5 of its own error of A5's value (the random draws change with the number of galaxies, so equality is not asked). If not, nothing at 2720 is used until the reason is found.

Termination line: WFI2 A6 amendment; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
