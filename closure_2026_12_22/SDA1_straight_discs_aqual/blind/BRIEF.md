# Blind repeat for SDA1: brief

You write a second program. **Do not open** any `sda1_*` file, `ring_*`, `curve_pull*`, RESULT, DEPARTURES or the paper draft in the folder above, nor `_external_data/sda1/`. FROZEN_CRITERIA.md may be read. Write only inside this `blind/` folder. Do not commit. Machine is busy: at most 2 processes, `nice -n 10`, one thread each, no single run above about 5 minutes. No home paths or personal names in any file.

**Law.** AQUAL with ordinary matter only: div[mu(|grad phi|/a0) grad phi] = 4 pi G rho, mu(x) = x/(1+x), pull = -grad phi. a0 = 9.3603e-11 m/s^2. G = 6.6743e-11, Msun = 1.98892e30 kg, Mpc = 3.0856775814913673e22 m.

**Part A: a disc under a changing pull.** Thin exponential disc, scale length R_d, height sech^2(z/h) with h = 0.1 R_d, in an outside pull along its axis. Split it into rings that move only up and down, held by the disc's own AQUAL field (no other matter, no friction). Small bends, linear about the flat disc. `../../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends/repeat/fem.py` is an independent static solver you may use or replace. For q = G M/(a0 R_d^2) = 0.3, 1.4 and 7.5:
1. the settled shape Z(R) in a steady weak outside pull (relative to the centre), at R = 1, 2, 3, 5 R_d;
2. the lowest five natural frequencies squared, in a0/R_d, leaving out the rigid shift;
3. for a pull growing as exp(t/T), the height difference Z(3 R_d) - Z(0) over its settled value, for T = 0.1, 0.25, 0.5, 1, 2 Gyr with R_d = 3 kpc. Does it ever change sign?
4. in words: with ordinary matter only, is there any part of the equation that lets a freely falling galaxy escape the bend? Try to break the claim that there is none.

**Part B: the pull from real neighbours.** `neighbours24.npz`: for j = 0..23, X{j} positions [Mpc] relative to a galaxy at the origin of mass own{j} [Msun], M{j} masses [Msun], bg{j} mean density to subtract [Msun/Mpc^3] (uniform, out to where the sources end, 25 Mpc; treat farther out as you see fit and say how). For as many of the 24 as you can (at least 20) compute the total pull on the galaxy at the origin
(i) in the AQUAL equation above, solved in three dimensions by a method of your own choice, and (ii) in the QUMOND form: lap phi_N = 4 pi G rho, g_N = -grad phi_N, pull = part of nu(|g_N|/a0) g_N that is a gradient, nu(y) = 1/2 + sqrt(1/4 + 1/y). First show that both give the exact weak-limit force between two lone masses, F = (2/3) sqrt(G a0) [(M1+M2)^(3/2) - M1^(3/2) - M2^(3/2)]/r.
Report per disc: |AQUAL|, |QUMOND| in a0, their ratio, the angle between them, and the ratio of the x components (X[:,0] is the disc's axis). Then the median and the 16 to 84 per cent range of the ratios, and your own estimate of your numerical error.

**Write** `blind/blind_report.md` (short: numbers first, then what could be wrong) and save the per-disc numbers in `blind/blind_pulls.tsv`. Known answers that fail must be reported as failing.
