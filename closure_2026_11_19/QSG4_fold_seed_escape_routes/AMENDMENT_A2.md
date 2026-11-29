# QSG4 AMENDMENT A2 (post hoc; written after the first E3 run, before any MUTATE run)

**Seen first.** A first `qsg4_e3.out` (kept as `qsg4_e3_firstrun.out`). No gate row (S1 or S2 supply, U or P profile)
triggers on either footing; the best is 0.26 / 0.27 of the trigger speed. Only the reported cusp bracket S2c triggers, in
one system (z_c 20, 100 x M(1e4 K), s 0.03, mu_K 5.6e3; U and P), at 1.03-1.17 of the trigger speed. There p = 1, K1 kills
(deterministic) and K2 fails (n 8.6e-7 / 9.3e-7 < 1e-5). The script printed "ROUTE CLOSED [K1]".

**Why that string departs from the frozen text.** Criteria section 4 defines the wall [trigger] as "E3: no gate row
triggers" (written there as "no label row triggers"), and lets S2c set only an OPEN ONLY IF. The script let the S2c bracket
set the wall. The label code is corrected to the frozen definition: the gate rows are the S1 / S2 rows (U and P); if none
triggers, the wall is [trigger]; bracket rows (S2c) that trigger are graded with K1-K3 and can only make the label OPEN ONLY
IF; if K kills them, the label stays ROUTE CLOSED [trigger] and the bracket's kill is named after it.

No number changes; thresholds, grids and MUTATE are as frozen. The label reads ROUTE CLOSED [trigger] (S2c bracket: K1, K2).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
