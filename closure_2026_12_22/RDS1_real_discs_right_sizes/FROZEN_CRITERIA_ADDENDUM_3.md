# RDS1 addendum A3: the sharper test's made-up skies repaired

2026-12-22. **Not blind.** Seen before this was written: the first test's words (NO POWER on both footings, no bend found), and ONE result of addendum A2's program (canonical, table's halo, first live halo): real T +57 at A = 0.55 and +161 at A = 1, below all 60 made-up skies without a bend (+113 +- 20, +272 +- 27). By A2's own rule that makes A2's test **NOT USABLE**. That is its final word; its other cases were stopped.

**What was wrong.** A2 took the tables as the truth and gave the made-up observer tables with errors on top. The real tables already carry their errors. So the made-up observer had errors twice, a wider spread of forecasts than the real one, and too large a T.

**Repair** (`rds1_sharp2.py`). The tables stay as they are, for the real sky and for every made-up sky. What is drawn is the truth behind them:
1. *Pull.* From the 600 discs with a known truth (`rds1_scatter.py`): the slope of the true pull on the observed one, in steps of the pull's size (0.69 to 0.79), and what is left over, taken from a disc of similar size of pull.
2. *Halo mass at given star mass (0.2 dex) and halo scale (0.1).* Scatter about the relation, because these are forecast and not measured.
3. *Own mass (0.2) and size (0.1), two readings.* **S:** as measurements, so the likely truth lies nearer the average of the sample (by 1 - error^2 / spread^2; for size, about the size-mass relation). **P:** as scatter about the table. **The kinder one counts.**
4. The 120 forecasts of a disc are draws of this truth. A made-up sky has a bend A x (one more draw of the truth) and the real shapes with random signs. Statistic, noise, outliers, 60 skies of each kind, words, attacks and FRAGILE as in A2. Skies without a bend are now exact sign flips of the real sky, so a real sky outside 0.01 to 0.99 would be a finding, not a fault; it is then said and the word is still not used.

**Check that must pass before a word is used** (`check`): skies made the other way round. The truth is one draw as above; the observer's tables are that truth with new errors; the observer uses the same method. The strength A found, averaged over 20 skies with a true A of 1, must be 0.85 to 1.15 in reading S; reading P is printed (it should come out low, which makes P's words too harsh or S the kinder one).

Order of the record: first test (frozen before everything), then this one. If they disagree the milder word is the headline, as in A2.

Expected, knowing the above: table's halo RULED OUT 0.4, STRAINED 0.35; TTG1 STRAINED 0.4, RULED OUT 0.25.

Termination line: RDS1 addendum A3; information only; changes no gate word.
