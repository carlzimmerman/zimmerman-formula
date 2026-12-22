# CLF4 ADDENDUM A2: the rows at mu_K 3.5 and 6.3 were empty. Written before their corrected fits are opened

2026-12-22. Information only; adopts nothing.

**The fault.** `clf4_fit.py` read the bend table through the logarithm of the static bend. At one corner of the table (q 0.05, 1e12 Msun, where no disc lies) the static bend of a halo with an edge changes sign for mu_K 3.5 and above. The logarithm failed there and the spline carried the blank to every disc. So every forecast at mu_K 3.5 and 6.3 was "not a number".

**Why the test signals did not catch it.** The mocks compare what comes back with the stated error. An empty forecast returns 0 with an error of a million, which passes. So ADDENDUM A1's sentence "a planted 0 always comes back" was true and empty for these rows, and its count (four voting cells of nine fail) covers only the six cells at mu_K 0 and 2.

**What had been opened.** The real fits of all rows ran before I saw this. Those at mu_K 3.5 and 6.3 printed NO POWER from an empty forecast: void, deleted, no number of theirs is used. Those at mu_K 0 and 2 stand and are seen: T 0.5 RULED OUT; T 1 STRAINED at best; T 2 and 4 NO POWER.

**The mend.** The table is now read as a ratio to the static bend without an edge, which keeps its sign; a forecast that is not finite stops the program. At mu_K 0 and 2 the forecasts change by less than 1 per cent.

**Rules unchanged.** The mocks at 3.5 and 6.3 are run again first. A cell whose planted 1 comes back high is treated as in A1.
