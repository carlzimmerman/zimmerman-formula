# DR4RW1 DEPARTURES (append-only)

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.

## D1 (recorded LATE, after the validation run; no frozen number or word depends on it)

- **What the criteria said.** Section 0 says the audit "fails if any of these tokens appears".
- **What the code does.** `rw1_audit.py` (commit 068a8bd884) matches every token as a substring, except three short
  tokens. Those three are matched only as whole identifiers, where underscores count as letters. The reasons:
  - the H4 calibration file's name contains the module's name, and the file has to be read;
  - one of the short tokens is a common two-letter fragment.

  This is a narrower reading for those three tokens only.
- **Why it is recorded late.** The change was described in that code commit's message, but it was not committed alone
  here before use, as the house rule requires.
- **What had been seen.** When it was made, no RUWE statistic of any fit or validation sample had been seen.
- **Effect.** It changes no number. The lane's scripts were also read by eye: no lane script forms or reads a pair motion.

## D2 (none other)

- **Definitions.** No sample definition, binning, estimator, tolerance or word was changed after the criteria commit
  db06405c6c.
- **KA1.** The KA1 diagnosis (`rw1_ka1_info.py`, commit after the calibration) is POST HOC information. KA1 stays FAIL.
