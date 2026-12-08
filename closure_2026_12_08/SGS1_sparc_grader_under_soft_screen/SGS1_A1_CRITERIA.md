# SGS1 addendum A1, frozen criteria: the 16-population read at the rows that meet every line

Written 2026-12-08 at about 05:25 UTC (clock read first: 05:21) and committed alone, before any code or number of this
addendum. It is written **after** SGS1's graded run (RESULT.md, 704a8c85f5), so it is not blind to that run: SGS1's
information rows showed that at n = 1 TSS1's map holds rows meeting DR4's bins, Park's Cassini line, the planets and
Arm A's band on the four-population pooled estimator, with SPARC's grader holding. SGS1's criteria named the
16-population read as optional; it was skipped in stage 2. RESULT.md reads those rows as FRAGILE until it is run.
kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. **Changes no gate word. Adopts nothing.**

## Question

At the rows of TSS1's map that meet the lines, is the pooled estimator inside Arm A's band on TWR1's 16 extended
populations as well as on its four?

## What is run

TSS1's own code, exec'd from its pinned source text (`tss1.py` 18b8067c0ed3fea0, with `tss1_sun.json` 8773bea5d85993d2,
`tss1_grade.json` 0001a850e7cd24bd, `tss1_ext.json` 5895d4dc3bbc7247): its preamble and the block that defines `gpool`
(the pooled estimator on the four saved populations "S4" and on the 16 extended populations "EXT", seed 20261209, the
same draw TSS1's `ext` mode used). No line of it is changed except the checkpoint path, which is moved into this
folder so nothing is written into TSS1's. `gpool(f, n, T*)` is called at:

- **n = 1:** every row of TSS1's map from 1e-26 to the Cassini (Hees) edge with `bins_ok`, `cas_ok` and `pl_ok` true;
- **n = 1/2:** SGS1's window points (hard line to Cassini edge with the same three flags).

SPARC's grader is taken from SGS1's stored result (it holds at every one of these rows; checked by key, not recomputed).

## Words (per footing, per n; frozen)

On the rows read, with "in band" meaning the mean pooled gamma inside 1.1614-1.1814 (canonical) / 1.1917-1.2267 (alt):

- **THE BAND HOLDS ON BOTH SETS**: some row is in band on the four populations and on the 16.
- **THE BAND SHIFTS BETWEEN THE SETS**: no such row, but some row is in band on the 16.
- **FOUR POPULATIONS ONLY**: no row is in band on the 16.

For n = 1 the word carries **(PARK'S LINE MET)** if a row that earns it also has `park_ok` true, else (HEES ONLY).
Joined line per footing: **EVERY LINE INCLUDING PARK'S AND THE BAND ON BOTH SETS** if some n = 1 row has `bins_ok`,
`park_ok`, `pl_ok`, SPARC holding, and is in band on both sets; otherwise the words above stand alone.
Printed beside each row: the 16-population mean, the spread over the 16, the standard error of the mean, the distance
to the nearer band edge in standard errors. A row within one standard error of an edge is flagged AT THE EDGE.

## Controls (all must pass, else NOT EVALUABLE and no word)

- **KA:** `gpool` reproduces TSS1's stored `ext` values (S4 and EXT) at its four distinct points to 1e-12.
- **KB:** at every row read, the four-population mean equals the map's stored `gamma` to 1e-12.
- **KC:** TWR1's own pipeline checks (KP, K0b, K2), which the exec'd block runs, pass.
- **MUTATE:** the planted all-Newtonian screen (TSS1's "zero") must read outside the band on both sets on both
  footings; the mutant run is written to its own files.
- **KR:** one thread, niceness 15, under 3.5 GB.
- Lean certificate with a planted-false twin.

One run. No row, band or line is changed after the read.

## Limits stated before the result

The band is Arm A's frozen band; the estimator is the registered pipeline's, on simulated populations, and its
realisation spread (about 0.017 to 0.019 per population in TSS1's read) is comparable to the band's width (0.020 /
0.035). The screen is a field-zeroing template with no action; T* is fitted per footing and n chosen. Hees and Park
as stored in TSS1's map (TWA1's shell term not included). Outer globulars are not screened by a tidal key. DR4's
excess may be contamination. No gate word changes whatever this reads.

By-hand expectation (may be wrong): at n = 1 the 16-population mean differs from the four-population one by up to
0.02 with either sign, so canonical (two rows, 0.005-0.007 from an edge) is more likely to SHIFT than to hold; alt
(three rows, wider band) more likely holds.
