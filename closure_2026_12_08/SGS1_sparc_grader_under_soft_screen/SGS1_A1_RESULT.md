# SGS1 addendum A1 RESULT: the 16-population read at the rows that meet every line

Written 2026-12-08 at about 05:28 UTC (clock read first: 05:25). Criteria: `SGS1_A1_CRITERIA.md` (1e1e278c88, committed
alone first, after SGS1's graded run). kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and
P9 stay adopted. **Changes no gate word. Adopts nothing.**

## First lines

| footing | n = 1 | n = 1/2 | joined line (n = 1) |
|---|---|---|---|
| canonical | **THE BAND HOLDS ON BOTH SETS (PARK'S LINE MET)** | THE BAND HOLDS ON BOTH SETS | **EVERY LINE INCLUDING PARK'S AND THE BAND ON BOTH SETS** at T* 3.65e-26 and 4.22e-26 s^-2 |
| alt | **THE BAND HOLDS ON BOTH SETS (PARK'S LINE MET)** | THE BAND HOLDS ON BOTH SETS | **EVERY LINE INCLUDING PARK'S AND THE BAND ON BOTH SETS** at T* 2.98e-26 and 3.16e-26 s^-2 |

"Every line" is: DR4's seven bins at p >= 0.05, Cassini on Park's line (gate G1's letter), the three planets, SPARC's
own grader (gate G10a), and Arm A's band on the pooled estimator, on the four saved populations and on the 16 extended
ones. All of it in the field-zeroing template S = 1 / (1 + T / T*), T = 2 G M / r^3 + T_host, with T* fitted per footing.

## The rows that earn the joined line

| footing | T* (s^-2) | four populations | 16 populations (standard error) | inside the nearer band edge by | bins chi2 (p) | Cassini x Park | SPARC rms (line 0.0660) |
|---|---|---|---|---|---|---|---|
| canonical | 3.65e-26 | 1.1687 | 1.1695 (0.0047) | 1.7 s.e. | 11.94 (0.103) | 0.293 | 0.05627 |
| canonical | 4.22e-26 | 1.1762 | 1.1764 (0.0044) | 1.1 s.e. | 11.44 (0.121) | 0.333 | 0.05627 |
| alt | 2.98e-26 | 1.2169 | 1.1934 (0.0058) | 0.3 s.e. (AT THE EDGE) | 12.95 (0.073) | 0.283 | 0.05583 |
| alt | 3.16e-26 | 1.2181 | 1.1991 (0.0056) | 1.3 s.e. | 12.85 (0.076) | 0.299 | 0.05583 |

Band: 1.1614 to 1.1814 (canonical), 1.1917 to 1.2267 (alt).

**Where each set is in band at n = 1.** Canonical: four populations 3.65e-26 to 4.22e-26; sixteen 3.16e-26 to 4.22e-26.
Alt: four populations 2.37e-26 to 3.16e-26; sixteen 2.98e-26 to 4.22e-26 (at 5.62e-26 it reads 1.2267, on the upper
edge). On the 16 populations **one T* between 3.16e-26 and 4.22e-26 is in band on both footings**, with Park's line met
(0.26 to 0.39) and the bins inside their line (chi2 11.4 to 12.9). On alt the four saved populations read about 0.02
above the 16 at every row; on canonical the two sets agree to 0.003.

**n = 1/2 (Hees's line only; Park's is missed).** In band on both sets: canonical 1.00e-25, 1.33e-25, 1.65e-25
(16-population means 1.1655, 1.1700, 1.1728); alt 7.50e-26, 1.00e-25, 1.21e-25 (1.1950, 1.2014, 1.2053). The alt rows
below 7.5e-26 that were in band on four populations are not in band on the 16.

## Read both ways, at equal strength

**For the screen.** The one fragility SGS1's result named for the n = 1 rows was the four-population estimator. On the
larger set the band still holds at two rows per footing, and a single T* serves both footings. With SGS1 this makes a
template that meets every data line the record holds for a screen, including the Cassini line the gate is written on,
with one fitted number.

**Against it.**
- **Margins are thin.** The rows sit 0.3 to 1.7 standard errors inside a band edge; the band is 0.020 / 0.035 wide and
  one population's spread is 0.017 to 0.023. A different draw of 16 could move a row across an edge.
- **The bins are met at the line, not well** (p 0.07 to 0.12). Nine to ten of the chi2 sits in the four bins below
  10 kAU, where this screen returns Newton and DR4 reads +0.03 to +0.08. If that inner excess is real, n = 1 does not
  explain it; if it is contamination (larger in the low-mass half and the top RUWE third; NOT DECIDED), n = 1 does
  not need to.
- **Template, not theory.** No action yields it: TWA1 reads a ghost in the relativistic action that carries a tidal
  key, GMA1 is not in, and TWA1's shell term is not in the Cassini number used here.
- **T* is fitted; n is chosen.** Nothing fixes T* from the law or from a_0.
- Outer globular clusters are not screened by a tidal key (P4R1: the rejection of the unscreened law at Pal 4 is NOT
  ROBUST, not absent). Only gate G10a's grader was re-run under the screen.

## What it does and does not change

No gate word changes. Gate G2 is graded for form B, whose adopted screen returns Newton for wide binaries. This
addendum and SGS1 together show that replacing that screen by the n = 1 tidal template would meet G2's band, G1 on
Park's line, the planets and G10a at once on both footings, in the template. Adopting it, and reading G2 on it, is
Carl's decision; a theory would also need the action.

## Controls

| control | result |
|---|---|
| Pins | TSS1's `tss1.py`, `tss1_sun.json`, `tss1_grade.json`, `tss1_ext.json` match |
| KA | TSS1's stored extended-set values reproduced at its four points, max difference 0 |
| KB | the four-population mean equals the map's stored value at all 36 rows, max difference 0 |
| KC | TWR1's pipeline checks (KP, K0b, K2) pass in the exec'd block |
| MUTATE | planted all-Newtonian screen reads 0.9925 / 1.0131 (four) and 0.9964 / 0.9986 (16): outside the band, bites |
| KR | one thread, niceness 15, 1.84 GB |
| Lean | `SGS1_A1.lean` exit 0; `SGS1_A1_MUTATE.lean` exit 1 |

SPARC's grader at these rows is taken from SGS1's stored result by key (it holds at all 36). The read ran once (86 s).

## Limits and departures

- Not blind: written after SGS1's graded run; the by-hand expectation in the criteria (canonical more likely to shift,
  alt to hold) was wrong for canonical.
- Departure from this lane's usual order: the criteria were committed alone, but the script, its mutation run and the
  read are committed together with this file; the controls ran inside the same script before the rows.
- The 16 populations are one draw (TSS1's seed). The estimator is the registered pipeline's on simulated populations.
- Nothing was written into TSS1's folder; its code was exec'd from the pinned text with only the checkpoint path moved.
- kappa = 1/2 and 5.41 FITTED; T* fitted, n chosen.
