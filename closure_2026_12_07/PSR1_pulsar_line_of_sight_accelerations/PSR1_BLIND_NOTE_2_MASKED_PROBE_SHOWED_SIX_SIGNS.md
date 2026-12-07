# PSR1 blind-handling note 2: a masked table probe showed six signs

Date: 2026-12-07, about 20:45 UTC. Committed alone, before any field table is
committed, before any prediction is evaluated at a pulsar, and before the sealed
file is opened.

## What happened

To check the look-up agent's open file (positions and errors) against the
source page, the coordinator first probed the layout of the primary
compilation's per-pulsar table (Moran, Mingarelli, Van Tilburg and Good 2024,
Table 3) with every digit replaced by `#`. The mask hid the digits but kept the
minus signs and the number of digits. The probe printed the first rows of the
table, so the coordinator saw, for the measured line-of-sight acceleration
column, the sign and digit pattern of six pulsars:

| pulsar | sign seen | pattern |
|---|---|---|
| J0437-4715 | negative | #.### |
| J1713+0747 | negative | #.### |
| J1741+1351 | positive | ##.# |
| J2043+1711 | positive | ### |
| B1259-63 | positive | ### |
| B1534+12 | positive | #.### |

No digit of any measured value was seen. The second read (the one used for the
open inputs) took only the name, the three position cells, the orbital period
and the error cell of the acceleration column.

## What it can and cannot bias

- The coordinator now knows the sign of two well-timed pulsars' values
  (J0437-4715 and J1713+0747; their printed errors are among the smallest in
  the table) and of four that carry little weight (errors of 0.3 to 196 in the
  table's unit).
- The prediction agent (field tables, evaluation script) was not shown the
  probe and has never been given a measured value, sign or pattern.
- The choices still open to the coordinator are the pre-result departure
  (exclusions, directions, distances, units) and the open inputs. To keep the
  seen signs from steering them, both are written from rules that do not use a
  measured value: the exclusion is by what the compilations themselves flag,
  and the directions and distances are the compilations' own. Neither of the
  two well-timed pulsars whose sign was seen is touched by an exclusion.
- A sign cannot be un-seen. The result file will say that six signs were known
  before the grade, and the leave-one-out rows will show what the word rests
  on with J0437-4715 and with J1713+0747 removed.

## Handling from here

Table reads on the source page before the unsealing take only named cells by
index (name, position, period, error); no masked or whole-row print of a
table that holds measured values.

Adopts nothing.
