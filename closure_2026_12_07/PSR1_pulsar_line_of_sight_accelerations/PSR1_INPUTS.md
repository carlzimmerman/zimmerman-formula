# PSR1 open inputs (committed alone, sealed file unopened)

- `psr1_open_lookup.csv`: the look-up agent's OPEN file as received (69 rows: Moran et al. 2024 29, Donlon et al.
  2024 26, Chakrabarti et al. 2021 14). Names, positions, distances, the errors on the acceleration, period-drift
  error columns, methods, flags and provenance. **It holds no measured acceleration and no measured period drift.**
- `psr1_prepare.py` -> `psr1_positions.csv`: the graded table by departure 1's rules (l, b, d, sigma in m/s^2, kept
  flag, red-team flags r1 to r3). Primary kept 27 of 29; Donlon kept 26 of 26.
- Sealed file (outside the repository, not opened): `psr1_sealed_measured.csv`, 210 lines,
  sha256 `f4f260caf8845fef2acdb3e48f77c5db1815fdfa4a983b0a2edc8e7dcd7af59a` (re-hashed by the coordinator at this
  commit; equal to the hash the look-up agent reported).

Checked by the coordinator on the primary's source page, reading only the name, position, period and error cells:
all 29 errors and all 29 positions equal the open file. Donlon's errors and distances are the agent's read and are
re-checked on the source page with the measured values, after unsealing.

Noted from the open columns, nothing changed for it: the primary's printed orbital periods for J1741+1351 and
J2043+1711 are about 24 times shorter than the same pulsars' periods elsewhere in the literature, and those two rows
carry errors 15 and 765 times the other compilation's. The rows are graded as printed (departure 1).

Adopts nothing.
