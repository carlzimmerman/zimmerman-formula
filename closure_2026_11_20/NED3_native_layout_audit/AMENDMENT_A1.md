# NED3 AMENDMENT A1 (written after sealing, while coding; the shell runs had started, nothing was graded or read)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Implementation points the sealed criteria left open. No field, window or label of this lane had been seen.

1. **Engine copy.** `ned3_core.py` differs from NED2's engine by its header and by one functional change (H8rc is the
   minimum over the RC100 cases, each scaled to its own line). The layout is supplied from outside by replacing the
   settled-surface cases and the KiDS soft-region rows; that needed no change in the engine. The 14 changed lines are
   in `core_diff_from_ned2.txt`.
2. **Empty radii.** Where no shell lies within the kernel the density is floored at 1e-200 Msun/kpc^3 so that no key
   becomes 0/0. Such radii lie far inside the galaxy and cannot be the outermost soft radius.
3. **The frozen-gate standard for the 130** keeps W1g in the same density field as the surface rows (one field), as
   every layout here supplies one field. Under the reference layout this is NED2's "R + A" (83 formulas).
4. **Brackets M1, M2.** At z 0.3 the gas density is HGE1's beta model and delta_b is that density over the partner
   run's mean; the orbit count is the partner run's at every epoch.
5. **K-REF** uses NED2's own RC100 proxy (z 2.29, log M_b 10.45, line 0.391), since it must reproduce NED2. The native
   layouts use the two galaxies' own masses and lines.
6. **Shell runs.** One extra N2 run at log M_b 10.5 serves the known answer against GCR1's stored run. Snapshots are
   also taken at z 0 (not used by any gate).
7. **Mechanism classes** are read from the key: db without No (mechanism 1), No without db (mechanism 2), both
   (mixed). All 62 formulas fall in one of the three.

Nothing else changes.
