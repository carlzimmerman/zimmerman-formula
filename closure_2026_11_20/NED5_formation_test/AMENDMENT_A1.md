# NED5 AMENDMENT A1 (written after sealing, while coding, before any graded number)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Seen before writing this: one C-STATIC run (canonical, support on: held to 1.4e-5 over 1 Gyr) and one key-off timing
run (14 s). No graded run had been made.

1. **C-STATIC sets every dust shell soft** and has no gas; the C-STATIC call ignores the key.
2. **The gate is re-evaluated after every step**; when any shell changes state, the forces are recomputed at once so
   the second half-kick uses the new state.
3. **The wall** uses each soft shell's enclosed soft mass from the last force evaluation (before the drift), as FLD1
   uses each shell's Lagrangian mass; reflections are counted and reported.
4. **Twins.** A dust shell and its gas twin start at the same radius; exact ties in radius get the same enclosed mass
   (the average of the two), so that while the dust is stiff the pair moves as GCR1's single shell.
5. **Energy drift (section 5, last item) is replaced.** In an expanding background with Lambda the shells' total
   energy is not conserved, so a drift over the last Gyr has no meaning. The energy bookkeeping of the support is
   checked where it does have one: C-STATIC (shells at rest stay at rest) and its wrong-sign twin. The wall
   reflection count of every run is reported.
6. **C-OFF** compares with NED4's level-L0 runs at log M_b 10.0 and 11.0 (both footings) and 10.5 (canonical, the
   extra NED4 run); NED4 has no L0 run at 10.5 alt.
7. **Parallel against serial** compares the full snapshot record of one graded run exactly.

Nothing else changes.
