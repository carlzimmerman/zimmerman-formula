# OPR11: departures from the frozen criteria

1. **S3, first run wrong.** The wave equation was put on the push itself, with friction 2H, which gave growth up to 100 times too large. The equation of the page is for the clock's field, with friction 3H. Corrected before the pairs were run; the first output is kept as `opr11_early_first_wrong_variable.out`.
2. **Fewer speeds for the pairs (S2).** Frozen: 1 to 30 km/s. Run: 3, 4.6 or 5.5, 10, 20 km/s, because the machine was overloaded. The scores rise with speed and stay below 2 at 20; the word NO WINDOW does not use them.
3. **T1 is proved for finitely many places and links**, not for the continuum. (c) is proved as: the push stays off exactly when some flux with the given charge keeps below D0. The ball that holds more than D0 times its surface is the plain case of that and has no theorem of its own.
4. **T2's "upper bound" is none.** The push begins a little before contact. Said and mended in amendment A1.
5. **T2's second row**, FCP1's printed two-body curve, was not run: A1's own solved curve replaced it.
6. **T3 has more settings** (0.10, 0.14, 0.15, 0.16), added after A1's scores were seen, to find where the 5 per cent line is crossed. The earlier rows did not change.
7. **A1, no-threshold check.** At d = 1.8 (R1 + R2) it failed first (0.952), because the box ended too close. With a box of 40 it reads 1.000. The threshold rows do not depend on the box (9 against 14: 0.542, 0.543).
8. **A1, softened charge.** Below 0.5 (R1 + R2) the grid's charges overlap (width 0.22 R) and the push reads low. With width 0.08 it is 1.01 at 0.25 and 0.4, so 1 is used there.
9. **A1, rows for light.** FCP1's row "A 1 +- 0.3" is left out: it equals the main row there.
10. **The cluster number is FCP1's** (`fcp1_rest.out`), which scores the law alone. This clock gives a cluster at rest the same.
11. **The price in discs was counted twice.** The criteria say "median offset" without saying of what. My program took all points beyond the let-go radius together; the blind one took each galaxy's last point and missed the line. Counted galaxy by galaxy my own data miss it too (`opr11_discs_by_galaxy.out`, made after the blind report). The harder reading counts. The line in `opr11_joint.out` that says "price paid" is the first reading.
12. **The blind program's failed check:** a push that never ends scores 6.49 there on canonical, not 6.0, because it measures speeds along 30 directions and WGH1 along 6 random ones. Its pair scores are the harder ones, by 0.1 to 0.4.

Sabotage: with the sign of the push turned round the pairs widen (272 249 224 180 km/s at y0 0.08) and the score loses its meaning (0.00); the forest line finds no speed too fast. Both outputs are kept (`opr11_pairs_turned.out`, `opr11_early_turned.out`).
