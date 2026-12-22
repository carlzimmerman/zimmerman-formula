# NWT28R blind notes (written before opening anything in NWT28 except its criteria)

Not fully blind: the lane's headline numbers (about 30 M_b; 0.129 / 0.138; 1393 / 1589; 0.0688 and 506 without the law) were in the task text and in the
commit message seen at the start. No lane file or code was opened. Literature numbers are from memory: PROVISIONAL.

**One change after a first number.** The first run gave every accreted sub-lump a galaxy: 45.5 / 41.6 / 45.2 M_b at lg M_b 10.25 / 10.5 / 10.75. That implies about
45 per cent satellites at lg M_b 10, against 25 to 30 observed, so half of them are kept. The change moves the budget toward the lane's number, which I knew. The first version is the row
"all accreted sub-lumps" and is carried as an error.

1. **Counting** (`blind_budget.out`). M_200/M_b, all matter: 70, 43, 33, 48, 69 at lg M_b 9.5, 10, 10.5, 11, 11.5; one sigma 0.18 to 0.23 dex up to 10.75, 0.3 to 0.56 above.
   Cold part alone: times 0.84. Low end at 2 sigma in quadrature: 30, 19, 14, 11, 5. All errors stacked one way: 10, 7, 4.5, 2.3, 1.0, below the fair share itself above lg M_b 10.25, so
   stacking makes a test that cannot fail there.
2. **Weighing** (`blind_room.out`). Isolated lenses inside 400 kpc, one free number, an NFW lump of x M_b. Without the law the lenses want x = 43, 34, 27, 27 (lg M_b 10.14, 10.57, 10.77,
   10.95). That is the counted budget, from data that count nothing. With the law they want 9.8, 3.7, 2.2, 3.6 (canonical) and 6.0, 1.8, 0.0, 1.4 (alt).
   Room above the law in the weighed mass: 30 kpc -0.1 to +3.3 (canonical), -0.5 to +2.6 (alt), consistent with none in bins 2 to 4; 100 kpc +3.6 to +6.6, +2.5 to +5.0; 300 kpc +11 to +52, +4 to +48 M_b, a power-law
   reading that includes neighbours and is weak.
   Discs: room at 15 to 30 kpc +0.2 to +0.4 M_b (canonical), -0.1 to +0.1 (alt).
3. **A 6e10 Msun galaxy** (point baryons, own budget 38.5 M_b, cold part 32.5). Speeds at 10 / 20 / 30 kpc in km/s: law alone 208 / 186 / 179 canonical, 213 / 193 / 186 alt; law plus lump 239 / 238 / 244 and
   244 / 243 / 249; lump without law 199 / 187 / 190.
4. **What the blind step says.** The law's own extra weight and the counted lump are nearly the same number at every radius: 2.7 against 3.2 M_b at 30 kpc, 10 against 14 at 100, 31 against 33 at 300 (canonical).
   The data hold one of them, not two.
