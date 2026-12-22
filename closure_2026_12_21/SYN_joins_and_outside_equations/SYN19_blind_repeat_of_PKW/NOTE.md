# SYN19: blind repeat of the Sun's row for lane PKW (peaked windows)

2026-12-22. Information only; adopts nothing; moves no gate word; gives no word of its own. kappa = 1/2 FITTED. Footings graded apart, never pooled.

**What was asked.** The pull toward the plane 1.1 kpc above the Sun, for the law in section 1 of `closure_2026_12_22/PKW_peaked_windows/FROZEN_CRITERIA.md` (origin 2e518382f6), with m = 3 and 4, on RKZ2's four census rows.

**How blind.** Only section 1 of that file was read. Section 2, `quick_look/` and every other PKW file were not opened, and this note was committed before any comparison. The law came with one hint that is not in section 1: the lane's session had said that plain windows give too much pull here. The code reuses the way of gridding of `SYN18_action_without_outside_pull/syn18_mw.py`; the kernels, the variation of the energy and e(u) are new.

## Numbers [Msun/pc^2, over 2 pi G; measured 66.4 +- 2.2; errors above in brackets]

| row | matter at the Sun | Newton | m = 3 canonical | m = 3 alt | m = 4 canonical | m = 4 alt |
|---|---|---|---|---|---|---|
| low | 44.3 | 36.90 | 57.10 (-4.2) | 59.82 (-3.0) | 49.68 (-7.6) | 51.44 (-6.8) |
| middle lower | 44.3 | 41.34 | 59.00 (-3.4) | 61.45 (-2.2) | 53.51 (-5.9) | 55.24 (-5.1) |
| middle upper | 56.0 | 51.13 | 70.36 (+1.8) | 73.10 (+3.0) | 63.92 (-1.1) | 65.78 (-0.3) |
| high | 56.0 | 55.10 | 72.70 (+2.9) | 75.26 (+4.0) | 67.52 (+0.5) | 69.36 (+1.3) |

By RKZ2's rule (nearest row, 3 errors) no member is excluded: 1.8 / 2.2 errors for m = 3, 0.5 / 0.3 for m = 4. SYN18's law is 6.5 / 9.1 errors too strong there.

**What the table does not say.** The rows spread over about 16 units for either m, so "not excluded" is a loose pass. m = 4 passes only on the two rows with the most matter at the Sun (56.0); on the two rows with 44.3 it is 5 to 8 errors too weak. The count the record uses is 47.1 +- 3.4 (McKee and others 2015).

## e(u), solved here from one point mass

| u | 1e-6 | 1e-4 | 1e-2 | 1 | 100 | small u | large u |
|---|---|---|---|---|---|---|---|
| m = 3 | 1717.3 | 168.12 | 13.623 | 0.28879 | 0.0027174 | 1.7214/sqrt(u) | 0.2716/u |
| m = 4 | 2180.6 | 211.60 | 16.164 | 0.30587 | 0.0029021 | 2.1881/sqrt(u) | 0.2901/u |

It is one inverse integral, not a fit: the point-mass condition is linear in e. It is positive everywhere for both m.

## Checks

- One point mass, summed again in real space with e itself: the law comes back to 1.2e-5 of the extra pull, g_N/a0 1e-4 to 1e3.
- The disc program on a small ball: the law to 0.3 per cent at three places.
- Law switched off: Newton to 0.3 per cent on every row.
- Two controls with exact answers, which use the second term of the variation: e = 1 with w = c gives 1/3 of Newton and w = c^2 gives 2/9 (not clipped). Both to 0.3 per cent.
- Finer grids in every direction: the extra pull moves by at most 0.3 per cent. Sizes below 24 pc add nothing at this height, so the cut does not matter here.

One fault on the way: the first real-space check stopped its sum at a fixed window size and missed 1 per cent far out; the range now follows the distance. The solution e(u) was not touched.

Files: `syn19_point.py`, `syn19_sun.py`, `rows.json`, and their `.out` files.

## Added after the comparison (2026-12-22, after ae1785751b was committed and sent)

PKW's section 2 and its `quick_look/` were then opened. On its own rough Milky Way disc (Gaussian layer of 0.3 kpc, plus a ball) this program gives an extra pull of 15.76 / 18.07 for m = 3 and 11.82 / 13.59 for m = 4; PKW has 15.8 / 18.1 and 11.9 / 13.7 (`syn19_compare.out`). **The two programs agree within 1 per cent**, and each solved its own e(u). The higher extra pulls in the table above come from the census rows' different matter, not from the programs. The author of this lane is no longer blind to PKW.
