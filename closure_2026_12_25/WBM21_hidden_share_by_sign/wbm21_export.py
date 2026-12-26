"""WBM21: one more column for the second program, `_external_data/wbm20/second/kinds_SET.npz`: `bright` = apparent G of the fainter star (from its mass and distance), rows as in pairs_SET.npz. No result in it."""
from wbm21_read import *
for k in SETS: D = indexed(k); np.savez(O20 / "second" / ("kinds_%s.npz" % k), bright=bright(D), id1=D["id1"]); print(k, len(D["s"]), np.round(np.quantile(bright(D), [.05, .5, .95]), 1))
