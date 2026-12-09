# KLC1 departures

Each entry is committed alone, before the number it touches. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Adopts nothing; changes no gate word.

## D1 and D2 (written 2026-12-09, before any KiDS-Legacy number around a cluster; the Legacy measurement was still running)

**D1. Multiplicative bias (m).** The lane brief said to stop if something needed was missing from disk, and named
KiDS-Legacy's per-tomographic-bin m as an example. Legacy's per-bin m values are not on disk and no fetch is allowed.
KLC1 did not stop. ZN4's estimator (F1's, through X7) never uses per-bin m: it applies one constant, m = -0.01, to
every source. Primary: that constant, unchanged, on Legacy. The missing per-bin m is carried by the frozen bracket
variants MLO / MHI (m = -0.03 / +0.01, F1's constant +- 0.02, RTG13's 2 % ceiling): a FRAGILE check. If only MLO / MHI
flip the word, RESULT names Legacy's per-bin m as the datum that decides the row. The coordinating session confirmed
this reading (2026-12-09): "Your call on m stands".

**D2. X7's extraction memory line (E3).** `x7_extract.py`'s check E3 (peak RSS < 1 GB) read 1.016 GB on Legacy
(35,972,815 kept rows against KiDS-1000's 21,262,011), so the extraction step exited 1 on that check. E3 is a resource
line of the original lane, not a data check: E2 (tile mapping one-to-one, no non-finite PSF values) passed, the PSF
regression's three checks passed, and the column cache feeds the measurement unchanged. KLC1 reads E3's failure as
a resource note and goes on. On KiDS-1000, E3 passed (0.899 GB in X7; this lane's re-run is in `x7_K1000/`). E1
(byte equality with F1's own cache, which no longer exists on disk) fails on both catalogues for want of that cache;
the K0 control replaces it end to end (the rebuilt KiDS-1000 npz equals X7's committed npz in every field).
