#!/usr/bin/env python3
"""GSP1's colour fit again on GSP1's own discs, with the false trend GSP1 missed (see gsp2_false_trend.py).   python3 -B gsp2_gsp1_corrected.py
After the fact. Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import gsp2 as Q, numpy as np, io, contextlib
Q.spectra = lambda: np.ones((1, 8)); Q.fibres = lambda ra, *a: np.zeros(len(ra), int)      # every disc kept; no age is used
with contextlib.redirect_stdout(io.StringIO()): import gsp2_false_trend as R
for w in Q.SEED:
    t, q, _ = Q.load(w)
    for ft, a0 in Q.A0.items():
        y = t["v"] - Q.S.fore(t, "law", a0); rng = np.random.default_rng(9)
        for lab, cols in (("nothing", ()), ("size", ("s",)), ("size, colour", ("s", "c"))):
            raw = Q.fit(y, [t["x"]] + [q[c] for c in cols], t["mb"])[0]; (g, l), _e = R.right(t, q, a0, cols, rng); b = raw[0] - g; print(f"[{w} {ft}] n {len(y)}, beside {lab:12s}: gas share {b:+.3f} ({100 * (10 ** b - 1):+.1f} per cent per tenfold; as GSP1 corrected it {raw[0]:+.3f} before any false trend)" + (f", colour's own slope {raw[-1] - l:+.3f} (measured {raw[-1]:+.3f})" if len(cols) > 1 else ""), flush=True)
