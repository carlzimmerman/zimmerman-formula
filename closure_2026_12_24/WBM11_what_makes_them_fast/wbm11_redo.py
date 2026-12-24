#!/usr/bin/env python3
"""WBM11, step 0, before the rules: WBM10 read the never-used pairs (WBM7) against a smooth formula for Newton's middle speed, learned from the old pairs. Here the same numbers against the new pairs' OWN Newton skies.
  python3 -B wbm11_redo.py sky N0 N1     wide skies N0..N1-1 of WBM7's engine -> _external_data/wbm11/wide_sky7_N0.npy
  python3 -B wbm11_redo.py read          -> wbm11_redo.out (by redirect)      strong pull only; speeds of these pairs were read in WBM10"""
import sys, os, glob, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm11")
import numpy as np
if sys.argv[1] == "sky":
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24/WBM7_pairs_never_used"))
    import json, wbm7 as Y
    a, b = int(sys.argv[2]), int(sys.argv[3]); t = time.time(); Y.setup(os.path.join(EXT, "wbm7"), ("N",)); Y.GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); S = []
    for k in range(a, b):
        at, v = Y.corners("main", k); S.append(Y.made("N", 700 + k, Y.X.alpha_of(Y.GL["N"]["c"]["sep_kAU"], v, at))["vt"].astype(np.float32)); print(k, "%.0f s" % (time.time() - t), flush=True)
    np.save(os.path.join(OUT, "wide_sky7_%02d.npy" % a), np.array(S))
else:
    KEEP = (OUT, EXT)
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24/WBM10_why_the_readings_differ")); os.chdir(os.path.join(ROOT, "closure_2026_12_24/WBM10_why_the_readings_differ"))
    from wbm10_predict import *
    OUT, EXT = KEEP
    D = New(); E = np.log([.01, .02, .03, .045, .07, .12, .20])
    for nm, l, S in (("new wide pairs", "N", np.concatenate([np.load(f) for f in sorted(glob.glob(os.path.join(OUT, "wide_sky7_*.npy")))])), ("new close pairs", "cN", np.load(os.path.join(EXT, "wbm7/close_sky7.npy")))):
        p, k = table(D.S7[l]); v = W.arr({c: D.N["%s_main|%s" % (l, c)] for c in W.COLS})[1][k]; m = np.median(np.log(np.maximum(S[:, k], 1e-3)), 0); form = D.base(p) @ D.co; i = np.digitize(p["rel"], E); print(nm, len(v), "own skies", len(S))
        # the middle over few skies is noisy pair by pair: compare middles of whole bins instead
        for q, t in (("against the formula (WBM10)", lambda j: np.median(np.log(v[j]) - form[j])), ("against their own skies", lambda j: np.median(np.log(v[j])) - np.median(np.log(np.maximum(S[:, k][:, j], 1e-3))))):
            print("   %-28s" % q, " ".join("%+.3f" % t(np.flatnonzero(i == j)) for j in range(1, 7)))
        print("   %-28s" % "formula minus own skies", " ".join("%+.3f" % (np.median(form[i == j]) - np.median(np.log(np.maximum(S[:, k][:, i == j], 1e-3)))) for j in range(1, 7)), " pairs", [int((i == j).sum()) for j in range(1, 7)])
        sky = np.log(np.maximum(S[:, k], 1e-3)); print("   slope of the formula's r on own Newton skies (should be 0): %+.3f +- %.3f" % (lambda q: (np.mean(q), np.std(q, ddof=1) / len(q) ** .5))([slope([p], sky[n] - form) for n in range(min(12, len(S)))]))
