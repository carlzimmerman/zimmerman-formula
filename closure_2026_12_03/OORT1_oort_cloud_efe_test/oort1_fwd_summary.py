#!/usr/bin/env python3
"""OORT1 second route summary: forward-cloud runs (runs/fwd_*.npz) against the Liouville templates.
Prints, per run, the number of new comets after burn-in (catalogue 1/a < 1e-4), V for an unselected sky with a
bootstrap error, |sin 2b|, and the fraction of new comets with catalogue-frame 1/a < 0."""
import os, sys, glob, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_stats as S

rng = np.random.default_rng(7)
out = {}
print(f"{'run':28s} {'n_new':>6s} {'neff':>6s} {'V(no sel)':>16s} {'<|sin2b|>':>9s} {'frac 1/a<0':>10s}")
for f in sorted(glob.glob(os.path.join(HERE, "runs", "fwd_*.npz"))):
    d = np.load(f)
    s = (d["orb"] >= 5) & (d["inva"] < 1e-4)
    aph, w = d["aph"][s], d["a0"][s] ** -2.0
    w = w / w.sum()
    lam, sb = S.ecl_lam_sb(aph)
    x = S.fb(aph) - S.eiso_b(sb)
    V = float(np.sum(w * x))
    bs = [np.sum(w[i] * x[i]) / np.sum(w[i]) for i in (rng.integers(0, len(x), len(x)) for _ in range(500))]
    neg = float(np.sum(w[d["inva"][s] < 0]))
    name = os.path.basename(f)[:-4]
    out[name] = dict(n_new=int(s.sum()), neff=float(1 / np.sum(w ** 2)), V=V, V_boot_sd=float(np.std(bs)),
                     mean_abs_sin2b=float(np.sum(w * S.fb(aph))), frac_inva_negative=neg)
    print(f"{name:28s} {s.sum():6d} {out[name]['neff']:6.0f} {V:+.4f} +- {np.std(bs):.4f} {out[name]['mean_abs_sin2b']:9.4f} {neg:10.3f}")
json.dump(out, open(os.path.join(HERE, "oort1_fwd_summary.json"), "w"), indent=1)
