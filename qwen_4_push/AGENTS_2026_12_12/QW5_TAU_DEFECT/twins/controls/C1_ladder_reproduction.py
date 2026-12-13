"""C1 control (must PASS): reproduce the committed ladder table and the edge L1 limit.

Reads the committed QW5_FORMATION_TAU_results.json and the committed qw5_tau_ladder.out
table, re-applies the predecessor's own L1 fit rule (free p on the grid -3..3 step 0.005,
(T, A) linear per p) and compares with the published values.

Run:  python3 -B twins/controls/C1_ladder_reproduction.py    (exit 0 iff PASS)
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE))
import qw5_td_core as core          # noqa: E402


def fit_L1_record(D, tau):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    best = None
    for p in np.linspace(-3.0, 3.0, 1201):
        X = np.vstack([np.ones_like(D), D ** p]).T
        coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
        pred = X @ coef
        ss = float(np.sum((tau - pred) ** 2))
        if best is None or ss < best[0]:
            best = (ss, float(p), float(coef[0]), float(coef[1]))
    ss, p, T, A = best
    return dict(T=T, A=A, p=p, ss=ss,
                r2=1.0 - ss / float(np.sum((tau - tau.mean()) ** 2)))


def main():
    print("C1 ladder reproduction (must PASS)")
    lad = core.load_ladder()
    # 1. the JSON ladder vs the committed capture table
    txt = (core.TAU / "qw5_tau_ladder.out").read_text()
    rows = {}
    for line in txt.splitlines():
        m = re.match(r"^(canonical|alt)\s+(node|cell|edge)\s+([\d.\s]+)$", line.strip())
        if m:
            vals = [float(v) for v in m.group(3).split()]
            rows[(m.group(1), m.group(2))] = vals
    worst_tab = 0.0
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            got = rows[(foot, fam)]
            ref = lad[f"{foot}_{fam}"]["tau"]
            for a, b in zip(got, ref):
                worst_tab = max(worst_tab, abs(a - b))
    print(f"  ladder table vs capture: worst |diff| = {worst_tab:.2e} (capture 4 dp)")
    ok_tab = worst_tab <= 5e-5
    # 2. the L1 limit reproduces by the record's rule
    ok_fit = True
    for foot in core.FOOTINGS:
        d = lad[f"{foot}_edge"]
        f = fit_L1_record(d["D"], d["tau"])
        pub = lad["_fits"][f"{foot}_edge"]["L1"]
        dT = abs(f["T"] - pub["T"]) / abs(pub["T"])
        dA = abs(f["A"] - pub["A"]) / abs(pub["A"])
        dp = abs(f["p"] - pub["p"])
        dr = abs(f["r2"] - pub["r2"])
        ok = (dT <= 1e-9) and (dA <= 1e-9) and (dp <= 1e-12) and (dr <= 1e-12)
        ok_fit = ok_fit and ok
        print(f"  {foot:9s} edge L1: T={f['T']:.9f} (pub {pub['T']:.9f}, rel {dT:.1e}); "
              f"A={f['A']:.6f} (pub {pub['A']:.6f}); p={f['p']:.4f} (pub {pub['p']:.4f}); "
              f"R2={f['r2']:.7f} (pub {pub['r2']:.7f}) -> {'PASS' if ok else 'FAIL'}")
    # 3. the node/cell published L1 T as well
    for foot in core.FOOTINGS:
        for fam in ("node", "cell"):
            d = lad[f"{foot}_{fam}"]
            f = fit_L1_record(d["D"], d["tau"])
            pub = lad["_fits"][f"{foot}_{fam}"]["L1"]
            print(f"  {foot:9s} {fam:5s} L1: T={f['T']:.6f} (pub {pub['T']:.6f}) "
                  f"p={f['p']:.4f} (pub {pub['p']:.4f})")
    ok = ok_tab and ok_fit
    print(f"[C1] {'PASS' if ok else 'FAIL'}")
    print(core.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
