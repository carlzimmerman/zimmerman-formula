#!/usr/bin/env python3
"""SLC1: what lensing would measure, from the stored runs. For each snapshot: DS(R) = mean surface density in a circle of radius R less that in the ring at R, averaged over all directions, every bit counted;
and the same for the bits that have left the galaxy (marks 2 and 3) spread evenly over their own spheres round the cluster's middle (200 places each), which is taken off.
nice -n 10 python3 -I slc1_rule.py [way|feet]     writes rule.json (way, the runs of the frozen page) or rule_feet.json (WDS1's repaired runs)
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*matmul.*")   # false alarms of this numpy on this machine; the numbers are checked to be finite
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "_external_data")
NAME = sys.argv[1] if len(sys.argv) > 1 else "way"; assert NAME in ("way", "feet"); OUT = "rule.json" if NAME == "way" else f"rule_{NAME}.json"
R = np.geomspace(10, 400, 65); DEL = .07                      # kpc; ring from R e^-DEL to R e^DEL
LB = np.linspace(-2, np.log10(2e4), 6001); RB = 10**(.5*(LB[1:]+LB[:-1]))   # fine shells
def shells(r, m): return np.histogram(np.log10(np.maximum(r, 1.1e-2)), LB, weights=m)[0]
Q = lambda X: 1-np.sqrt(np.maximum(1-np.minimum(X[:, None]/RB, 1)**2, 0))   # share of a shell of radius r that lies inside the circle X, all directions
Q0, Qm, Qp = Q(R), Q(R*np.exp(-DEL)), Q(R*np.exp(DEL))
Q30 = Q(np.array([30.]))[0]
def ds(h):
    """h: mass in the fine shells. Msun/pc^2"""
    with np.errstate(all="ignore"): return (Q0@h/(np.pi*R**2)-(Qp@h-Qm@h)/(np.pi*R**2*(np.exp(2*DEL)-np.exp(-2*DEL))))/1e6
def snap(f, alone=False):
    z = np.load(f); x = z["x"].astype(float); m = z["m"].astype(float); st = z["st"]; c = z["cen"]; h = shells(np.linalg.norm(x, axis=1), m); o = {"ds": ds(h), "m30": float(Q30@h)}
    if not alone:
        g = st >= 2; s = np.linalg.norm(x[g]+c, axis=1); d = np.linalg.norm(c); mu = -1+2*(np.arange(200)+.5)/200; h2 = np.zeros(len(RB))
        for u in mu: h2 += shells(np.sqrt(s*s+d*d-2*s*d*u), m[g]/200)
        o["smooth"] = ds(h2); o["r"] = float(d); o["s30"] = float(Q30@h2)
    return o
def project(f, n=600):
    """own check: the same two numbers by looking at the bits from n random directions"""
    z = np.load(f); x = z["x"].astype(float); m = z["m"].astype(float); rng = np.random.default_rng(3); v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; o = np.zeros(2)
    for u in v:
        R2 = (x*x).sum(1)-(x@u)**2
        for i, X in enumerate((30., 100.)): o[i] += (m[R2 < X*X].sum()/(np.pi*X*X)-m[(R2 > (X*np.exp(-DEL))**2) & (R2 < (X*np.exp(DEL))**2)].sum()/(np.pi*X*X*(np.exp(2*DEL)-np.exp(-2*DEL))))/1e6/n
    return o
if __name__ == "__main__":
    out = {"R": R.tolist(), "runs": {}, "name": NAME}
    sets = {"way": "wds1/runs/P_{g}_{o}_d{d}_"+NAME, "older": "lbl1/runs/P_{g}_{o}_d{d}_orig"}     # "way" is the rule in rule.json, whichever runs are read
    gone = [f for g in ("3e10", "1e11") for o in ("round500", "o1000_150") for d in (1, 2) for t in range(1, 6) for f in [sets["way"].format(g=g, o=o, d=d)+f"_t{t}.npz"] if not os.path.exists(os.path.join(DATA, f))]; assert not gone, ("not there yet", gone)
    if NAME == "feet":     # WDS1's second repair is of 05:29 (lbl1_fix.py); five snapshots of a first, stopped try are older and carry the same name. Every run must be whole and newer
        fix = os.path.getmtime(os.path.join(HERE, "..", "LBL1_the_label_from_fields", "lbl1_fix.py"))
        for g in ("3e10", "1e11"):
            for o in ("round500", "o1000_150"):
                for d in (1, 2):
                    p = os.path.join(DATA, sets["way"].format(g=g, o=o, d=d)); w = [os.path.getmtime(p+f"_t{t}.npz") for t in range(1, 6)]; assert fix < w[0] and w == sorted(w) and json.load(open(p+".json"))["out"][-1]["t"] > 4.95, ("old, mixed or not ended", p)
    for g in ("3e10", "1e11"):
        L = [snap(os.path.join(DATA, f"lbl1/runs/P_{g}_alone_d1_orig_t{t}.npz"), True) for t in range(1, 6)]; out["runs"][f"alone {g}"] = [q["ds"].tolist() for q in L]; out[f"m30 {g}"] = float(np.mean([q["m30"] for q in L]))
        for k, f in sets.items():
            for o in ("round500", "o1000_150"):
                for d in (1, 2):
                    for t in range(1, 6):
                        p = os.path.join(DATA, f.format(g=g, o=o, d=d)+f"_t{t}.npz")
                        if os.path.exists(p): q = snap(p); out["runs"][f"{k} {g} {o} d{d} t{t}"] = dict(r=q["r"], ds=q["ds"].tolist(), smooth=q["smooth"].tolist(), m30=q["m30"], s30=q["s30"])
        print(g, "done", flush=True)
    for g, o in (("3e10", "round500"), ("1e11", "o1000_150")):
        p = os.path.join(DATA, f"wds1/runs/P_{g}_{o}_d1_{NAME}_t3.npz"); a = project(p); b = np.interp(np.log([30., 100.]), np.log(R), snap(p)["ds"]); print(f"own check, {g} {o} after 3 billion years, DS at 30 and 100 kpc: from 600 directions {a[0]:.2f} {a[1]:.2f}, by the formula {b[0]:.2f} {b[1]:.2f} Msun/pc^2")
    assert all(np.isfinite(np.array(v["ds"] if isinstance(v, dict) else v)).all() for v in out["runs"].values())
    json.dump(out, open(os.path.join(HERE, OUT), "w")); print(len(out["runs"]), "entries, runs", NAME)
