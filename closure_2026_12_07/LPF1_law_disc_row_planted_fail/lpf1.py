"""LPF1 (LPF1_CRITERIA.md): planted fail on the law's own SPARC disc row. MUTATE=1: U gate removed (rms-only gate)."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "particle_path_a", "PA5_pauli_limited_fermion_medium"))
import pa5 as P5                                                   # read-only import (grader)
MUTATE = os.environ.get("MUTATE") == "1"
Q8 = P5.Q8; LINE = P5.LINE
out = {"mutate": MUTATE, "line": LINE}
fails = []


def gate(st):
    return st["rms"] <= LINE if MUTATE else st["gate"]


def cause(st):
    r, u = st["rms"] > LINE, not (0.50 <= st["U"] <= 0.80)
    return "BOTH" if (r and u) else "RMS" if r else "U" if u else "-"


for f in ("canonical", "alt"):
    S = P5.sparc_set(f)
    a0 = Q8.FOOT[f]
    A = [it for it in S if P5.half(it["name"]) == 0]
    def rows(items, s, withT, newton=False):
        rr = []
        for it in items:
            GB = it["q"]["GB"]
            g = GB if newton else Q8.nu(GB / (a0 * s)) * GB
            lgl = np.log10(np.maximum(g, 1e-300)) + (it["Tf"] if withT else 0.0)
            rr.append(P5.fit_mean(it["q"], lgl))
        return P5.pool(rr)
    rec = {"n_halfA": len(A), "n_full": len(S)}
    k1 = rows(A, 1.0, True); rec["K1_exact_s1"] = k1
    ref = {"canonical": (0.050746, 0.57), "alt": (0.051658, 0.52)}[f]
    rec["K1_pass"] = abs(k1["rms"] - ref[0]) < 1e-6 and abs(k1["U"] - ref[1]) < 1e-9
    k2 = rows(A, 1.0, False); rec["K2_algebraic_s1"] = k2; rec["K2_pass"] = bool(k2["gate"])
    if f == "canonical":
        k3 = rows(A, 1.0, False, newton=True); rec["K3_newton"] = k3["rms"]; rec["K3_pass"] = abs(k3["rms"] - 0.2418) < 1e-3
        if not rec["K3_pass"]: fails.append("K3")
    if not rec["K1_pass"]: fails.append(f"K1 {f}")
    if not rec["K2_pass"]: fails.append(f"K2 {f}")
    svals = sorted(set(list(np.geomspace(0.25, 4.0, 61)) + [0.25, 0.5, 1.0, 2.0, 4.0]))
    scan = []
    for s in svals:
        st = rows(A, s, False); scan.append(dict(s=float(s), rms=st["rms"], U=st["U"], gate=bool(gate(st)), cause=cause(st)))
    rec["scan"] = scan
    pl = {}
    for s in (2.0, 0.5):
        e = next(x for x in scan if abs(x["s"] - s) < 1e-12)
        pl[str(s)] = dict(e, word=("PLANTED FAIL CAUGHT (" + e["cause"] + ")") if not e["gate"] else "PLANTED FAIL NOT CAUGHT")
    rec["planted"] = pl
    i1 = next(i for i, x in enumerate(scan) if abs(x["s"] - 1.0) < 1e-12)
    def edge(key, step):
        i = i1
        if not key(scan[i]): return None
        while 0 <= i + step < len(scan) and key(scan[i + step]): i += step
        if not (0 <= i + step < len(scan)): return scan[i]["s"]
        return scan[i]["s"]   # last passing grid value (conservative)
    g_ = lambda x: x["gate"]
    r_ = lambda x: x["rms"] <= LINE
    lo, hi = edge(g_, -1), edge(g_, +1)
    rec["window_s"] = [lo, hi]; rec["window_kappa"] = [0.5 * lo, 0.5 * hi] if lo else None
    rec["window_rms_only_s"] = [edge(r_, -1), edge(r_, +1)]
    full_s1 = rows(S, 1.0, False); rec["full_algebraic_s1"] = full_s1
    out[f] = rec
out["controls_failed"] = fails
print(json.dumps(out, indent=1, default=float))
sys.exit(1 if fails else 0)
