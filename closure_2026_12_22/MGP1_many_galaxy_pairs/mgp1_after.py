"""MGP1, AFTER THE FACT, no word uses it: does the verdict lean on the widest ring, and what makes that ring slow? python3 -B mgp1_after.py"""
from mgp1_lib import *; import json; from concurrent.futures import ProcessPoolExecutor
L = []; R = json.load(open(HERE + "/mgp1_grade.json"))["data"]
def sc(d, p, k): q = R[d]; return grade(np.array(q["lnD"])[k], np.array(q["e"])[k], np.log(np.array(p))[k])
def edge(a):
    """width and floor in the widest ring for other windows and with true pairs only (simulation)"""
    kind, W = a
    if kind == "DESI": T = desi(W=W); w = None
    else:
        T = sim(W=W); w = weights(T, desi(W=W))
        if kind == "sim, within 1 Mpc": w = w * (T["d"] < 1000)
        if kind == "sim, beyond 1 Mpc": w = w * (T["d"] >= 1000)
    s, f = widths(T, w, nb=100, seed=4); return kind, W, s[0], s[1:].std(0), f[0]
if __name__ == "__main__":
    for f in FT:
        P = json.load(open(f"{HERE}/mgp1_forecast_{f}.json")); P["none"] = [1.] * 4
        for nm, k in (("all four rings", [0, 1, 2, 3]), ("without the widest", [0, 1, 2]), ("without the nearest", [1, 2, 3])): L.append(f"{f} {nm:20s}: S main / weakest data row  " + "; ".join(f"{t} {sc('main', P[m], k)[0]:.2f} / {min(sc(d, P[m], k)[0] for d in ('main', 'z < 0.10', 'third 0.6 dex', '|dv| < 1500', 'DESI redshifts only')):.2f}" for t, m in (("no push", "none"), ("mu 0", "main|0"), ("0.76", "main|0.76"), ("0.95", "main|0.95"), ("2", "main|2"), ("3.5", "main|3.5"))))
    with ProcessPoolExecutor(6) as ex: Z = list(ex.map(edge, [(k, W) for k in ("DESI", "sim", "sim, within 1 Mpc", "sim, beyond 1 Mpc") for W in (600., 1000.)]))
    for k, W, s, e, f in Z: L.append(f"{k:18s} |dv| < {W:4.0f}: s " + " ".join(f"{a:4.0f}+-{b:<3.0f}" for a, b in zip(s, e)) + "  floor " + " ".join(f"{x:.2f}" for x in f))
    print("\n".join(L)); open(HERE + "/mgp1_after.out", "w").write("\n".join(L) + "\n")
