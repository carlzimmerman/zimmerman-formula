#!/usr/bin/env python3
"""DWP1 section 6. Opens the real speeds ONLY if the forecast's main row calls a comparison separable (P3 >= 0.5 in one direction). Usage: dwp1_grade.py <footing> [seed]"""
import time; from dwp1_lib import *; t0 = time.time(); foot = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1; rng = np.random.default_rng(500 + seed)
P = json.load(open(f"{HERE}/runs/{foot}_main_1.json"))["P"]; SEP = [(x, y) for x, y in (("L1", "H"), ("L0", "H"), ("L1", "B")) if max(P[f"{x} over {y}"]["P3"], P[f"{y} over {x}"]["P3"]) >= 0.5]
if not SEP: sys.exit(f"[{foot}] no comparison is separable: the real speeds stay unread")
print(f"[{foot}] separable: {SEP}")
V = {(q["companion"], q["primary"]): float(q["dV_helio"]) for q in csv.DictReader(open(HERE + "/data/speeds.tsv"), delimiter="\t")}; HEL = np.array([V[k["companion"], k["primary"]] for k in LINKS]); LG = HEL + np.array([k["dV_frame"] for k in LINKS]); ALL = np.arange(len(LINKS)); GOOD = np.array([i for i in ALL if LINKS[i]["dD_kpc"] == LINKS[i]["dD_kpc"]]); PR = [k["primary"] for k in LINKS]
bins = lambda dv: np.clip(((dv + 250) / DV).astype(int), 0, len(VC) - 1)
def nulls(T, n=20000):
    A = rng.normal(0, 1, n); f = rng.uniform(0, 0.3, n); o = {}
    for m in T:
        a = np.argmin(np.abs(LA[None] - (A * PRI[m])[:, None]), 1); d = np.empty((n, T[m].shape[0]), np.int64); C = np.cumsum(T[m].astype(float), 2); C /= C[:, :, -1:]
        for i in range(d.shape[1]): u = rng.random(n); q = (C[i][a] < u[:, None]).sum(1); d[:, i] = np.where(rng.random(n) < f, rng.integers(0, len(VC), n), np.minimum(q, len(VC) - 1))
        o[m] = d
    return o
def word(T, D, idx, dv, x, y):
    Px, Py = lnZ_parts(T[x][idx], x), lnZ_parts(T[y][idx], y); G = lambda d: 2 * np.concatenate([lnZ(Px, d[i:i + 500]) - lnZ(Py, d[i:i + 500]) for i in range(0, len(d), 500)]); g = float(G(bins(dv)[idx][None])[0]); gy, gx = G(D[y][:, idx]), G(D[x][:, idx]); py, px = float((gy >= g).mean()), float((gx <= g).mean())      # py: how often Y looks this much like X; px: how often X looks this little like X
    a, b = py < 0.00135, px < 0.00135; return g, py, px, ("NEITHER FITS" if a and b else f"FAVOURS {x}" if a else f"FAVOURS {y}" if b else "CANNOT TELL")
def freeA(T, idx, dv, m):
    d = bins(dv); L = np.log(np.maximum((1 - FS)[None, None, :, None] * T[idx][:, :, None, :] + FS[None, None, :, None] / 500, 1e-12)); s = sum(L[j][:, :, d[i]] for j, i in enumerate(idx)).max(1); g = LA[s > s.max() - 0.5]; b = LA[s.argmax()]; e = max(0.02, (g.max() - g.min() + 0.04) / 2); return b, e, abs(b) / math.hypot(e, PRI[m])
OUT = dict(foot=foot, sep=SEP, rows={}, S={}); ROWS = dict(main={}, settled=dict(settled=True), g12=dict(gamma=1.2), g24=dict(gamma=2.4), nomatter=dict(bg=0), H5=dict(hcut=5.0)); MS = ["L0", "L1", "B", "H", "N"]
for row, o in ROWS.items():
    ms = MS if row == "main" else sorted({m for p in SEP for m in p}); T = {m: table(m, foot, rng, dict(OPT, **o)) for m in ms}; D = nulls({m: T[m] for m in {q for p in SEP for q in p}})
    if row == "main": TM, DM = T, D
    for x, y in SEP: r = word(T, D, ALL, LG, x, y); OUT["rows"][f"{row} {x},{y}"] = r; print(f"[{foot}] {row:9s} {x} against {y}: G {r[0]:+.1f}; {y} gives this or more {100 * r[1]:.2f}%, {x} this or less {100 * r[2]:.2f}% -> {r[3]}", flush=True)
for x, y in SEP:
    for nm, idx, dv in (("good", GOOD, LG), ("helio", ALL, HEL)): r = word(TM, DM, idx, dv, x, y); OUT["rows"][f"{nm} {x},{y}"] = r; print(f"[{foot}] {nm:9s} {x} against {y}: G {r[0]:+.1f}; {100 * r[1]:.2f}% / {100 * r[2]:.2f}% -> {r[3]}")
    L = {p: word(TM, DM, np.array([i for i in ALL if PR[i] != p]), LG, x, y) for p in dict.fromkeys(PR)}; OUT["leave"] = {**OUT.get("leave", {}), f"{x},{y}": L}; w0 = OUT["rows"][f"main {x},{y}"][3]; ch = [f"{p} -> {r[3]}" for p, r in L.items() if r[3] != w0]; print(f"[{foot}] leave one out, {x} against {y}: " + ("; ".join(ch) if ch else "no word changes") + f"; G from {min(r[0] for r in L.values()):+.1f} to {max(r[0] for r in L.values()):+.1f}")
NEAR = np.array([i for i in ALL if LINKS[i]["Rp_kpc"] < 100]); FAR = np.setdiff1d(ALL, NEAR)
for m in MS:
    for nm, idx in (("all", ALL), ("near", NEAR), ("far", FAR)): b, e, S = freeA(TM[m], idx, LG, m); OUT["S"][f"{m} {nm}"] = [b, e, S]; print(f"[{foot}] {m:2s} {nm:4s}: speeds x {math.exp(b):.2f} (x/ {math.exp(e):.2f}), S {S:.1f} -> {'RULED OUT' if S >= 5 else 'STRAINED' if S >= 3 else 'ALLOWED'}")
json.dump(OUT, open(f"{HERE}/runs/{foot}_grade_{seed}.json", "w"), indent=0); print(f"{time.time() - t0:.0f} s")
