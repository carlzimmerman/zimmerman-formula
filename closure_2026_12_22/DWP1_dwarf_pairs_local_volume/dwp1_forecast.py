#!/usr/bin/env python3
"""DWP1 forecast: can made-up samples of these links tell the models apart? Usage: dwp1_forecast.py <footing> <row> [seed]. Reads no real speed.
Rows: main, settled, g12, g24, nomatter, H5, good, plane, more (list repeated), depth (distances along the line of sight known), d05 and d02 (every distance good to 0.05 / 0.02 mag; after the fact), wide (0.12 for L1 and N; after the blind report). DWP1_MUTATE=1: the law's pull replaced by halos' (wrong twin)."""
import time; from dwp1_lib import *; import dwp1_lib as LIB
foot, row = sys.argv[1:3]; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1; rng = np.random.default_rng(1000 * seed + 17); t0 = time.time()
opt = dict(OPT, **dict(settled=dict(settled=True), g12=dict(gamma=1.2), g24=dict(gamma=2.4), nomatter=dict(bg=0), H5=dict(hcut=5.0), plane=dict(plane=True)).get(row, {}))
if os.environ.get("DWP1_MUTATE"): _q = LIB.cloud; LIB.cloud = lambda m, k, f, g, o: _q("H" if m in ("L0", "L1") else m, k, f, g, o)      # wrong twin: the law moves as halos do
if row == "wide": PRI.update(L1=0.12, N=0.12); SCAT.update(L1=0.12, N=0.12)      # after the blind report: where the outside pull or plain Newton rules, speed goes as the root of mass
links = [k for k in LINKS if k["dD_kpc"] == k["dD_kpc"]] if row == "good" else LINKS; VOTE = [("L1", "H"), ("H", "L1"), ("L0", "H"), ("H", "L0"), ("L1", "B"), ("B", "L1")]; REP = [("B", "H"), ("H", "B"), ("L1", "N"), ("H", "N"), ("B", "N"), ("N", "L1"), ("N", "H"), ("L0", "L1"), ("L1", "L0")]
NN, NP = 20000, 4000; OUT = dict(foot=foot, row=row, seed=seed, links=len(links), P={})
def batch(P, idx): return np.concatenate([lnZ(P, idx[i:i + 500]) for i in range(0, len(idx), 500)])
def power(T, pairs, nn=NN, np_=NP, copies=1):
    Pm = {m: lnZ_parts(T[m], m) for m in T}; res = {}; many = lambda m, n, null, lnA=0.0: [draw(T[m], m, n, rng, null, lnA) for _ in range(copies)]
    def LZ(P, D):      # the list repeated: same A and f for all copies
        Q, w = P; o = []
        for i in range(0, len(D[0]), 500):
            s = 0.0
            for d in D:
                x = d[i:i + 500]
                for l in range(Q.shape[0]): s = s + np.moveaxis(Q[l][:, :, x[:, l]], 2, 0).astype(np.float64)
            s = s + w; m = s.max((1, 2), keepdims=True); o.append(m[:, 0, 0] + np.log(np.exp(s - m).sum((1, 2))))
        return np.concatenate(o)
    nul, alt = {}, {}
    def null_draw(m):
        A = rng.normal(0, PRI[m], nn); f = rng.uniform(0, 0.3, nn); return [draw_at(T[m], A, f) for _ in range(copies)]
    for X, Y in pairs:
        if Y not in nul: nul[Y] = null_draw(Y)
        if X not in alt: alt[X] = [draw_at(T[X], np.zeros(np_), np.full(np_, 0.1)) for _ in range(copies)]
        g0 = 2 * (LZ(Pm[X], nul[Y]) - LZ(Pm[Y], nul[Y])); g1 = 2 * (LZ(Pm[X], alt[X]) - LZ(Pm[Y], alt[X])); l3, l2 = np.quantile(g0, [1 - 0.00135, 1 - 0.0228]); res[f"{X} over {Y}"] = dict(P3=float((g1 > l3).mean()), P2=float((g1 > l2).mean()), line3=float(l3), median=float(np.median(g1)), null_median=float(np.median(g0)))
    return res
def draw_at(T, A, f):
    n = len(A); a = np.argmin(np.abs(LA[None] - A[:, None]), 1); o = np.empty((n, len(T)), np.int64); C = np.cumsum(T.astype(np.float64), 2); C /= C[:, :, -1:]
    for i in range(len(T)): u = rng.random(n); q = (C[i][a] < u[:, None]).sum(1); o[:, i] = np.where(rng.random(n) < f, rng.integers(0, len(VC), n), np.minimum(q, len(VC) - 1))
    return o
def show(r, tag=""):
    for k, v in r.items(): print(f"[{foot}] {row}{tag}: {k:10s} P3 {v['P3']:.3f}  P2 {v['P2']:.3f}  (line {v['line3']:.1f}, median {v['median']:.1f}, null median {v['null_median']:.1f})", flush=True)
MOD = ["L0", "L1", "B", "H"] + (["N"] if row == "main" else [])
if row in ("depth", "d05", "d02"):
    acc = {}
    for q in range(3):
        z = [float(znodes(k, opt, rng, 1)[0]) for k in links]; s = {"d05": 0.05, "d02": 0.02}.get(row)      # d05, d02: every galaxy's distance good to 0.05 or 0.02 mag
        lk = links if s is None else [dict(k, sig_dD_kpc=(e := 0.4605 * s * math.sqrt(2) * k["Rp_kpc"] / k["angle_rad"]), dD_kpc=x + e * rng.normal(), tag=i) for i, (k, x) in enumerate(zip(links, z))]
        T = {m: table(m, foot, rng, opt, lk, z if s is None else None) for m in MOD}; r = power(T, VOTE, 8000, 1500)
        for k, v in r.items(): acc.setdefault(k, []).append(v)
    r = {k: {j: float(np.mean([v[j] for v in vs])) for j in vs[0]} for k, vs in acc.items()}; OUT["P"] = r; show(r)
else:
    T = {m: table(m, foot, rng, opt, links) for m in MOD}; print(f"[{foot}] {row}: tables {time.time() - t0:.0f} s", flush=True)
    if row == "more":
        for c in (2, 4, 8, 16):
            r = power(T, VOTE, 6000, 800, c); OUT["P"][str(c)] = r; show(r, f" x{c}")
    else:
        r = power(T, VOTE + (REP if row == "main" else []), *((NN, NP) if row == "main" else (10000, 2000))); OUT["P"] = r; show(r)
    if row == "main":
        s = {}      # the spread each model expects, near and far, without floor
        for m in MOD: p = T[m][:, len(LA) // 2] * DV; s[m] = [float(np.sqrt(np.mean([(p[i] * VC ** 2).sum() for i, k in enumerate(links) if lo <= k["Rp_kpc"] < hi]))) for lo, hi in ((0, 30), (30, 100), (100, 250), (250, 700))]
        OUT["spread"] = s; [print(f"[{foot}] spread of dV, {m}: " + ", ".join(f"{x:.0f}" for x in s[m]) + " km/s at 0-30, 30-100, 100-250, 250-700 kpc") for m in s]
        # (e) and the free-A reading; (f) sabotage
        def fitA(T, d):
            L = np.log(np.maximum((1 - FS)[None, None, :, None] * T[:, :, None, :] + FS[None, None, :, None] / 500, 1e-12)); s = sum(np.moveaxis(L[i][:, :, d[:, i]], 2, 0) for i in range(len(T))).max(2); j = s.argmax(1); b = LA[j]; e = []
            for q in range(len(d)): g = LA[s[q] > s[q].max() - 0.5]; e.append(max(0.02, (g.max() - g.min() + 0.04) / 2))
            return b, np.array(e)
        for m in ("L0", "L1", "B", "H"): b, e = fitA(T[m], draw_at(T[m], np.zeros(400), np.full(400, 0.1))); S = np.abs(b) / np.hypot(e, PRI[m]); OUT.setdefault("allowed", {})[m] = float((S < 3).mean()); OUT.setdefault("errA", {})[m] = float(np.median(e)); print(f"[{foot}] (e) samples from {m} read {m} as ALLOWED in {100 * (S < 3).mean():.1f} of 100; speed scale known to {100 * np.median(e):.0f} per cent")
        T2 = dict(T); i2 = int(np.argmin(np.abs(LA - math.log(2)))); T2["X2"] = np.stack([T["L1"][:, min(len(LA) - 1, max(0, i2 + q))] for q in range(-(len(LA) // 2), len(LA) // 2 + 1)], 1); PRI["X2"] = PRI["L1"]; r = power(T2, [("X2", "L1")]); OUT["sabotage"] = r["X2 over L1"]; b, e = fitA(T["L1"], draw_at(T["L1"], np.full(400, math.log(2)), np.full(400, 0.1))); S = np.abs(b) / np.hypot(e, PRI["L1"]); OUT["sabotage"]["freeA"] = float((S >= 3).mean()); print(f"[{foot}] (f) speeds doubled: told from L1 at 3 errors in {100 * r['X2 over L1']['P3']:.1f} of 100 (free A: {100 * (S >= 3).mean():.0f})")
json.dump(OUT, open(f"{HERE}/runs/{foot}_{row}_{seed}{'_MUTATE' if os.environ.get('DWP1_MUTATE') else ''}.json", "w"), indent=0); print(f"{time.time() - t0:.0f} s")
