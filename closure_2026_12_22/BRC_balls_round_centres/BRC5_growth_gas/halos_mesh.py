#!/usr/bin/env python3
"""BRC5 section 4, measured: halos in the mesh runs, the same sky with and without the law. Groups by friends of friends (link 0.2, cold particles); M200c round the densest place of each group.
Same halo: the group that holds most of its particles. Same rank: the k-th heaviest against the k-th heaviest, which is what a count by galaxies sees. -> halos_mesh.out, halos_mesh.json"""
from law import *
import json, re, glob
from scipy.spatial import cKDTree
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def load(tag, z):
    f = f"{HERE}/runs/F{tag}_z{z}.npz"
    if not os.path.exists(f): return None
    d = np.load(f); return d if "x" in d.files else None
def halos(tag, z, box, n, nmin=60):
    """FoF mass, M200c, for groups of at least nmin particles (Msun)"""
    c = f"{HERE}/runs/M{tag}_z{z}.json"
    if os.path.exists(c): return json.load(open(c))
    d = load(tag, z); lab = d["lab"]; x = d["x"].astype(np.float64) * box / 65536; T = cKDTree(x, boxsize=box * (1 + 1e-12)); mp = RHOM * (1 - 0) * (box / n * MPC) ** 3 / MS; cnt = np.bincount(lab[lab >= 0]); g = np.nonzero(cnt >= nmin)[0]; o = np.argsort(lab, kind="stable"); st = np.searchsorted(lab[o], g); a = 1 / (1 + float(z)); rc = (Om / a ** 3 + OL) / Om * a ** 3 * 200; rho = RHOM * MPC ** 3 / MS; res = dict(id=g.tolist(), fof=(cnt[g] * mp).tolist(), m200=[], cen=[]); cell = box / n
    for i, s in zip(g, st):
        p = x[o[s:s + cnt[i]]]; q = p[:: max(1, len(p) // 400)]; k = T.query_ball_point(q, 1.5 * cell, return_length=True); c0 = q[int(np.argmax(k))]
        for _ in range(3): b = np.array(T.query_ball_point(c0, 1.5 * cell)); e = x[b] - c0; e -= box * np.round(e / box); c0 = (c0 + e.mean(0)) % box
        R = 2.5 * (3 * cnt[i] * mp / (4 * math.pi * 200 * rho)) ** (1 / 3) + 2 * cell; b = np.array(T.query_ball_point(c0, R)); e = x[b] - c0; e -= box * np.round(e / box); r = np.sort(np.sqrt((e ** 2).sum(1))) + 1e-9; m = np.arange(1, len(r) + 1) * mp; ok = m > rc * rho * 4 * math.pi / 3 * r ** 3; j = np.nonzero(~ok & (np.arange(len(r)) > 8))[0]; res["m200"].append(float(m[j[0] - 1]) if len(j) else float(m[-1])); res["cen"].append(c0.tolist())
    json.dump(res, open(c, "w")); return res
BIN = (11.25, 11.5, 11.75, 12., 12.25, 12.5, 12.75, 13., 13.5, 14., 14.5, 15.)
if __name__ == "__main__":
    P("BRC5 halos on the mesh, T1 + T2 (or as said) against the standard run of the same seed. M200c smoothed by the mesh: only the ratio is used. Change in dex, by standard mass"); tags = sorted(re.match(r"F(B\d+_N\d+_canonical_none.*)_z0\.npz", os.path.basename(f)).group(1) for f in glob.glob(HERE + "/runs/FB*_canonical_none*_z0.npz")); RK = {}
    for tg in tags:
        box, n = float(re.match(r"B(\d+)", tg).group(1)), int(re.search(r"N(\d+)", tg).group(1)); suf = tg.split("none")[1]
        for z in ("1", "0"):
            if load(tg, z) is None: continue
            A = halos(tg, z, box, n)
            for f in FOOT:
                for l in ("T1T2", "T2", "T1"):
                    t2 = f"B{box:g}_N{n}_{f}_{l}{suf}"
                    if load(t2, z) is None: continue
                    B = halos(t2, z, box, n); la, lb = load(tg, z)["lab"], load(t2, z)["lab"]; w = int(lb.max()) + 2; on = la >= 0; kk, kn = np.unique(la[on].astype(np.int64) * w + lb[on] + 1, return_counts=True); ka, kb = kk // w, kk % w - 1; best = {}
                    for x, y, c in zip(ka, kb, kn):
                        if y >= 0 and c > best.get(x, (0, 0))[0]: best[x] = (c, y)
                    ib = {g: i for i, g in enumerate(B["id"])}; ma, mb, mw = [], [], []
                    for i, g in enumerate(A["id"]):
                        if g in best and best[g][1] in ib: j = ib[best[g][1]]; ma.append(A["m200"][i]); mb.append(B["m200"][j]); mw.append(j)
                    nn = [int(((np.array(A['m200']) >= 10 ** lo) & (np.array(A['m200']) < 10 ** hi)).sum()) for lo, hi in zip(BIN[:-1], BIN[1:])]; ma, mb, mw = np.array(ma), np.array(mb), np.array(mw); us, uc = np.unique(mw, return_counts=True); eaten = 1 - len(us) / max(len(mw), 1); o1, o2, o3, o4 = [], [], [], []
                    for key, dst in (("m200", o2), ("fof", o3)):
                        sa, sb = np.sort(A[key])[::-1], np.sort(B[key])[::-1]; k = min(len(sa), len(sb)); d = np.log10(sb[:k] / sa[:k])
                        for lo, hi in zip(BIN[:-1], BIN[1:]): s = (np.log10(sa[:k]) >= lo) & (np.log10(sa[:k]) < hi); dst.append(float(d[s].mean()) if s.sum() >= 3 else None)
                    for lo, hi in zip(BIN[:-1], BIN[1:]): s = (np.log10(ma) >= lo) & (np.log10(ma) < hi); o1.append(float(np.median(np.log10(mb[s] / ma[s]))) if s.sum() >= 3 else None); na, nb = (np.array(A["m200"]) >= 10 ** lo).sum(), (np.array(B["m200"]) >= 10 ** lo).sum(); o4.append(float(nb / na) if na >= 3 else None)
                    fm = lambda o: " ".join("   --" if v is None else f"{v:+.2f}" for v in o); P(f"[{f:9s}] {l:4s} box {box:g} N{n}{suf} z {z}, lg M {BIN[0]:g} to {BIN[-1]:g}: same halo {fm(o1)} | same rank M200c {fm(o2)} | same rank FoF {fm(o3)} | number above x " + " ".join("  --" if v is None else f"{v:.2f}" for v in o4) + f" | standard groups that became one with another {100*eaten:.0f} per cent")
                    RK.setdefault((f, l, z), []).append((box, suf, o1, o2, o3, nn, n))
    P("\nTABLE FOR THE HALO COUNT, today: change of the halo at the same rank, dex, mean over boxes and seeds weighted by the number of halos; only where a halo has 300 particles or more"); MID = np.array([(a + b) / 2 for a, b in zip(BIN[:-1], BIN[1:])]); C = json.load(open(HERE + "/count.json")) if os.path.exists(HERE + "/count.json") else None; TB = dict(lgM200c_standard=MID.tolist()); SHOW = (10., 10.5, 10.75, 11., 11.3)
    for (f, l, z), v in RK.items():
        if z != "0" or l != "T1T2": continue
        for nm, ix in (("M200c", 3), ("FoF", 4)):
            num, den = np.zeros(len(MID)), np.zeros(len(MID)); sq = np.zeros(len(MID))
            for r in v:
                mp = RHOM * (r[0] / r[6] * MPC) ** 3 / MS
                for i, lo in enumerate(BIN[:-1]):
                    if r[ix][i] is not None and 10 ** lo > 300 * mp: num[i] += r[5][i] * r[ix][i]; sq[i] += r[5][i] * r[ix][i] ** 2; den[i] += r[5][i]
            m = np.where(den > 0, num / np.maximum(den, 1), np.nan); sd = np.sqrt(np.maximum(sq / np.maximum(den, 1) - m ** 2, 0)); TB[f"{f}|{nm}"] = [None if x != x else float(x) for x in m]; P(f"[{f:9s}] {nm:5s} at standard lg M200c " + ", ".join(f"{a:.2f}: {b:+.2f} ({c:.2f})" for a, b, c in zip(MID, m, sd) if b == b) + "   (in brackets: spread between runs)")
            if C:
                ok = m == m; y = np.array(C["standard"]); B_ = np.array(C["lgMb"]); d = np.interp(y, MID[ok], m[ok]); TB[f"{f}|{nm}|lgM200c_at_lgMb"] = (y + d).tolist(); TB["lgMb"] = B_.tolist(); at = [float(np.interp(q, B_, d)) for q in SHOW]; TB[f"{f}|{nm}|change"] = at; P(f"[{f:9s}] {nm:5s} halo at fixed ordinary mass, lg M_b {', '.join(map(str, SHOW))}: " + " ".join(f"{q:+.2f}" for q in at) + f" ({'holds' if max(map(abs, at)) <= .2 else 'MOVED'}, line 0.2)")
    json.dump(TB, open(os.path.join(HERE, "halo_table.json"), "w"))
    RES = {"|".join(k): [dict(box=a, seed=b, same=c, rank=d, rankfof=e, n=g) for a, b, c, d, e, g, _ in v] for k, v in RK.items()}; RES["bins"] = BIN; json.dump(RES, open(os.path.join(HERE, "halos_mesh.json"), "w")); open(os.path.join(HERE, "halos_mesh.out"), "w").write("\n".join(OUT) + "\n")
