#!/usr/bin/env python3
"""CFF1 re-solve rounds (frozen KA2 rule and ADDENDUM_A1.md): solve each layout and class on the fast evaluator, run the solutions through the
real graders, correct the fast evaluator with the direct values, repeat until every score agrees within 0.10.
    python3 cff1_round.py ROUND       (1, 2, 3)      writes tmp/round<R>.json, sol/*.json, cache/R<R>_*.json
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, subprocess, sys, importlib.util
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("s", os.path.join(HERE, "cff1_solve.py")); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
J, NODES, NK, HS, HH, LN10 = S.J, S.NODES, S.NK, S.HS, S.HH, S.LN10; PTN = ("LoCuSS", "CCCP", "CLASH", "XXL"); os.makedirs(os.path.join(HERE, "sol"), exist_ok=True)
class Model2:
    def __init__(s, lay):
        s.lay = lay; b = J("cache", "L_base.json"); s.keys = list(b["cells"]["canonical"]["h0672"]); s.lab = []; g = lambda q: np.array([q["cells"]["canonical"][HH[h]][k]["Z"] for h in HS for k in s.keys]); s.K0 = g(b); s.c, s.dq = np.zeros((len(s.K0), NK)), np.zeros((len(s.K0), NK)); s.x0 = b["xcop"]["canonical"]["mean"]; resp = []
        for k in range(NK):
            if lay == 1: q = J("cache", f"L_hat{k:02d}.json"); s.c[:, k] = g(q) - s.K0; resp.append((k, 1.0, q["xcop"]["canonical"]["mean"] - s.x0))
            else:
                q = J("cache", f"M_f{k:02d}.json"); B = g(q) - s.K0; resp.append((k, 1.0, q["xcop"]["canonical"]["mean"] - s.x0))
                if k >= 4: p = J("cache", f"M_h{k:02d}.json"); A = g(p) - s.K0; resp.append((k, 0.5, p["xcop"]["canonical"]["mean"] - s.x0)); s.c[:, k], s.dq[:, k] = 4 * A - B, 2 * B - 4 * A
                else: s.c[:, k] = B
        xs = sorted({q[3] for q in b["stat"] if q[0] == 1 and q[1] == "canonical"}); s.XB = S.basis(xs); s.nx = len(xs)
        def xm(f, p, lam): return -np.log10(np.maximum(1 + f * (np.maximum(s.XB @ lam, 1e-6) ** p - 1), 1e-3)).mean()
        def hatv(k, a): v = np.ones(NK); v[k] += a; return v
        r = least_squares(lambda t: [xm(t[0], t[1] if lay == 2 else 1.0, hatv(k, a)) - v for k, a, v in resp], [0.85, 1.0]); s.f, s.p = r.x[0], (r.x[1] if lay == 2 else 1.0); s.xres = float(np.abs(r.fun).max()); s.xm = lambda lam: xm(s.f, s.p, lam)
        for h in HS: s.lab += [("KiDS", f"{k} h{h}") for k in s.keys]
        s.T = {(p, h): J("tmp", f"t{lay}_{p}_{h}.json") for p in ("HSC",) + PTN + ("S5",) for h in HS}; s.LG = np.array(s.T["HSC", 0.672]["lgrid"]); s.hs, s.pt, s.s5 = {}, {}, {}
        for h in HS:
            s.lab += [("HSC", f"{q} h{h}") for q in ("outer", "0.5-1.4", "shape")]; s.hs[h] = [{**{k: np.array(q[k], float) for k in ("W", "Lz", "R", "d", "s")}, "T": np.array(q["T"]), "B": S.basis(q["x"])} for q in (s.T["HSC", h][b_] for b_ in ("H_z1", "H_z2", "H_z3"))]
        for h in HS:
            for n in PTN: q = s.T[n, h][n]; ML, T = np.array(q["ML"]), np.array(q["T"]); s.pt[n, h] = (ML, T, S.basis(q["x"]), s.bs(ML, T[list(s.LG).index(1.0)])); s.lab.append((n, f"level h{h}"))
        for h in HS:
            q = s.T["S5", h]["SPT"]; ML, T = np.array(q["ML"]), np.array(q["T"]); s.s5["SPT", h] = (ML, T, S.basis(q["x"]), s.bs(ML, T[list(s.LG).index(1.0)])); s.lab.append(("SPT", f"level h{h}"))
            for n in ("eFEDS 2e+14", "eFEDS 5e+13"): q = s.T["S5", h][n]; s.s5[n, h] = (np.array(q["L"]), np.array(q["s"]), S.basis([q["x"]])); s.lab.append((n, f"level h{h}"))
        s.lab.append(("X-COP", "mean / 0.025")); s.samp = np.array([a for a, _ in s.lab]); s.corr = np.zeros(len(s.lab))
    @staticmethod
    def bs(ML, B):
        r = np.random.default_rng(11); v = []
        for _ in range(2000): i = r.integers(0, len(ML), len(ML)); d = ML[i].sum(); v.append(math.log10(d / B[i].sum()) if d > 0 else np.nan)
        return float(np.nanstd(v))
    def at(s, T, l):
        j = np.clip(np.searchsorted(s.LG, l) - 1, 0, len(s.LG) - 2); w = (l - s.LG[j]) / (s.LG[j + 1] - s.LG[j]); i = np.arange(len(l)); w = w.reshape((-1,) + (1,) * (T.ndim - 2)); return (1 - w) * T[j, i] + w * T[j + 1, i]
    def hsc(s, bins, get):
        o = {"out": [], "anc": [], "A": []}
        for q, a in enumerate(bins):
            t = get(q, a); m = (t[:, 0] / (1 - a["Lz"][:, None] * t[:, 1]) * a["W"][:, None]).sum(0) / a["W"].sum(); g = {}
            for lb, lo, hi in (("out", 1.9, 3.05), ("anc", .5, 1.4)):
                u = (a["R"] >= lo) & (a["R"] <= hi); w = 1 / a["s"][u] ** 2; dm = (w * a["d"][u]).sum() / w.sum(); g[lb] = (math.log10(dm / ((w * m[u]).sum() / w.sum())), math.sqrt(1 / w.sum()) / dm / LN10); o[lb].append(g[lb])
            o["A"].append((g["out"][0] - g["anc"][0], math.hypot(g["out"][1], g["anc"][1])))
        r = []
        for lb in ("out", "anc", "A"): v, e = np.array(o[lb]).T; w = 1 / e ** 2; r.append((w * v).sum() / math.sqrt(w.sum()))
        return r
    def raw(s, lam):
        lam = np.asarray(lam, float); d = lam - 1; cr = 0.25 * ((s.dq[:, :-1] + s.dq[:, 1:]) * d[:-1] * d[1:]).sum(1) * (s.lay == 2); Z = list(s.K0 + s.c @ d + s.dq @ d ** 2 + cr)
        for h in HS: Z += s.hsc(s.hs[h], lambda q, a: s.at(a["T"], a["B"] @ lam))
        for h in HS:
            for n in PTN: ML, T, B, sL = s.pt[n, h]; Z.append(math.log10(ML.sum() / s.at(T, B @ lam).sum()) / sL)
        for h in HS:
            ML, T, B, sL = s.s5["SPT", h]; Z.append(math.log10(ML.sum() / s.at(T, B @ lam).sum()) / sL)
            for n in ("eFEDS 2e+14", "eFEDS 5e+13"): L, e, B = s.s5[n, h]; l = (B @ lam)[0]; Z.append(float(np.interp(l, s.LG, L) / np.interp(l, s.LG, e)))
        return np.array(Z + [(s.x0 + s.xm(lam)) / 0.025])
    def score(s, lam): return s.raw(lam) + s.corr
    def direct(s, tag):
        """every score of a solution from the real graders' own output"""
        k = J("cache", f"{tag}.json"); Z = [k["cells"]["canonical"][HH[h]][q]["Z"] for h in HS for q in s.keys]; t = lambda p, h: J("tmp", f"t{s.lay}_{p}_{h}_{tag}.json")
        for h in HS: D = t("HSC", h); Z += s.hsc(s.hs[h], lambda q, a: np.array(D[("H_z1", "H_z2", "H_z3")[q]]["T"][0]))
        for h in HS:
            for n in PTN: Z.append(math.log10(s.pt[n, h][0].sum() / np.sum(t(n, h)[n]["T"][0])) / s.pt[n, h][3])
        for h in HS:
            D = t("S5", h); Z.append(math.log10(s.s5["SPT", h][0].sum() / np.sum(D["SPT"]["T"][0])) / s.s5["SPT", h][3]); Z += [D[n]["L"][0] / D[n]["s"][0] for n in ("eFEDS 2e+14", "eFEDS 5e+13")]
        return np.array(Z + [k["xcop"]["canonical"]["mean"] / 0.025]), k["xcop"]["canonical"]["rms"]
def run_direct(tags):
    jobs = []
    for tag, lay, lam in tags: json.dump(dict(lam=list(map(float, lam)), layout=lay, tag=tag), open(os.path.join(HERE, "sol", f"{tag}.json"), "w")); jobs.append(dict(tag=tag, lam=list(map(float, lam)), layout=lay))
    jf = os.path.join(HERE, "tmp", "jobs_round.json"); json.dump(jobs, open(jf, "w")); cmd = [["nice", "-n", "15", sys.executable, os.path.join(HERE, "cff1_kids.py"), f"{i}/{len(jobs)}", jf] for i in range(len(jobs))]
    cmd += [["nice", "-n", "15", sys.executable, "-I", os.path.join(HERE, "cff1_tab2.py"), str(lay), p, str(h), os.path.join(HERE, "sol", f"{tag}.json")] for tag, lay, _ in tags for p in ("HSC",) + PTN + ("S5",) for h in HS]
    with ThreadPoolExecutor(8) as ex: r = list(ex.map(lambda c: subprocess.run(c, capture_output=True, text=True), cmd))
    bad = [(" ".join(c[3:]), q.stderr[-300:]) for c, q in zip(cmd, r) if q.returncode]; assert not bad, bad[:2]
if __name__ == "__main__":
    RD = int(sys.argv[1]); M = {1: Model2(1), 2: Model2(2)}; one = np.ones(NK); out = {}
    print("fast evaluator at lambda = 1, layouts 1 and 2 agree with the frozen model to", max(float(np.abs(M[l].raw(one) - S.Model().raw(one)).max()) for l in (1, 2)), "; X-COP response fit, largest miss (dex)", round(M[1].xres, 4), round(M[2].xres, 4), "clusters", M[1].nx)
    PRE = J("tmp", f"round{RD - 1}.json") if RD > 1 else {}; tags = []
    for l in (1, 2):
        for c in ("A", "C"):
            k = f"{l}{c}"; m = M[l]
            if PRE and PRE[k]["gap"] <= .10: out[k] = PRE[k]; continue
            m.corr = np.array(PRE[k]["corr"]) if PRE else np.zeros(len(m.lab)); t, lam = S.minimax(m, c, starts=8); out[k] = dict(t=t, lam=list(map(float, lam)), fast=list(m.score(lam)), tag=f"R{RD}_{k}"); tags.append((f"R{RD}_{k}", l, lam))
    run_direct(tags)
    for tag, l, lam in tags:
        k = tag.split("_")[1]; m = M[l]; D, rms = m.direct(tag); gap = float(np.abs(D - np.array(out[k]["fast"])).max()); out[k].update(gap=gap, corr=list(D - m.raw(lam)), direct=float(np.abs(D).max()), rms=rms)
        m.corr = np.array(out[k]["corr"]); print(f"layout {l} class {k[1]}: t* fast {out[k]['t']:.2f}, real graders {out[k]['direct']:.2f}, largest disagreement {gap:.3f}; X-COP rms {rms:.3f}\n   lam " + " ".join(f"{x:.2f}" for x in lam) + "\n   " + S.show(m, lam), flush=True)
    json.dump(out, open(os.path.join(HERE, "tmp", f"round{RD}.json"), "w"))
