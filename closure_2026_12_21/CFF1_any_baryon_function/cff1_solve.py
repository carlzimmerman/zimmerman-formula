#!/usr/bin/env python3
"""CFF1 solver (FROZEN_CRITERIA.md, commit 019b748252): the smallest possible largest score over all lines, over every allowed lambda(x).
    python3 -I cff1_solve.py       -> cff1.out, cff1.json, jobs_check.json      kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OUT = []; LN10 = math.log(10)
def P(s=""): print(s, flush=True); OUT.append(s)
J = lambda *p: json.load(open(os.path.join(HERE, *p))); NODES = np.array([round(12.2 + .2 * k, 1) for k in range(13)]); NK = 13; HS = (0.672, 0.686); HH = {0.672: "h0672", 0.686: "h0686"}
TH, TP, T5 = J("tmp", "tab_HSC.json"), J("tmp", "tab_PTD.json"), J("tmp", "tab_S5.json"); LG = np.array(T5["lgrid"])
def basis(x):
    x = np.array([NODES[0] if v is None else v for v in np.atleast_1d(np.array(x, dtype=object))], float); return np.array([np.interp(x, NODES, np.eye(NK)[k]) for k in range(NK)]).T
def interp_rows(T, lam): return np.array([np.interp(l, LG, T[:, i]) for i, l in enumerate(lam)])
class Model:
    """all scores for one choice of KiDS set (L Legacy, K KiDS-1000, C Legacy with calibrated gas) and HSC gas (G0, Gcal, Gdeep)"""
    def __init__(s, kids="L", hsc="G0"):
        s.b = J("cache", f"{kids}_base.json"); hat = [J("cache", f"{kids}_hat{k:02d}.json") for k in range(NK)]; s.keys = list(s.b["cells"]["canonical"]["h0672"]); s.lab, s.K0, s.KR = [], [], []
        for h in HS:
            for k in s.keys: s.lab.append(("KiDS", f"{k} h{h}")); s.K0.append(s.b["cells"]["canonical"][HH[h]][k]["Z"]); s.KR.append([q["cells"]["canonical"][HH[h]][k]["Z"] - s.K0[-1] for q in hat])
        s.K0, s.KR = np.array(s.K0), np.array(s.KR); s.x0 = s.b["xcop"]["canonical"]["mean"]; s.xW = np.array([-(q["xcop"]["canonical"]["mean"] - s.x0) / math.log10(1.85) for q in hat]); s.H = []
        for h in HS:
            for lb in ("outer", "0.5-1.4", "shape"): s.lab.append(("HSC", f"{lb} h{h}"))
            bins = []
            for b in ("H_z1", "H_z2", "H_z3"):
                q = TH[f"{hsc}|{h}|{b}"]; a = {k: np.array(q[k], float) for k in ("W", "Lz", "dN", "dC", "sN", "sC", "R", "d", "s")}; a["B"] = basis(q["x"]); bins.append(a)
            s.H.append(bins)
        s.PT = []
        for h in HS:
            for n in ("LoCuSS", "CCCP", "CLASH", "XXL"):
                q = TP[f"{n}|{h}"]; ML, N, C = (np.array(q[k], float) for k in ("ML", "N", "C")); r = np.random.default_rng(11); i = r.integers(0, len(ML), (2000, len(ML))); sL = float(np.std(np.log10(ML[i].sum(1) / (N + C)[i].sum(1)))); s.PT.append((ML, N, C, basis(q["x"]), sL)); s.lab.append((n, f"level h{h}"))
        s.S5 = []
        for h in HS:
            q = T5[f"SPT|{h}"]; T, ML = np.array(q["T"]), np.array(q["ML"]); B1 = T[list(LG).index(1.0)]; r = np.random.default_rng(11); bs = []
            for _ in range(2000): i = r.integers(0, len(ML), len(ML)); d = ML[i].sum(); bs.append(math.log10(d / B1[i].sum()) if d > 0 else np.nan)
            s.S5.append(("SPT", ML, T, basis(q["x"]), float(np.nanstd(bs)))); s.lab.append(("SPT", f"level h{h}"))
            for M in ("2e+14", "5e+13"): q = T5[f"eFEDS_{M}|{h}"]; s.S5.append(("E", np.array(q["L"]), np.array(q["s"]), basis([q["x"]]), None)); s.lab.append((f"eFEDS {M}", f"level h{h}"))
        s.lab.append(("X-COP", "mean / 0.025")); s.samp = np.array([a for a, _ in s.lab]); s.off = np.zeros(len(s.lab))
    def raw(s, lam):
        lam = np.asarray(lam, float); S = list(s.K0 + s.KR @ (lam - 1)); s.lev = {}
        for h, bins in zip(HS, s.H):
            o = {"out": [], "anc": [], "A": []}
            for a in bins:
                l = (a["B"] @ lam)[:, None]; m = ((a["dN"] + l * a["dC"]) / (1 - a["Lz"][:, None] * (a["sN"] + l * a["sC"])) * a["W"][:, None]).sum(0) / a["W"].sum(); g = {}
                for lb, lo, hi in (("out", 1.9, 3.05), ("anc", 0.5, 1.4)):
                    q = (a["R"] >= lo) & (a["R"] <= hi); w = 1 / a["s"][q] ** 2; dm = (w * a["d"][q]).sum() / w.sum(); g[lb] = (math.log10(dm / ((w * m[q]).sum() / w.sum())), math.sqrt(1 / w.sum()) / dm / LN10); o[lb].append(g[lb])
                o["A"].append((g["out"][0] - g["anc"][0], math.hypot(g["out"][1], g["anc"][1])))
            for lb in ("out", "anc", "A"): v, e = np.array(o[lb]).T; w = 1 / e ** 2; mu, se = (w * v).sum() / w.sum(), 1 / math.sqrt(w.sum()); S.append(mu / se); s.lev[f"HSC {lb} h{h}"] = (mu, se)
        for (n, sub), (ML, N, C, B, sL) in zip([l for l in s.lab if l[0] in ("LoCuSS", "CCCP", "CLASH", "XXL")], s.PT): L = math.log10(ML.sum() / (N + (B @ lam) * C).sum()); S.append(L / sL); s.lev[f"{n} {sub}"] = (L, sL)
        i = 0
        for h in HS:
            for n in ("SPT", "eFEDS 2e+14", "eFEDS 5e+13"):
                q = s.S5[i]; i += 1; l = q[3] @ lam
                if n == "SPT": L, e = math.log10(q[1].sum() / interp_rows(q[2], l).sum()), q[4]
                else: L, e = float(np.interp(l[0], LG, q[1])), float(np.interp(l[0], LG, q[2]))
                S.append(L / e); s.lev[f"{n} h{h}"] = (L, e)
        x = s.x0 - float(s.xW @ np.log10(np.maximum(1 + 0.85 * (lam - 1), 1e-3))); S.append(x / 0.025); s.lev["X-COP"] = (x, 0.025); return np.array(S)
    def score(s, lam): return s.raw(lam) + s.off
def minimax(m, cls="A", drop=(), nodes=None, starts=4, seed=3):
    """sequential linear programme for min over lambda of max |score|; class A lambda >= 0, B >= 1, C >= 1 and never rising"""
    use = ~np.isin(m.samp, list(drop)); G = np.eye(NK) if nodes is None else np.array([np.interp(NODES, nodes, np.eye(len(nodes))[k]) for k in range(len(nodes))]).T; nk = G.shape[1]; lo = 0.0 if cls == "A" else 1.0; best = (9e9, None); rng = np.random.default_rng(seed)
    for st in range(starts):
        p = np.ones(nk) if st == 0 else np.sort(rng.uniform(lo, 2.5, nk))[::-1] if cls == "C" else rng.uniform(max(lo, 0.3), 2.5, nk); tr = 0.5; S = m.score(G @ p)[use]; t = np.abs(S).max()
        for it in range(60):
            Jm = np.array([(m.score(G @ (p + 1e-4 * np.eye(nk)[k]))[use] - S) / 1e-4 for k in range(nk)]).T; A = np.vstack([np.hstack([Jm, -np.ones((len(S), 1))]), np.hstack([-Jm, -np.ones((len(S), 1))])]); b = np.r_[-S, S]
            if cls == "C": D = np.zeros((nk - 1, nk + 1)); D[np.arange(nk - 1), np.arange(nk - 1)] = -1; D[np.arange(nk - 1), np.arange(1, nk)] = 1; A = np.vstack([A, D]); b = np.r_[b, p[:-1] - p[1:]]
            r = linprog(np.r_[np.zeros(nk), 1.0], A_ub=A, b_ub=b, bounds=[(max(lo - p[k], -tr), min(tr, 5 - p[k])) for k in range(nk)] + [(0, None)], method="highs")
            if r.status != 0: tr *= 0.5; continue
            q = p + r.x[:nk]; Sq = m.score(G @ q)[use]; tq = np.abs(Sq).max()
            if tq < t - 1e-6: p, S, t = q, Sq, tq; tr = min(tr * 1.5, 1.0)
            else: tr *= 0.4
            if tr < 1e-4: break
        if t < best[0]: best = (float(t), G @ p)
    return best
def show(m, lam):
    S = m.score(lam); o = {}
    for n in dict.fromkeys(m.samp): i = np.where(m.samp == n)[0]; j = i[np.argmax(np.abs(S[i]))]; o[n] = f"{S[j]:+.2f} ({m.lab[j][1]})" if n in ("KiDS", "HSC") else f"{S[j]:+.2f}"
    return "; ".join(f"{k} {v}" for k, v in o.items())
if __name__ == "__main__":
    M = Model(); one = np.ones(NK); P("CFF1: any rule 'cold share = function of the baryons', all cluster samples, measured stars; kappa = 1/2, 5.41 and L* FITTED; footings agree on this path"); ck = {}
    K1 = json.load(open(os.path.join(REPO, "closure_2026_12_21", "MIC1_measured_inputs_clusters", "cache_grade", "S1_G0.json"))); HM = json.load(open(os.path.join(REPO, "closure_2026_12_21", "MIC1_measured_inputs_clusters", "mic1_hsc.json"))); SB = json.load(open(os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_results.json")))
    dk = max(abs(M.b["cells"][f][HH[h]][k]["Z"] - K1["cells"][f][HH[h]][k]["Z"]) for f in ("canonical", "alt") for h in HS for k in M.keys); M.raw(one); L = M.lev; dh = max(abs(L[f"HSC {a} h{h}"][0] - HM[f"S1_G0|canonical|{h}"][b]["v"]) for a, b in (("out", "out"), ("anc", "anc"), ("A", "shape")) for h in HS)
    dp = max([abs(L[f"{n} level h{h}"][0] - SB["cag2"][k]["cells"][f"canonical|{h}"]["L"]) for k, n in (("S1", "LoCuSS"), ("S2", "CCCP"), ("S3", "CLASH"), ("S4", "XXL")) for h in HS] + [abs(L[f"SPT h{h}"][0] - SB["cag5"]["SPT"]["cells"][f"canonical|{h}"]["L"]) for h in HS]); de = max(abs(L[f"eFEDS {k} h{h}"][0] - SB["cag5"][f"E1|{k}|0.35"]["cells"][f"primary|{h}"]["L"]) for k in ("2e+14", "5e+13") for h in HS); dx = abs(M.x0 - SB["record"]["REC"]["primary"]["xcop"]["canonical"]["mean"])
    KA1 = dk <= .02 and dh <= .0005 and dp <= .001 and de <= .002 and dx <= .003; P(f"KA1 lambda = 1 against the stored grades: KiDS {dk:.4f} in Z, HSC {dh:.5f}, pointed {dp:.5f}, eFEDS {de:.5f}, X-COP {dx:.4f} dex: {'PASS' if KA1 else 'FAIL'}")
    af = max(abs(M.b["cells"]["alt"][HH[h]][k]["Z"] - M.b["cells"]["canonical"][HH[h]][k]["Z"]) for h in HS for k in M.keys); P(f"footings: largest alt minus canonical {af:.3f} in Z")
    lp = np.interp(NODES, [12.2, 14.0], [2.0, 1.0]); m2 = Model(); m2.off = -m2.raw(lp); tp, l_ = minimax(m2); P(f"KP planted function: t* {tp:.3f}: {'PASS' if tp <= .1 else 'FAIL'}"); o0 = m2.off.copy()
    for i, (n, _) in enumerate(m2.lab):
        if n == "XXL": m2.off[i] += 0.5 / m2.PT[[q[0] for q in m2.lab if q[0] in ("LoCuSS", "CCCP", "CLASH", "XXL")].index("XXL")][4]
    tm, _ = minimax(m2); P(f"MUTATE (XXL shifted 0.5 dex in the plant): t* {tm:.2f}: {'BITES' if tm > 2 else 'DOES NOT BITE'}")
    P(f"\nRecord (lambda = 1): largest score {np.abs(M.score(one)).max():.2f}: {show(M, one)}"); SOL = {}
    P("nodes " + " ".join(f"{x:6.1f}" for x in NODES))
    for c, d in (("A", "any function, lambda >= 0"), ("B", "only adds, lambda >= 1"), ("C", "only adds, never rises with mass")):
        t, l = minimax(M, c); SOL[c] = (t, l); P(f"\nClass {c} ({d}): t* = {t:.2f}"); P("  lam " + " ".join(f"{x:6.2f}" for x in l)); P("  worst per sample: " + show(M, l))
    W = "A FUNCTION EXISTS" if SOL["A"][0] <= 2 else "NO FUNCTION OF THE BARYONS PASSES"; names = list(dict.fromkeys(M.samp)); LO = {}
    from itertools import combinations
    for c in ("A", "C"):
        P(f"\nClass {c}, samples left out: " + "; ".join(f"without {n} {minimax(M, c, (n,), starts=2)[0]:.2f}" for n in names)); f = []
        for r in (1, 2, 3):
            f = [s for s in combinations(names, r) if minimax(M, c, s, starts=1)[0] <= 2]
            if f: break
        LO[c] = f; P(f"  smallest sets whose removal leaves a passing function: {[' + '.join(s) for s in f] or 'none up to three'}")
    json.dump([dict(tag=f"L_sol{c}", lam=list(map(float, SOL[c][1]))) for c in ("A", "C")], open(os.path.join(HERE, "jobs_check.json"), "w")); json.dump(dict(KA1=bool(KA1), KP=tp, MUT=tm, word=W, sol={c: [t, list(l)] for c, (t, l) in SOL.items()}, leave={c: [list(s) for s in v] for c, v in LO.items()}), open(os.path.join(HERE, "cff1.json"), "w"), indent=1); P(f"\nWORD (before KA2 and the sweeps): {W}"); open(os.path.join(HERE, "cff1.out"), "w").write("\n".join(OUT) + "\n")
