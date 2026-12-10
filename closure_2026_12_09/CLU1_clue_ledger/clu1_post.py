"""CLU1 post hoc (information only, written after the run of record was read; not among the 34 frozen tests).
P1 K2 diagnosis: which tests survive Holm under the within-family shuffle, and the rate under a global shuffle.
P2 within-family Q1c: residuals and features demeaned per family, then the same partial Spearman (| F1, F4).
P3 F8 is circular as frozen (t_dyn uses g_obs, which holds the residual): F8' with g_pred = g_bar nu(y) instead.
P4 lensing sensitivity: Q1a with RAW11's raw rows in place of FBR1's graded rows.
Reads clu1_master.csv and clu1_sparc_g10a.csv only.  Adopts nothing.  usage: python3 clu1_post.py"""
import os, csv, math, json
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; C = 2.99792458e8; H0 = 5.79 * A0["canonical"] / C; KPC = 3.0857e19
GAL = ("SPARC-R5", "HUD", "AGC114905", "FRIDA", "COMA", "TDG", "MCQ", "G10d")
def f(x):
    try: return float(x)
    except Exception: return float("nan")
M = list(csv.DictReader(open(os.path.join(HERE, "clu1_master.csv"))))
S = list(csv.DictReader(open(os.path.join(HERE, "clu1_sparc_g10a.csv"))))
NUM = ["res", "err", "youth", "F1_logy", "F2_fg", "F3_logSigs", "F4_logMb", "F5_logMs", "F6_logR", "F7_logR_rh", "F8_logH0tdyn", "F9_inc", "F10_D"]
for r in M:
    for k in NUM: r[k] = f(r[k])
for r in S:
    for k in r:
        if k not in ("foot", "name"): r[k] = f(r[k])
def nuB(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
for r in M:   # P3: F8' from the prediction
    y = 10 ** r["F1_logy"]; gp = y * A0[r["foot"]] * nuB(y); R = 10 ** r["F6_logR"] * KPC
    r["F8p_logH0tdyn_pred"] = math.log10(H0 * R / math.sqrt(gp * R))

def pspear(x, y, Z):
    x = np.asarray(x, float); y = np.asarray(y, float); Z = np.asarray(Z, float).reshape(len(x), -1)
    m = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), 1); x, y, Z = x[m], y[m], Z[m]; n = len(x)
    if n < 6: return n, float("nan"), float("nan")
    rx, ry = stats.rankdata(x), stats.rankdata(y); RZ = np.column_stack([np.ones(n)] + [stats.rankdata(z) for z in Z.T])
    ex = rx - RZ @ np.linalg.lstsq(RZ, rx, rcond=None)[0]; ey = ry - RZ @ np.linalg.lstsq(RZ, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1]); dof = n - 2 - Z.shape[1]; t = r * math.sqrt(dof / (1 - r * r))
    return n, r, float(2 * stats.t.sf(abs(t), dof))

OUT = {}; LINES = []
def P(s): print(s, flush=True); LINES.append(s)
QC = ["F2_fg", "F3_logSigs", "F6_logR", "F7_logR_rh", "F8_logH0tdyn", "F8p_logH0tdyn_pred", "F9_inc"]
for foot in ("canonical", "alt"):
    P(f"\n===== {foot}")
    G = [r for r in M if r["foot"] == foot and r["family"] in GAL]
    # P2 within-family: demean residual and every feature per family (families with >= 5 objects)
    fams = {}
    for r in G: fams.setdefault(r["family"], []).append(r)
    W = []
    for k, rs in fams.items():
        if len(rs) < 5: continue
        mu = {c: np.nanmean([q[c] for q in rs]) if np.isfinite([q[c] for q in rs]).any() else float("nan") for c in ["res", "F1_logy", "F4_logMb"] + QC}
        for q in rs: W.append({c: q[c] - mu[c] for c in mu})
    P(f"P2 within-family (demeaned, {len(W)} objects in {sum(len(v) >= 5 for v in fams.values())} families), partial | F1, F4:")
    for c in QC:
        n, rho, p = pspear([w[c] for w in W], [w["res"] for w in W], [[w["F1_logy"], w["F4_logMb"]] for w in W])
        P(f"   {c:22s} n {n:4d} rho {rho:+.3f} p {p:.2e}"); OUT[f"{foot}|P2|{c}"] = [n, rho, p]
    P("P3 pooled (as frozen Q1c) with F8' from the prediction:")
    n, rho, p = pspear([r["F8p_logH0tdyn_pred"] for r in G], [r["res"] for r in G], [[r["F1_logy"], r["F4_logMb"]] for r in G])
    P(f"   F8' pooled n {n} rho {rho:+.3f} p {p:.2e}"); OUT[f"{foot}|P3"] = [n, rho, p]
    # P1: shuffle diagnosis
    rng = np.random.default_rng(20261211); NS = 200
    for mode in ("within-family", "global"):
        hit = {c: 0 for c in QC}
        for s in range(NS):
            rows = [dict(r) for r in G]
            groups = [[i for i, r in enumerate(rows) if r["family"] == k] for k in fams] if mode == "within-family" else [list(range(len(rows)))]
            for idx in groups:
                perm = rng.permutation(idx)
                for c in ["F1_logy", "F4_logMb"] + QC:
                    vals = [G[j][c] for j in perm]
                    for i, v in zip(idx, vals): rows[i][c] = v
            for c in QC:
                n, rho, p = pspear([r[c] for r in rows], [r["res"] for r in rows], [[r["F1_logy"], r["F4_logMb"]] for r in rows])
                if p == p and p <= 0.05 / 34: hit[c] += 1
        P(f"P1 {mode} shuffle, Q1c-style tests reaching p <= 0.05/34: " + ", ".join(f"{c} {hit[c]}/{NS}" for c in QC))
        OUT[f"{foot}|P1|{mode}"] = hit
    # within-family Q2 tests under shuffle (SPARC-G10a, HUD) are single-family: report their null rate
    Ss = [r for r in S if r["foot"] == foot]; H = [r for r in G if r["family"] == "HUD"]; hq = 0
    for s in range(NS):
        pp = rng.permutation(len(Ss)); ph = rng.permutation(len(H)); any_ = False
        for var in ("grader", "fixed"):
            for c in ["F2_fg", "F3_logSigs", "F4_logMb", "F6_logR", "F9_inc", "F10_D"]:
                n, rho, p = pspear([Ss[j][c] for j in pp], [r["res_" + var] for r in Ss], [[Ss[j]["F1_logy_" + var]] for j in pp])
                any_ |= (p == p and p <= 0.05 / 34)
        for c in ["F2_fg", "F3_logSigs", "F4_logMb", "F6_logR", "F9_inc", "F10_D"]:
            n, rho, p = pspear([H[j][c] for j in ph], [r["res"] for r in H], [[H[j]["F1_logy"]] for j in ph])
            any_ |= (p == p and p <= 0.05 / 34)
        hq += any_
    P(f"P1 Q2 tests alone (single-family), shuffle rate with any p <= 0.05/34: {hq}/{NS}"); OUT[f"{foot}|P1|Q2"] = hq
    # P4: lensing sensitivity
    fam = {}
    for r in M:
        if r["foot"] != foot: continue
        k = r["family"]
        if k == "G11a-FBR1": continue
        if k == "G11a-RAW11" and not r["name"].startswith("1.3"): k = "G11a"
        elif k == "G11a-RAW11": continue
        if k in GAL or k in ("G11a", "G13a", "WB-RAW2", "GC-Pal4", "GC-NGC2419"): fam.setdefault(k, []).append(r)
    pts = [(np.median([q["res"] for q in v]), np.nanmedian([q["F2_fg"] for q in v]), np.nanmedian([q["youth"] for q in v])) for v in fam.values()]
    a = stats.spearmanr([p[1] for p in pts], [p[0] for p in pts]); b = stats.spearmanr([p[2] for p in pts], [p[0] for p in pts])
    P(f"P4 Q1a with RAW11 lensing: fg rho {a[0]:+.3f} p {a[1]:.3f}; youth rho {b[0]:+.3f} p {b[1]:.3f}")
    OUT[f"{foot}|P4"] = [a[0], a[1], b[0], b[1]]
json.dump(dict(out=OUT, log=LINES), open(os.path.join(HERE, "clu1_post.json"), "w"), indent=1, default=float)
