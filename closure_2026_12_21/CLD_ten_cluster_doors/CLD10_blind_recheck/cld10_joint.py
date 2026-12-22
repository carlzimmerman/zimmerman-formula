#!/usr/bin/env python3
"""CLD10 joint test (PLAN.md): shared offsets fitted with priors, KiDS in linear shear, the rest in dex; chi-square, p, constant share, second and third routes, mutation, power.
    python3 -I cld10_joint.py first      -> joint_first.json, joint_first.out     (imported by cld10_after.py)"""
import os, sys, json, math, datetime; HERE = os.path.dirname(os.path.abspath(__file__)); import numpy as np, warnings; warnings.filterwarnings("ignore")
from scipy.stats import chi2, norm
A = json.load(open(os.path.join(HERE, "rows_shear.json"))); T = json.load(open(os.path.join(HERE, "rows_aper.json"))); AP = ["eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"]
ROWS = A["rows"] + AP; IX = {n: i for i, n in enumerate(ROWS)}; K = np.array([n.startswith("KiDS") for n in ROWS]); L10 = math.log(10); n0 = len(ROWS)
RG = np.array(A["resp"]["gas"] + [T[n]["resp"]["gas"] for n in AP]); RS = np.array(A["resp"]["star"] + [T[n]["resp"]["star"] for n in AP]); RC = np.array(A["resp"]["rec"] + [T[n]["resp"]["rec"] for n in AP])
P24 = np.array(A["resp"]["p24"] + [T[n]["resp"]["p24"] or 0.0 for n in AP])
DEF = dict(sK=.055, sH=.055, xxl=1.4, own=dict(LoCuSS=.017, CCCP=.030, CLASH=.034, SPT=.031), hyd=(.026, .041), gas=.020, low=(.035, .035, .048, .033), star=.10, outsk=1.0, extra=(.024, .018, .6), shared=.72, dep=.024, half=1.0)
def rows(h, model="B"):
    """data over model: KiDS as a ratio, the others in dex; own covariance (KiDS block in ratio units)"""
    R = A["R"][str(h)]; lc = model == "L"; v = np.zeros(n0); C = np.zeros((n0, n0)); v[:2] = [a[0] for a in R["hsc"]] if not lc else R["hsc_lcdm"]; C[0, 0], C[1, 1] = R["hsc"][0][1] ** 2, R["hsc"][1][1] ** 2
    k = np.where(K)[0]; r = np.array(R["kids"]); rl = np.array(R["kids_lcdm"]); ck = np.array(R["kids_cov"]); f = rl / r if lc else np.ones(7); v[k] = r * f; C[np.ix_(k, k)] = ck * np.outer(f, f)
    for n in AP: i = IX[n]; v[i] = T[n][str(h)]["Lc" if lc else "L"]; C[i, i] = T[n][str(h)]["s"] ** 2
    return v, C
def setup(C, o, model="B"):
    """covariance additions, response matrix (rows x offsets, unit priors) and expected centres, in dex"""
    C = C.copy(); e0, e1, rho = o["extra"]; x = o["half"]; i, j = IX["HSC outer"], IX["HSC inner"]; C[i, i] += (x * e0) ** 2; C[j, j] += (x * e1) ** 2; C[i, j] = C[j, i] = rho * x * x * e0 * e1
    i, j = IX["eFEDS 2e14"], IX["eFEDS 5e13"]; C[i, j] = C[j, i] = .77 * math.sqrt(C[i, i] * C[j, j])
    for a, b, m in (("LoCuSS", "CCCP", 18), ("LoCuSS", "CLASH", 3), ("CCCP", "CLASH", 4)): i, j = IX[a], IX[b]; C[i, j] = C[j, i] = o["shared"] * m / math.sqrt(T[a]["n"] * T[b]["n"]) * math.sqrt(C[i, i] * C[j, j])
    col = []; cen = np.zeros(n0); names = []; is_ = lambda *p: np.array([any(n.startswith(q) for q in p) for n in ROWS], float)
    def add(n, c): col.append(np.asarray(c, float)); names.append(n)
    add("shear scale KiDS", o["sK"] * is_("KiDS")); s = o["sH"] * is_("HSC", "eFEDS"); s[IX["XXL"]] = o["sH"] * o["xxl"]; add("shear scale HSC", s); cen += o.get("cK", 0) * is_("KiDS"); c = o.get("cH", 0) * is_("HSC", "eFEDS"); c[IX["XXL"]] = o.get("cH", 0) * o["xxl"]; cen += c
    for n, w in o["own"].items(): add("own scale " + n, x * w * is_(n))
    add("hydrostatic", x * o["hyd"][1] * is_("X-COP")); cen -= o["hyd"][0] * is_("X-COP"); add("pointed gas", -RG * x * o["gas"])
    pa, pb, d, sd = o["low"]; Pm = np.array([[1 / pa ** 2 + 1 / sd ** 2, -1 / sd ** 2], [-1 / sd ** 2, 1 / pb ** 2 + 1 / sd ** 2]]); V = np.linalg.inv(Pm); m = V @ np.array([d / sd ** 2, -d / sd ** 2])     # (eRASS1 / true, eFEDS / true)
    if "lowfix" in o: m = np.array(o["lowfix"][0]); V = np.diag(np.array(o["lowfix"][1]) ** 2)
    G = np.stack([RG * is_("KiDS", "HSC"), RG * is_("eFEDS")], 1); cen += G @ (m + np.array([.005 * o.get("gs4", 1), 0])); Lc = np.linalg.cholesky(V); [add("eRASS1 / eFEDS gas " + str(q), x * (G @ Lc)[:, q]) for q in (0, 1)]
    add("stars", -RS * x * o["star"]); cen += -RS * o.get("cstar", 0) ; add("gas beyond R500", RC * o["outsk"] * x); cen += o.get("coutsk", 0) * RC
    if model == "L": add("baryons kept", -RG * o["dep"] * x)
    return C, np.stack(col, 1), cen, names
def fit(V, C, Jm, cen, free=False, lin=True, use=None, it=6):
    """V: (sims, rows). Gauss-Newton on offsets with unit priors; returns chi-square, common offset [dex], its error"""
    V = np.atleast_2d(V); use = np.ones(n0, bool) if use is None else use; kk = K[use] & lin; V = V[:, use]; C = C[np.ix_(use, use)]; Jm = Jm[use]; cen = cen[use]
    if not lin: s = np.where(K[use], 1.0, 0.0); W0 = None
    Li = np.linalg.inv(np.linalg.cholesky(C)); J = np.c_[Jm, np.ones(len(cen))] if free else Jm; pr = np.r_[np.ones(Jm.shape[1]), 0.0] if free else np.ones(Jm.shape[1]); th = np.zeros((len(V), J.shape[1]))
    for _ in range(it):
        e = cen + th @ J.T; f = np.where(kk, 10 ** e, e); g = np.where(kk, f * L10, 1.0); r = V - f; D = Li @ (g[:, :, None] * J[None]) if len(V) < 5 else np.einsum("ab,sbk->sak", Li, g[:, :, None] * J[None]); w = r @ Li.T
        H = np.einsum("sak,sal->skl", D, D) + np.diag(pr); b = np.einsum("sak,sa->sk", D, w) - pr * th; th = th + np.linalg.solve(H, b[:, :, None])[:, :, 0]
    e = cen + th @ J.T; r = (V - np.where(kk, 10 ** e, e)) @ Li.T; q = (r ** 2).sum(1) + (pr * th ** 2).sum(1)
    return q, (th[:, -1] if free else None), (np.sqrt(np.linalg.inv(H)[:, -1, -1]) if free else None), th
def log_rows(v, C):
    v = v.copy(); C = C.copy(); d = np.where(K, 1 / (np.where(K, v, 1) * L10), 1.0); C = C * np.outer(d, d); v[K] = np.log10(v[K]); return v, C
def cov_chi2(v, C, Jm, cen):  # second route: r^T C^-1 r in dex
    lv, lC = v, C; r = lv - cen; return float(r @ np.linalg.solve(lC + Jm @ Jm.T, r))
def simulate(C, Jm, cen, n=20000, seed=1, lin=True, **kw):
    g = np.random.default_rng(seed); e = cen + g.standard_normal((n, Jm.shape[1])) @ Jm.T; V = np.where(K & lin, 10 ** e, e) + g.standard_normal((n, n0)) @ np.linalg.cholesky(C).T; return fit(V, C, Jm, cen, lin=lin, **kw)[0]
def run(h, model="B", o=None, sims=0, shift=None, use=None):
    o = dict(DEF, **(o or {})); v, C = rows(h, model); lv, lC0 = log_rows(v, C)
    if shift is not None: v = np.where(K, v * 10 ** shift, v + shift); lv = lv + shift
    C, Jm, cen, nm = setup(C, o, model); lC = setup(lC0, o, model)[0]; use = np.ones(n0, bool) if use is None else use; q = float(fit(v, C, Jm, cen, use=use)[0][0]); qf, mu, smu, _ = fit(v, C, Jm, cen, free=True, use=use); d = int(use.sum()); out = dict(chi2=q, p=float(chi2.sf(q, d)), n=d, chi2_free=float(qf[0]), mu=float(mu[0]), smu=float(smu[0]))
    if use.all(): out["chi2_log"] = float(fit(lv, lC, Jm, cen, lin=False)[0][0]); out["chi2_cov"] = cov_chi2(lv, lC, Jm, cen)
    if sims: s = simulate(C, Jm, cen, sims, use=use); out["p_sim"] = float((s >= q).mean()); out["p_flat"] = float((chi2.sf(s, d) < .05).mean())
    return out
word = lambda p: "CONSISTENT" if p >= .05 else "TENSION" if p >= .0027 else "INCONSISTENT"
if __name__ == "__main__" and sys.argv[1] == "first":
    OUT = []; RES = dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat())
    def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
    P("CLD10 first joint number", RES["time"], "(JCF1, LSC1, MIC1, CFF1 and cld_joint.py not opened)")
    for h in (.672, .686):
        v, C = rows(h); lv, lC = log_rows(v, C); l2, _ = log_rows(*rows(h, "L")); P(f"h {h} rows, form B / standard cosmology, own error, score on own error:"); [P(f"   {n:14s} {lv[i]:+.3f} / {l2[i]:+.3f} +- {math.sqrt(lC[i, i]):.3f}  {(v[i] - 1) / math.sqrt(C[i, i]) if K[i] else v[i] / math.sqrt(C[i, i]):+.1f}") for i, n in enumerate(ROWS)] if h < .68 else None
        for m, t in (("B", "form B"), ("L", "standard cosmology")):
            r = run(h, m, sims=20000); RES[f"{m}|{h}"] = r; P(f"h {h} {t:19s} chi2 {r['chi2']:.2f} for 17, p {r['p']:.3f} (simulated {r['p_sim']:.3f}; known answer: p < 0.05 in {100 * r['p_flat']:.1f} % of mocks) {word(r['p'])}; second route {r['chi2_cov']:.2f}, KiDS in dex {r['chi2_log']:.2f}; common offset {r['mu']:+.3f} +- {r['smu']:.3f} dex, chi2 {r['chi2_free']:.2f}")
    s = np.array([-.10 if n in ("LoCuSS", "CCCP", "CLASH", "SPT") else 0 for n in ROWS]); RES["mutate"] = run(.672, shift=s); P(f"mutation, four pointed rows -0.10: chi2 {RES['mutate']['chi2']:.1f}, p {RES['mutate']['p']:.1e} {word(RES['mutate']['p'])}")
    for f, t in ((1.25, "+25 %"), (.75, "-25 %"), (0, "none")): q = run(.672, shift=np.full(n0, -math.log10((1 + f * 5.2715) / 6.2715))); RES["power" + t] = q; P(f"power, cold share {t}: chi2 {q['chi2']:.1f} (rise {q['chi2'] - RES['B|0.672']['chi2']:+.1f})")
    for h in (.672, .686): r = RES[f"B|{h}"]; f = lambda m: (10 ** m * 6.2715 - 1) / 5.2715; P(f"h {h} cold share asked for, in units of 5.2715: {f(r['mu']):.2f} (-{f(r['mu']) - f(r['mu'] - r['smu']):.2f} +{f(r['mu'] + r['smu']) - f(r['mu']):.2f})")
    json.dump(RES, open(os.path.join(HERE, "joint_first.json"), "w"), indent=1); open(os.path.join(HERE, "joint_first.out"), "w").write("\n".join(OUT) + "\n")
