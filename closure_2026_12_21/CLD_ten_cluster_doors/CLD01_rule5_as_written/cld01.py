#!/usr/bin/env python3
"""CLD01 (PLAN.md, FROZEN_CRITERIA.md): rule 5 as written. The cold share is 5.41 x the baryons that FELL IN, lambda >= 1 times what the cluster path uses. T1 floor, T2 shape, T3 budget, T4 new content.
    python3 -I cld01.py   -> cld01.out, cld01.json     (cache/ from cld01_profiles.py and cld01_data.py first)
Reads JCF1's rows through ../cld_joint.py and other lanes' stored tables; writes here only. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import csv, json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import lsq_linear, nnls
from scipy.stats import binom, chi2, norm
HERE = os.path.dirname(os.path.abspath(__file__)); UPD = os.path.dirname(HERE); D21 = os.path.dirname(UPD); REPO = os.path.dirname(D21); UP = os.path.join(REPO, "closure_2026_11_19"); sys.path.insert(0, UPD); import cld_joint as J
OUT, RES, LN, XN, HS = [], {}, math.log(10), 5.271456179571295, (0.672, 0.686); CELLS = [(f, h) for f in ("canonical", "alt") for h in HS]; NAME, N = J.NAME, J.N; L = lambda *p: json.load(open(os.path.join(*p)))
def P(s=""): print(s, flush=True); OUT.append(s)
dl = lambda lam: math.log10((1 + XN * lam) / (1 + XN)); inv = lambda d: (10 ** d * (1 + XN) - 1) / XN
P("CLD01: rule 5 as written (5.41 x the baryons that fell in). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; moves no gate word\n")
# ================================================================ T1 floor
SAMP = [("KiDS", range(7)), ("HSC", (7, 8)), ("eFEDS", (9, 10)), ("XXL", (11,)), ("LoCuSS", (12,)), ("CCCP", (13,)), ("CLASH", (14,)), ("SPT", (15,)), ("X-COP", (16,))]; D17 = np.eye(N); D9 = np.array([[1.0 if i in s else 0.0 for _, s in SAMP] for i in range(N)]); PT = [12, 13, 14, 15]
def cell(model, h, foot="canonical", m="M1", frame="own", floor=True, **kw):
    """JCF1's rows with every error; for standard cosmology the halo is moved to the closed box (0.157 in place of 0.90 x 0.157) and the depletion error is dropped"""
    if model == "formb": r, S, q, st = J.rows(foot, h, m); T = J.terms(q, st, **kw)
    else:
        r, S, T, u = J.rival(h, frame); T = J.terms(np.zeros(N), T[10][1], resp=T[7][1], dep=None if floor else u, **kw)
        if floor: r, S = J.put(r, S, {n: [float(u[i] * math.log10(0.90)), 0.0] for i, n in enumerate(NAME)}, h)
    x, n, p, rt, C = J.evaluate(r, S, T); return dict(r=r, S=S, rt=rt, C=C, x=x, p=p, z=rt / np.sqrt(np.diag(C)))
Z0 = np.random.default_rng(20261221).standard_normal((20000, N)); Z1 = np.random.default_rng(5).standard_normal((20000, N))
def proj(A, B, tol=1e-10):
    """min over mu >= 0 of |B - A mu|^2 for every column of B at once (cyclic coordinate descent on the normal equations); returns distances and mu"""
    G = A.T @ A; g = A.T @ B; mu = np.zeros_like(g); d = np.diag(G)
    for it in range(4000):
        big = 0.0
        for j in range(len(d)): new = np.maximum(0.0, mu[j] + (g[j] - G[j] @ mu) / d[j]); big = max(big, float(np.abs(new - mu[j]).max() * math.sqrt(d[j]))); mu[j] = new
        if big < tol: break
    return ((B - A @ mu) ** 2).sum(0), mu
def cone(rt, C, D, sims=True):
    """squared distance of the rows from 'nothing below the floor', its p at the floor, and two second routes"""
    Li = np.linalg.inv(np.linalg.cholesky(C)); A = Li @ D; b = Li @ rt; d2 = nnls(A, b)[1] ** 2
    if not sims: return d2
    s0, _ = proj(A, Z0.T, 1e-6); q = lsq_linear(A, b, bounds=(0, np.inf), method="bvls", tol=1e-12); d2b = 2 * q.cost
    k = np.bincount((proj(A, Z1[:8000].T, 1e-6)[1] > 1e-5).sum(0), minlength=D.shape[1] + 1) / 8000; pm = sum(w * (chi2.sf(d2, N - j) if N > j else float(d2 <= 0)) for j, w in enumerate(k)); return dict(d2=d2, p=float((s0 >= d2).mean()), crit=float(np.quantile(s0, .95)), d2_second=float(d2b), p_second=float(pm), nnls_check=float(np.abs(s0[:200] - [nnls(A, z)[1] ** 2 for z in Z0[:200]]).max()))
P("T1 FLOOR. Gas can leave a cluster, its cold share cannot, so no row may lie below the 'holds' prediction (data / prediction >= 1)")
ka = [J.joint([], m, h=h)["chi2"] for m in ("formb", "lcdm") for h in HS]; okA = max(abs(a - b) for a, b in zip(ka, (22.30, 20.42, 28.15, 26.10))) <= .01; P(f"KA1 the shared tool unchanged: {' / '.join(f'{v:.2f}' for v in ka)}: {'PASS' if okA else 'FAIL'}")
ka1b = max(abs(cell("formb", h)["x"] - ka[i]) for i, h in enumerate(HS)); ka1c = max(abs(cell("lcdm", h, floor=False)["x"] - ka[2 + i]) for i, h in enumerate(HS)); P(f"KA1 rebuilt covariance gives the same chi-square to {max(ka1b, ka1c):.1e}"); T1 = {}
def t1(model, foot, h, sims=True, **kw): c = cell(model, h, foot, **kw); o = {k: cone(c["rt"], c["C"], D) for k, D in (("rows", D17), ("samples", D9))}; return dict(min=float(c["z"].min()), argmin=NAME[int(c["z"].argmin())], **{f"{a}_{b}": v for a, w in o.items() for b, v in w.items()}, ok=bool(c["z"].min() >= -2 and min(o["rows"]["p"], o["samples"]["p"]) >= .05)), c
line = lambda o: f"lowest row {o['min']:+.2f} ({o['argmin']}); distance from the floor: 17 rows free upward {o['rows_d2']:.2f} (95 % line {o['rows_crit']:.1f}), p {o['rows_p']:.2f}; 9 samples free upward {o['samples_d2']:.2f} (line {o['samples_crit']:.1f}), p {o['samples_p']:.2f}: {'holds' if o['ok'] else 'BROKEN'}"
for f, h in CELLS: T1["formb", f, h], c = t1("formb", f, h); P(f"  form B {f}, h {h}: {line(T1['formb', f, h])}")
for h in HS: T1["lcdm", "own", h], c = t1("lcdm", "canonical", h); P(f"  standard cosmology, nothing lost (0.157), h {h}: {line(T1['lcdm', 'own', h])}")
o = T1["formb", "canonical", .672]; P("  second routes (bounded minimiser; mixture formula), form B, h 0.672: distance {:.4f} against {:.4f}, p {:.3f} against {:.3f}; samples p {:.3f} against {:.3f}; fast projection against nnls {:.0e}".format(o["rows_d2_second"], o["rows_d2"], o["rows_p_second"], o["rows_p"], o["samples_p_second"], o["samples_p"], max(o["rows_nnls_check"], o["samples_nnls_check"])))
SWP = {"KiDS right": dict(cen=(0, -.0835), tau=(.010, .029)), "HSC right": dict(cen=(.0835, 0), tau=(.029, .010)), "shear scales 0.030": dict(tau=(.03, .03)), "stars 0.20 dex": dict(sx=.20), "input errors halved": dict(half=.5, shalf=.5), "record's gas beyond R500": dict(m="base"), "no input errors at all [printed only]": dict(half=0., shalf=0.)}; T1S = {}
for lab, kw in SWP.items():
    kk = {a: b for a, b in kw.items()}; w = [t1("formb", "canonical", h, **kk)[0] for h in HS]; e = min(w, key=lambda q: min(q["rows_p"], q["samples_p"])); T1S[lab] = dict(min=min(q["min"] for q in w), p_rows=e["rows_p"], p_samples=e["samples_p"], ok=all(q["ok"] for q in w)); P(f"  sweep {lab:38s} lowest {T1S[lab]['min']:+.2f}, p {e['rows_p']:.2f} / {e['samples_p']:.2f}: {'holds' if T1S[lab]['ok'] else 'BROKEN'}")
c = cell("formb", .672); LC = np.linalg.cholesky(c["C"]); pw = {}
for lam in (.75, .85): pw[lam] = float((proj(np.linalg.inv(LC), np.linalg.inv(LC) @ np.full((N, 1), dl(lam)) + Z1[:4000].T, 1e-6)[0] >= o["rows_crit"]).mean())
P(f"  power: were the true cold share 25 % below the rule's (every row {dl(.75):+.3f} dex) the floor test would say so in {100 * pw[.75]:.0f} % of mocks; 15 % below: {100 * pw[.85]:.0f} %"); mu = []
for f, h in CELLS: c = cell("formb", h, f); r2 = c["rt"].copy(); r2[PT + [16]] -= .10; q = cone(r2, c["C"], D17); mu.append((float((r2 / np.sqrt(np.diag(c["C"]))).min()), q["p"]))
okM1 = all(a < -2 or b < .05 for a, b in mu); P(f"  MUTATE pointed rows (with X-COP) -0.10 dex: lowest {max(a for a, _ in mu):+.2f}, p {max(b for _, b in mu):.4f} at most: {'BITES' if okM1 else 'DOES NOT BITE'}")
P("  room above the floor in the massive pointed clusters (LoCuSS, CCCP, CLASH, SPT, X-COP together, every error):"); T1R = {}
for lab, model, kw in (("form B", "formb", {}), ("standard cosmology against its closed box", "lcdm", {})):
    for h in HS: c = cell(model, h, **kw); i = PT + [16]; Ci = np.linalg.inv(c["C"][np.ix_(i, i)]); s = 1 / math.sqrt(Ci.sum()); m = float(Ci.sum(0) @ c["rt"][i]) * s ** 2; hi = inv(m + 1.645 * s); T1R[model, h] = (m, s, inv(m), hi); P(f"    {lab}, h {h}: level {m:+.3f} +- {s:.3f} dex, lambda {inv(m):.2f}; at 95 % at most {hi:.2f}, so at most {100 * (1 - 1 / hi) if hi > 1 else 0:.0f} % of the baryons that fell in were lost")
# ---------------- T1c per object
P("  per object (printed; shared calibration errors not included): lensing mass against the floor of its own baryons")
CS = L(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json"); SP = L(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"); CT = os.path.join(D21, "CFF1_any_baryon_function", "tmp"); T1C = {}; rg = np.random.default_rng(17)
def obj(n, h):
    q = L(CT, f"t1_{'S5' if n == 'SPT' else n}_{h}.json"); i = q["lgrid"].index(1.0); t = q["SPT" if n == "SPT" else n]; ML, MB = np.array(t["ML"], float), np.array(t["T"][i], float)
    if n == "SPT": s = [SP["schrabback"][k]["T7" if "T7" in SP["schrabback"][k] else "T9"] for k in SP["matched"]]; return ML / 1e14 if ML.max() > 1e6 else ML, MB / (1e14 if ML.max() > 1e6 else 1), np.array([a["sM500"] for a in s]), np.full(len(ML), .05)
    C = [c for c in CS[dict(LoCuSS="S1", CCCP="S2", CLASH="S3", XXL="S4")[n]] if not c.get("dropped")]; assert len(C) == len(ML)
    if n in ("LoCuSS", "CCCP"): assert max(abs(c["M_lens"] - m) for c, m in zip(C, ML)) < 1e-6; e = np.array([c["e_lens"] for c in C])
    elif n == "CLASH": e = ML * np.array([c["e_M2500_U16"] / c["M2500_U16"] for c in C])
    else: e = np.array([m * c["e_M200c"] / c["M200c"] for c, m in zip(C, ML)])
    return ML, MB, e, np.array([c["e_gas"] / c.get("Mgas", c.get("Mgas2500")) for c in C])
for n in ("LoCuSS", "CCCP", "CLASH", "XXL", "SPT"):
    t = []
    for h in HS:
        for sc in (.08, .05, .11):
            ML, MB, e, g = obj(n, h); z = (ML - MB) / np.sqrt(e ** 2 + MB ** 2 * ((sc * LN) ** 2 + g ** 2)); S_ = float((np.minimum(z, 0) ** 2).sum()); sim = (np.minimum(rg.standard_normal((20000, len(z))), 0) ** 2).sum(1); nl = int((z < -2).sum()); T1C[n, h, sc] = dict(n=len(z), low=nl, zmin=float(z.min()), S=S_, p=float((sim >= S_).mean()), p_count=float(binom.sf(nl - 1, len(z), norm.cdf(-2))))
    a, b = T1C[n, .672, .08], T1C[n, .686, .08]; P(f"    {n:7s} {a['n']:2d} clusters: below -2: {a['low']} / {b['low']} (expected {a['n'] * norm.cdf(-2):.1f} if all sat on the floor); lowest {a['zmin']:+.1f}; p {a['p']:.2f} / {b['p']:.2f} (h 0.672 / 0.686); with 0.05 dex of projection scatter {T1C[n, .672, .05]['p']:.2f}, 0.11 dex {T1C[n, .672, .11]['p']:.2f}")
P("    X-COP (RB1, stored): baryons held / fallen in at R500 = 1.057 (1.046 to 1.072) on the forward-fitted hydrostatic mass, six of seven above 1; 0.959 on the NFW-fitted one: the floor is touched, inside a 10 % error of that mass")
RES["T1"] = dict(cells={"|".join(map(str, k)): v for k, v in T1.items()}, sweeps=T1S, power={str(k): v for k, v in pw.items()}, mutate=mu, room={"|".join(map(str, k)): v for k, v in T1R.items()}, objects={"|".join(map(str, k)): v for k, v in T1C.items()}); T1ok = all(v["ok"] for k, v in T1.items() if k[0] == "formb"); T1okL = all(v["ok"] for k, v in T1.items() if k[0] == "lcdm"); fragT1 = [k for k, v in T1S.items() if "printed" not in k and v["ok"] != T1ok]
# ================================================================ T2 shape
P("\nT2 SHAPE. One lambda >= 1 per cluster bin (layout 2: the halo of a cluster that once held lambda times the baryons); do all radii of the same clusters agree?")
CD = os.path.join(HERE, "cache"); DT = np.load(os.path.join(CD, "data.npz"), allow_pickle=True); LS = np.array([1.0, 1.25, 1.5, 2.0, 3.0, 4.5]); RNG = np.random.default_rng(20261221); BS = 3000; HB = ("H_z1", "H_z2", "H_z3")
PB = {(s, h): [np.load(os.path.join(CD, f"B_{s}_{h}_{l}.npz")) for l in LS] for s in ("kids", "hsc") for h in HS}; PS = {(s, h): np.load(os.path.join(CD, f"S_{s}_{h}.npz")) for s in ("kids", "hsc") for h in HS}; LG_ = np.log(PB["kids", .672][0]["RG"]); DLR = LG_[1] - LG_[0]
def at(Y, R):
    """log-log interpolation of each cluster's profile Y[n, grid] at radii R[n, m] (Mpc in the model's frame)"""
    x = (np.log(R) - LG_[0]) / DLR; i = np.clip(np.floor(x).astype(int), 0, len(LG_) - 2); f = x - i; y = np.log(np.maximum(Y, 1e-30)); n = np.arange(len(Y))[:, None]; return np.exp(y[n, i] * (1 - f) + y[n, i + 1] * f)
PB = {k: [{a: np.array(f[a]) for a in f.files} for f in v] for k, v in PB.items()}; PS = {k: {a: np.array(f[a]) for a in f.files} for k, f in PS.items()}
RG0 = np.exp(LG_); RIN = np.logspace(math.log10(.002), math.log10(.05), 24)[:-1]; RX = np.r_[RIN, RG0]; CP = np.cos(np.linspace(0, np.pi, 61)); WP = np.r_[.5, np.ones(59), .5] / 60
def smooth(ds, sg, dist):
    """the record's own centre offsets (X2's off_deg, one per KiDS cluster): ring average of the surface density about the stacked centre, then the shear profile again"""
    o, u = np.array(ds, float), np.array(sg, float)
    for n in np.where(dist > 1e-4)[0]:
        y = np.log(np.maximum(np.r_[np.full(len(RIN), ds[n, 0] + sg[n, 0]), sg[n]], 1e-30)); Rp = np.sqrt(np.maximum(RX[:, None] ** 2 + dist[n] ** 2 + 2 * RX[:, None] * dist[n] * CP, 1e-12)); v = np.exp(np.interp(np.log(Rp), np.log(RX), y)) @ WP; f = v * RX ** 2; M = .5 * v[0] * RX[0] ** 2 + np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(np.log(RX)))]; o[n], u[n] = (2 * M / RX ** 2 - v)[len(RIN):], v[len(RIN):]
    return o, u
XO = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X2_cluster_outskirts", "x2_replay_percluster.npz"), allow_pickle=True); lv_ = PB["kids", .672][0]["live"]; assert [str(a).replace("1eRASS ", "").strip() for a in XO["name"]] == [str(a) for a in DT["k_name"]]
zz = np.linspace(0, .7, 701); ez = 1 / np.sqrt(.3 * (1 + zz) ** 3 + .7); DAR = np.interp(DT["k_z"], zz, np.r_[0, np.cumsum(.5 * (ez[1:] + ez[:-1]) * np.diff(zz))] * 299792.458 / 70) / (1 + DT["k_z"]); OFFM = (np.radians(XO["off_deg"]) * DAR)[lv_]; PS0 = {h: {a: PS["kids", h][a].copy() for a in ("ds", "sg")} for h in HS}
if "--no-offsets" not in sys.argv:
    for h in HS:
        dq = OFFM * PB["kids", h][0]["q"]
        for f in PB["kids", h]: f["ds"], f["sg"] = smooth(f["ds"], f["sg"], dq); f["dsN"], f["sgN"] = smooth(f["dsN"], f["sgN"], dq)
        f = PS["kids", h]; a = [smooth(f["ds"][i], f["sg"][i], OFFM * f["q"]) for i in range(len(LS))]; f["ds"], f["sg"] = np.array([x[0] for x in a]), np.array([x[1] for x in a])
P(f"  KiDS model with the record's stored centre offset of each cluster (median {np.median(OFFM):.3f}, 90 % below {np.quantile(OFFM, .9):.2f} Mpc); HSC without, as in ESH1")
XL = np.load(os.path.join(D21, "LSC1_one_lensing_scale", "tmp", "set_LEG_bin", "x7_measure_percluster.npz"), allow_pickle=True); fz_ = np.interp(DT["k_z"], *(L(D21, "LSC1_one_lensing_scale", "lsc1_calib.json")[k] if k == "zl" else L(D21, "LSC1_one_lensing_scale", "lsc1_calib.json")["LEGACY"]["bin"] for k in ("zl", "bin"))); KDAT = {}
for i, h in enumerate(HS): E_ = XL["E"][:, i + 1]; W_ = np.where(E_ < 1e8, 1 / E_ ** 2, 0); B_ = XL["den"][:, i + 1].sum(0) / XL["den_r"][:, i + 1].sum(0); KDAT[h] = dict(nv=(W_ * B_ * (XL["D"][:, i + 1] - XL["leakP"][:, i, 0]))[lv_], W=W_[lv_], B=B_, E=(np.where(E_ < 1e8, E_, 0) * fz_[:, None])[lv_])      # the grader's stacks in the framework's own distances
KREF = dict(nv=DT["k_nv"][lv_], W=DT["k_W"][lv_], B=DT["k_B"], E=DT["k_E"][lv_])                    # the 0.7 frame, right for standard cosmology's own distances
KR = DT["k_r"].reshape(8, 9); EDG = DT["k_ed"]; KC = np.sqrt(EDG[1:] * EDG[:-1]); live = PB["kids", .672][0]["live"]; assert (PB["hsc", .672][0]["name"] == np.concatenate([DT[f"{b}_name"] for b in HB])).all() and (DT["k_name"][live] == PB["kids", .672][0]["name"]).all()
def frame(s):
    """reference-frame radii and mean inverse critical density per cluster"""
    if s == "kids": return np.tile(DT["k_r"], (len(live), 1)), DT["k_Lz"][live][:, None]
    return np.concatenate([np.tile(DT[f"{b}_R"], (len(DT[f"{b}_W"]), 1)) for b in HB]), np.concatenate([DT[f"{b}_Lz"] for b in HB])[:, None]
def shear(s, h, kind="B2", stretch=1.0, amp=None, node=0):
    """reduced shear per cluster at the data's radii: [lambda node, cluster, bin].  B2 / B1 = form B in layout 2 / 1; S = standard cosmology with neighbours, S1 without; stretch and amp act on the cold part only"""
    R, Lz = frame(s); o = []; f = PB[s, h] if kind[0] == "B" else PS[s, h]; q = (f[0]["q"] if kind[0] == "B" else f["q"])[:, None]; own = s == "kids" and kind[0] == "B"; Rm = R if own else q * R; nodes = range(len(LS)) if amp is None else [node]
    if kind[0] == "B": N0, N1 = at(f[0]["dsN"], Rm), at(f[0]["sgN"], Rm)
    if kind == "B1": C0, C1 = at(f[0]["ds"], Rm) - N0, at(f[0]["sg"], Rm) - N1
    for a in nodes:
        if kind == "B1": D, G = N0 + LS[a] * C0, N1 + LS[a] * C1
        elif kind == "B2" and stretch == 1.0 and amp is None: D, G = at(f[a]["ds"], Rm), at(f[a]["sg"], Rm)
        elif kind == "B2": D, G = N0 + amp * (at(f[a]["ds"], Rm / stretch) - at(f[a]["dsN"], Rm / stretch)), N1 + amp * (at(f[a]["sg"], Rm / stretch) - at(f[a]["sgN"], Rm / stretch))
        else: D, G = at(f["ds"][a], Rm) + (at(np.maximum(f["two"][a], 1e-30), Rm) if kind == "S" else 0), at(f["sg"][a], Rm)
        g = (1 if own else q) * D / np.maximum(1 - Lz * q * G, .05); o.append((g.reshape(len(g), 8, 9) * KR).sum(2) / KR.sum(1) if s == "kids" else g)
    return np.array(o)
nodes_x = np.log(LS)
def mlog(lm, x):
    """log model at ln lambda = x (array), log-log interpolation between the nodes, straight continuation outside them"""
    x = np.atleast_1d(x); j = np.clip(np.searchsorted(nodes_x, x) - 1, 0, len(LS) - 2); f = (x - nodes_x[j]) / (nodes_x[j + 1] - nodes_x[j]); return lm[j] * (1 - f)[:, None] + lm[j + 1] * f[:, None]
def groups(s, h, M, own=True, by="gas", boostw=False, lss=0.0, shape_only=False, lam_cov=None):
    """per cluster bin: stacked data d, stacked model per node m, covariance C (KiDS: resampled clusters, Hartlap in .hf; HSC: the paper's bars), bin centres R"""
    O = []
    if s == "kids":
        K_ = KDAT[h] if own else KREF; nv, W, B = K_["nv"], K_["W"], K_["B"]; Wm = W * B if boostw else W; key = DT["k_T3" if by == "gas" else "k_Tt"][live]; en = W * B * K_["E"]
        for t in range(3):
            w = key == t; n = int(w.sum()); sw = Wm[w].sum(0); d = nv[w].sum(0) / sw; m = np.array([(Wm[w] * a[w]).sum(0) / sw for a in M]); Cd = np.diag((en[w] ** 2).sum(0) / sw ** 2); g = dict(d=d, m=m, C=Cd, R=KC, n=n, hf=1.0, dof=0, lab=("light", "middle", "heavy")[t] if by == "gas" else ("cool", "mid", "hot")[t]); x0 = fit(g, KC > .46)["x"]
            if not shape_only: mi = np.exp(np.array([mlog(np.log(M[:, w][:, c]), x0)[0] for c in range(n)])); res = nv[w] - Wm[w] * mi; ib = RNG.integers(0, n, (BS, n)); rb = res[ib].sum(1) / Wm[w][ib].sum(1); g["C"] = np.cov(rb.T); g["shape"] = np.sqrt(np.diag(Cd) / np.diag(g["C"])); g["boot_n"] = n
            O.append(g)
    else:
        a0 = 0
        for b in HB:
            W, Lz, R, d, e = (DT[f"{b}_{k}"] for k in ("W", "Lz", "R", "d", "s")); n = len(W); m = (M[:, a0:a0 + n] * W[None, :, None]).sum(1) / W.sum(); a0 += n; C = np.diag(e ** 2)
            if lss: C = C + float((W ** 2 * (lss / Lz) ** 2).sum() / W.sum() ** 2) * np.exp(-np.abs(np.subtract.outer(np.log(R), np.log(R))) / .7)
            O.append(dict(d=d, m=m, C=C, R=R, n=n, hf=1.0, lab={"H_z1": "z 0.1-0.2", "H_z2": "z 0.2-0.4", "H_z3": "z > 0.4"}[b]))
    return O
def cinv(g, sel): C = g["C"][np.ix_(sel, sel)]; p = int(sel.sum()); return np.linalg.inv(C) * ((g["boot_n"] - p - 2) / (g["boot_n"] - 1) if "boot_n" in g else 1.0)
XF = np.linspace(0, math.log(6.0), 2400); XU = np.linspace(math.log(.3), math.log(6.0), 3600)
def fit(g, sel, free=False, d=None):
    x = XU if free else XF; M = np.exp(mlog(np.log(g["m"][:, sel]), x)); r = (g["d"] if d is None else d)[sel] - M; c = np.einsum("ij,jk,ik->i", r, cinv(g, sel), r); c = np.where(np.isfinite(c), c, np.inf); i = int(c.argmin()); ok = x[c <= c[i] + 1]; k = float(np.mean(np.log(M[min(i + 40, len(x) - 1)] / M[i])) / (x[min(i + 40, len(x) - 1)] - x[i])) if i < len(x) - 41 else float("nan"); return dict(x=float(x[i]), lam=math.exp(x[i]), lo=math.exp(ok[0]), hi=math.exp(ok[-1]), c2=float(c[i]), n=int(sel.sum()), slope=k)
def rng_sel(s, g, full): return g["R"] > ((.15 if s == "kids" else .20) if full else .46)
def shape_test(s, G, full, free=False): F_ = [fit(g, rng_sel(s, g, full), free) for g in G]; c = sum(f["c2"] for f in F_); nd = sum(f["n"] for f in F_) - len(F_); return dict(c2=c, dof=nd, p=float(chi2.sf(c, nd)), lam=[[f["lam"], f["lo"], f["hi"]] for f in F_], slope=[f["slope"] for f in F_], each=[f["c2"] for f in F_])
def bands(G, s):
    """second route: lambda from 0.46-1.42 Mpc and from 1.42-3 Mpc of the same clusters, both free, joint covariance"""
    from scipy.optimize import least_squares
    o = []
    for g in G:
        sel = g["R"] > .46; Lc = np.linalg.cholesky(cinv(g, sel)).T; out = g["R"][sel] > 1.42; lm = np.log(g["m"][:, sel]); f = lambda p: Lc @ (g["d"][sel] - np.where(out, np.exp(mlog(lm, p[1])[0]), np.exp(mlog(lm, p[0])[0]))); q = least_squares(f, [.3, .3]); V = np.linalg.inv(q.jac.T @ q.jac); o.append((q.x[0], q.x[1], q.x[1] - q.x[0], math.sqrt(V[0, 0] + V[1, 1] - 2 * V[0, 1]), math.sqrt(V[0, 0]), math.sqrt(V[1, 1])))
    o = np.array(o); w = 1 / o[:, 3] ** 2; return o, float((w * o[:, 2]).sum() / w.sum()), float(1 / math.sqrt(w.sum()))
SH = {(s, h, k): shear(s, h, k) for s in ("kids", "hsc") for h in HS for k in ("B2", "B1", "S", "S1")}
# ---------------- checks
cel = L(D21, "LSC1_one_lensing_scale", "cache", "LEG_bin_G0.json")["cells"]["canonical"]; k2 = []; T3, TT = DT["k_T3"][live], DT["k_Tt"][live]; al = np.ones(len(live), bool); KEYS = {"G-IN-Mall": (al, [0, 1, 2]), **{f"G-MID-T{j + 1}": (TT == j, [3, 4, 5]) for j in range(3)}, **{f"G-OUT-M{j + 1}": (T3 == j, [6, 7]) for j in range(3)}}
for h in HS:
    for k, (w, b) in KEYS.items(): c = cel[f"h0{int(round(h * 1000))}"][k]; k2.append((k, h, math.log10(c["meas"] / c["pred"]), math.log10(KDAT[h]["nv"][w][:, b].sum() / (KDAT[h]["W"] * SH["kids", h, "B2"][0])[w][:, b].sum())))
d2 = max(abs(a[2] - a[3]) for a in k2); P(f"KA2 my KiDS rows at lambda 1 against LSC1's graded cells, data / prediction in dex (h 0.672): " + ", ".join(f"{k} {a:+.3f}/{b:+.3f}" for k, h, a, b in k2 if h == .672) + f"; largest difference {d2:.3f}: {'PASS' if d2 <= .02 else 'FAIL'}")
k3, k3a = [], []; HSC2 = {}
for h in HS:
    for lay, k in ((2, "B2"), (1, "B1")):
        q = L(CT, f"t{lay}_HSC_{h}.json"); G = groups("hsc", h, SH["hsc", h, k])
        for b, g in zip(HB, G):
            T = np.array(q[b]["T"]); W, Lz = np.array(q[b]["W"]), np.array(q[b]["Lz"]); st = np.array([(T[i][:, 0] / (1 - Lz[:, None] * T[i][:, 1]) * W[:, None]).sum(0) / W.sum() for i in range(len(T))]); HSC2[h, lay, b] = (np.array(q["lgrid"]), st)
            for l in (1.0, 1.5, 2.0): k3.append(np.abs(np.log10(st[q["lgrid"].index(l)] / g["m"][list(LS).index(l)]))[g["R"] > .2].max()); k3a.append(np.abs(np.log10(st[q["lgrid"].index(l)] / g["m"][list(LS).index(l)])).max())
P(f"KA3 my HSC stacks against CFF1's stored tables (both layouts, lambda 1, 1.5, 2): largest difference at the radii used {max(k3):.4f} dex (with the two innermost points {max(k3a):.4f}): {'PASS' if max(k3) <= .002 else 'FAIL'}")
# ---------------- the shape test
T2 = {}; GR = {(s, h, k): groups(s, h, SH[s, h, k], k[0] == "B") for s in ("kids", "hsc") for h in HS for k in ("B2", "B1", "S", "S1")}
fmtl = lambda q: ", ".join(f"{a:.2f} ({b:.2f} to {c:.2f})" for a, b, c in q["lam"])
for k, lab in (("B2", "form B, layout 2 [graded]"), ("B1", "form B, layout 1 [printed]"), ("S", "standard cosmology, NFW + neighbours, mass >= closed box"), ("S1", "standard cosmology, NFW alone [printed]")):
    P(f"  {lab}")
    for s, sl in (("kids", "KiDS-Legacy, light / middle / heavy"), ("hsc", "HSC, z 0.1-0.2 / 0.2-0.4 / above")):
        for h in HS:
            G = GR[s, h, k]; a, b, u = shape_test(s, G, False), shape_test(s, G, True), shape_test(s, G, False, True); T2[k, s, h] = dict(outer=a, full=b, free=u)
            P(f"    {sl}, h {h}: lambda {fmtl(a)}; chi-square {a['c2']:.1f} for {a['dof']}, p {a['p']:.3f} (0.46-3 Mpc); " + (f"{b['c2']:.1f} for {b['dof']}, p {b['p']:.3f} (every bin; lambda {', '.join(f'{x[0]:.2f}' for x in b['lam'])})" if math.isfinite(b['c2']) else "every bin: not evaluated (model undefined at the innermost point)"))
bad = {(k, s, r): any(T2[k, s, h][r]["p"] < .05 for h in HS) for k in ("B2", "B1", "S", "S1") for s in ("kids", "hsc") for r in ("outer", "full")}; T2ok = not any(bad["B2", s, r] for s in ("kids", "hsc") for r in ("outer", "full")); T2in = not T2ok and not any(bad["B2", s, "outer"] for s in ("kids", "hsc")); T2okL = not any(bad["S", s, r] for s in ("kids", "hsc") for r in ("outer", "full"))
P("  second route, two bands of the same clusters: ln(lambda from 1.42-3 Mpc / lambda from 0.46-1.42 Mpc)")
for k, lab in (("B2", "form B"), ("S", "standard cosmology")):
    for s in ("kids", "hsc"):
        for h in HS: o, m, e = bands(GR[s, h, k], s); T2[k, s, h]["bands"] = dict(rows=o.tolist(), mean=m, err=e); P(f"    {lab}, {s} h {h}: inner {', '.join(f'{math.exp(a):.2f}' for a in o[:, 0])}; outer {', '.join(f'{math.exp(a):.2f}' for a in o[:, 1])}; difference {m:+.2f} +- {e:.2f} ({m / e:+.1f} sigma)")
for h in HS:      # HSC once more from CFF1's own stored tables, finer lambda grid
    c = 0
    for b in HB: lg, st = HSC2[h, 2, b]; q = lg >= 1; e, d, R = DT[f"{b}_s"], DT[f"{b}_d"], DT[f"{b}_R"]; j = R > .46; x = np.linspace(1, 5, 4001); M = np.array([np.interp(x, lg[q], st[q][:, i]) for i in np.where(j)[0]]).T; c += float((((d[j] - M) / e[j]) ** 2).sum(1).min())
    P(f"    HSC h {h} from CFF1's stored tables: chi-square {c:.1f} against {T2['B2', 'hsc', h]['outer']['c2']:.1f}")
SWT = {}
for lab, s, kw in (("KiDS shape noise only", "kids", dict(shape_only=True)), ("KiDS boost in the weights", "kids", dict(boostw=True)), ("KiDS temperature thirds", "kids", dict(by="temp")), ("HSC plus chance structure along the line of sight", "hsc", dict(lss=.003))):
    o = {}
    for k in ("B2", "S"): q = [groups(s, h, SH[s, h, k], k[0] == "B", **kw) for h in HS]; o[k] = [min(shape_test(s, g, fl)["p"] for g in q) for fl in (False, True)]
    SWT[lab] = o; P(f"  sweep {lab:50s} form B p {o['B2'][0]:.3f} / {o['B2'][1]:.3f} (0.46-3 Mpc / every bin); standard cosmology {o['S'][0]:.3f} / {o['S'][1]:.3f}")
P("  KiDS: share of the resampled error that is shape noise, per bin, heavy third: " + " ".join(f"{x:.2f}" for x in GR["kids", .672, "B2"][2]["shape"]))
# ---------------- power, stretch, plant, mutation
def stackone(s, A):
    if s == "kids": W, k = KDAT[.672]["W"], DT["k_T3"][live]; return [(W[k == t] * A[k == t]).sum(0) / W[k == t].sum(0) for t in range(3)]
    o, a0 = [], 0
    for b in HB: W = DT[f"{b}_W"]; o.append((A[a0:a0 + len(W)] * W[:, None]).sum(0) / W.sum()); a0 += len(W)
    return o
SG_ = np.exp(np.linspace(math.log(.4), math.log(2.5), 23)); PWR = {}
def gls(d, mN, mC, Ci): a = max(0.0, float((d - mN) @ Ci @ mC / (mC @ Ci @ mC))); r = d - mN - a * mC; return float(r @ Ci @ r)
for s in ("kids", "hsc"):
    G = GR[s, .672, "B2"]; F_ = [fit(g, rng_sel(s, g, False)) for g in G]; nd = [int(np.abs(np.log(LS) - f["x"]).argmin()) for f in F_]; x2, e2 = [], []
    zero = {n: stackone(s, shear(s, .672, "B2", 1.0001, 0.0, n)[0]) for n in set(nd)}; one = {}
    def curve(st):
        q = {n: stackone(s, shear(s, .672, "B2", st, 1.0, n)[0]) for n in set(nd)}; return [(zero[n][j], q[n][j] - zero[n][j]) for j, n in enumerate(nd)]
    ref = curve(1.0001)
    for st in SG_:
        q = curve(st); a = b = 0
        for g, (mN, mC), (rN, rC) in zip(G, q, ref): j = rng_sel(s, g, False); Ci = cinv(g, j); a += gls(g["d"][j], mN[j], mC[j], Ci); b += gls((rN + rC)[j], mN[j], mC[j], Ci)
        x2.append(a); e2.append(b)
    x2, e2 = np.array(x2), np.array(e2); xf = np.linspace(math.log(.4), math.log(2.5), 2000); cf = np.interp(xf, np.log(SG_), x2); ok = xf[cf <= cf.min() + 1]; PWR[s] = dict(wrong2=float(np.interp(math.log(2), np.log(SG_), e2)), wrong05=float(np.interp(math.log(.5), np.log(SG_), e2)), best=float(np.exp(xf[cf.argmin()])), lo=float(np.exp(ok[0])), hi=float(np.exp(ok[-1])), at1=float(np.interp(0, np.log(SG_), x2) - cf.min()))
    w = PWR[s]; P(f"  power {s}: a cold layout stretched x 2 / shrunk x 2 at free amplitude would raise chi-square by {w['wrong2']:.1f} / {w['wrong05']:.1f} (line 4); the stretch the data ask for: {w['best']:.2f} ({w['lo']:.2f} to {w['hi']:.2f}), chi-square falls by {w['at1']:.1f}")
noT2 = {s: min(PWR[s]["wrong2"], PWR[s]["wrong05"]) < 4 for s in PWR}; pl, mt = {}, {}
for s in ("kids", "hsc"):
    G = GR[s, .672, "B2"]; ps, ls = [], []
    for _ in range(400): f = [fit(g, rng_sel(s, g, False), d=np.exp(mlog(np.log(g["m"]), math.log(1.5))[0]) + np.linalg.cholesky(g["C"]) @ RNG.standard_normal(len(g["d"]))) for g in G]; ps.append(chi2.sf(sum(q["c2"] for q in f), sum(q["n"] for q in f) - 3)); ls.append([q["lam"] for q in f])
    pl[s] = float(np.mean(np.array(ps) < .05)); M_ = [dict(g, d=g["d"] * np.where(g["R"] > 1.42, .6, 1.0)) for g in G]; mt[s] = shape_test(s, M_, False)["p"]; P(f"  plant {s}: lambda 1.5 put in, median {', '.join(f'{x:.2f}' for x in np.median(ls, 0))} back; p < 0.05 in {100 * pl[s]:.1f} % (5 +- 3): {'PASS' if abs(pl[s] - .05) <= .03 else 'FAIL'};  MUTATE data beyond 1.42 Mpc x 0.6: p {mt[s]:.1e}: {'BITES' if mt[s] < .05 else 'DOES NOT BITE'}")
RES["T2"] = dict(cells={"|".join(map(str, k)): v for k, v in T2.items()}, sweeps=SWT, power=PWR, plant=pl, mutate=mt, KA2=[list(a) for a in k2], KA3=float(max(k3)))
shift = {}
for h in HS:
    f = PS["kids", h]; keep_ = f["ds"], f["sg"]; A1 = shear("kids", h, "S"); f["ds"], f["sg"] = PS0[h]["ds"], PS0[h]["sg"]; A0 = shear("kids", h, "S"); f["ds"], f["sg"] = keep_; W_ = DT["k_W"][live]
    for (k, (w, b)), n in zip(KEYS.items(), NAME[:7]): v = [math.log10((W_ * a[i])[w][:, b].sum()) for i in (0, 1) for a in (A1, A0)]; shift.setdefault(n, {})[str(h)] = [round(-float(np.interp(math.log(1 / .9), nodes_x[:2], [v[0] - v[1], v[2] - v[3]])), 4), 0.0]
json.dump(dict(lcdm=shift, note="CLD01: standard cosmology's seven KiDS rows with the same stored centre offsets that form B's KiDS rows already carry"), open(os.path.join(HERE, "shifts.json"), "w"), indent=1); RES["lcdm_offsets"] = {str(h): [J.joint([dict(lcdm=shift)], "lcdm", h=h)[k] for k in ("chi2", "p", "word")] for h in HS}
P("  standard cosmology's stored KiDS rows leave out the centre offsets that form B's carry; put in (shifts.json, h 0.672): " + ", ".join(f"{n[5:]} {v['0.672'][0]:+.3f}" for n, v in shift.items()) + "; its joint chi-square " + ", ".join(f"h {h}: {J.joint([], 'lcdm', h=h)['chi2']:.2f} -> {RES['lcdm_offsets'][str(h)][0]:.2f} (p {RES['lcdm_offsets'][str(h)][1]:.3f})" for h in HS))
# ================================================================ T3 budget
P("\nT3 BUDGET (printed). Retained fraction = baryons held / fallen in = 1 / lambda, from lensing, against the same fraction from hydrostatic masses (no lensing)")
GS = [r for r in csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22", "GS4_pointed_gas_offset", "gs4_inputs.csv"))) if r["cat"] in ("L20", "L15", "S09", "L13")]; Q = []
for r in GS:
    try: v = [float(r[k]) for k in ("M500", "Mgas", "z", "ra", "dec")]
    except ValueError: continue
    if v[0] > 0 and v[1] > 0 and np.isfinite(v).all(): Q.append(v)
Q = np.array(Q); XC = []
from astropy.io import fits
XD = os.path.join(REPO, "real_research", "data", "xcop")
for n in sorted(os.listdir(XD)):          # X-COP positions from its own files, used only to leave its clusters out of the ladder
    if os.path.exists(os.path.join(XD, n, f"{n}_hydro_mass.fits")):
        with fits.open(os.path.join(XD, n, f"{n}_hydro_mass.fits")) as H: XC.append((H[1].header["RA"], H[1].header["DEC"], H[1].header["REDSHIFT"]))
def near(a, b): c = math.sin(math.radians(a[4])) * math.sin(math.radians(b[4])) + math.cos(math.radians(a[4])) * math.cos(math.radians(b[4])) * math.cos(math.radians(a[3] - b[3])); return math.degrees(math.acos(min(1, c))) * 60 <= 6 and abs(a[2] - b[2]) <= .02
Q = np.array([a for a in Q if not any(near(a, (0, 0, x[2], x[0], x[1])) for x in XC)]); lab = list(range(len(Q)))
for i in range(len(Q)):
    for j in range(i + 1, len(Q)):
        if near(Q[i], Q[j]): lab = [lab[i] if v == lab[j] else v for v in lab]
MG_ = np.array([[np.median(np.log10(Q[np.array(lab) == g][:, k])) for k in (0, 1)] for g in sorted(set(lab))]); kv = lambda M: 1.7e12 * (M / 1e14) ** .60; M5, Mg = 10 ** MG_[:, 0], 10 ** MG_[:, 1]; Mb = Mg + kv(M5); fr = 5.41 * Mb / (M5 - Mb); med = [float(np.median(fr[(MG_[:, 0] >= a) & (MG_[:, 0] < a + .5)])) for a in (13.0, 13.5, 14.0, 14.5, 15.0)]; want = [.674, .592, .800, .920, 1.095]; k4 = max(abs(a - b) for a, b in zip(med, want)); P(f"KA4 RB1's hydrostatic ladder, medians by lg M500 13 to 15.5: {' '.join(f'{v:.3f}' for v in med)} ({len(M5)} systems, RB1 176; its medians {' '.join(map(str, want))}): {'PASS' if k4 <= .03 else 'FAIL'}")
rb = np.random.default_rng(3)
def hyd(x, w=.2):
    k = np.abs(np.log10(Mb) - x) <= w
    if k.sum() < 8: k = np.argsort(np.abs(np.log10(Mb) - x))[:12]; v = fr[k]
    else: v = fr[k]
    return float(np.median(v)), float(np.std([np.median(rb.choice(v, len(v))) for _ in range(500)])), len(v)
o1 = J.joint([], "formb", h=.672); IX = {n: i for i, n in enumerate(o1["names"])}; off = float(np.median(np.concatenate([PB[s, .672][0]["x"] - np.log10(PB[s, .672][0]["Mb500"]) for s in ("kids", "hsc")]))); T3R = {}
def pred_ratio(n):
    """log10 of prediction(lambda) / prediction(1) in layout 2 for the rows without a radial profile here"""
    if n in ("eFEDS 2e14", "eFEDS 5e13"): q = L(CT, "t2_S5_0.672.json"); v = q["eFEDS 2e+14" if "2e14" in n else "eFEDS 5e+13"]["L"]; return np.array(q["lgrid"]), v[q["lgrid"].index(1.0)] - np.array(v)
    if n == "X-COP": l = np.linspace(.3, 5, 95); return l, np.array([dl(x) for x in l])
    q = L(CT, f"t2_{'S5' if n == 'SPT' else n}_0.672.json"); T = np.array(q[n]["T"]).sum(1); return np.array(q["lgrid"]), np.log10(T / T[q["lgrid"].index(1.0)])
def solve(n, v): l, y = pred_ratio(n); k = l >= .25; return float(np.interp(v, y[k], l[k]))
for s, G, rowm in (("KiDS", GR["kids", .672, "B2"], ("KiDS outer, light", "KiDS outer, middle", "KiDS outer, heavy")), ("HSC", GR["hsc", .672, "B2"], ("HSC outer",) * 3)):
    for j, (g, rn) in enumerate(zip(G, rowm)):
        f = fit(g, g["R"] > .46, True); i = IX[rn]; cal = math.sqrt(o1["err"][i] ** 2 - o1["own"][i] ** 2); sh = o1["full"][i] - o1["raw"][i]; k = f["slope"]; e0 = math.log10(f["hi"] / f["lo"]) / 2; pb = PB["kids" if s == "KiDS" else "hsc", .672][0]; T3R[f"{s} {g['lab']}"] = dict(lg=float(np.median(np.log10(pb["Mb500"][pb["bin"] == j]))), lam=f["lam"], lo=f["lo"], hi=f["hi"], lamF=f["lam"] * 10 ** (sh / k), eF=math.hypot(e0, cal / k), z=float(np.median(pb["z"][pb["bin"] == j])), fs=float(np.median(pb["fs"][pb["bin"] == j])))
for n, z, fs in (("eFEDS 2e14", .35, .372), ("eFEDS 5e13", .35, .595), ("XXL", .3, .38), ("LoCuSS", .23, .13), ("CCCP", .25, .14), ("CLASH", .35, .14), ("SPT", .8, .09), ("X-COP", .07, .12)):
    i = IX[n]; a, b, c, d = o1["raw"][i], o1["own"][i], o1["full"][i], o1["err"][i]; l, lo, hi = solve(n, a), solve(n, a - b), solve(n, a + b); T3R[n] = dict(lg=float(J.x0[J.NAME.index(n)] + 14.2 - off), lam=l, lo=lo, hi=hi, lamF=solve(n, c), eF=math.log10(solve(n, c + d) / max(solve(n, c - d), .25)) / 2, z=z, fs=fs)
P(f"    row               lg M_b(<R500)   lambda (lensing error)   retained: lensing error only    with every error    hydrostatic masses, same M_b      ratio, sigma"); cz = 0
for n, v in T3R.items():
    m, e, k = hyd(v["lg"]); v.update(hyd=m, ehyd=e); u = math.log10(1 / v["lamF"] / min(m, 1.0)); su = math.hypot(v["eF"], e / m / LN); v["dex"] = u; v["sig"] = u / su; P(f"    {n:17s} {v['lg']:.2f}          {v['lam']:.2f} ({v['lo']:.2f} to {v['hi']:.2f})        {1 / v['lam']:.2f} ({1 / v['hi']:.2f} to {1 / v['lo']:.2f})              {1 / v['lamF']:.2f} (x/ {10 ** v['eF']:.2f})         {m:.2f} +- {e:.2f} ({k})              {u:+.2f} dex, {u / su:+.1f}")
hx = [max(1.0, 1 / hyd(float(x) + 14.2 - off)[0]) for x in J.x0]
CR = {}
for h in HS:
    c = cell("formb", h); sh = np.array([dl(l) for l in hx]); TT_ = [(a, b, 0.0, z) for a, b, _, z in J.terms(*J.rows("canonical", h)[2:])]
    for lab_, k in (("17 rows", range(N)), ("without the KiDS inner stack", [i for i in range(N) if i != 0]), ("without XXL", [i for i in range(N) if i != 11]), ("without both", [i for i in range(N) if i not in (0, 11)])): CR[lab_, h] = J.evaluate(c["rt"] - sh, c["S"], TT_, np.array(list(k)))[:3], J.evaluate(c["rt"], c["S"], TT_, np.array(list(k)))[0]
RES["hydro_loss_crude"] = {"|".join(map(str, k)): [v[1], v[0][0], v[0][1], v[0][2]] for k, v in CR.items()}
P(f"  crude, one median mass per row and the simple share formula (CLD02 grades this per cluster; do not quote): hydrostatic loss, lambda 1.00 to {max(hx):.2f}, put into JCF1's rows, h 0.672: " + "; ".join(f"{k[0]} {v[1]:.1f} -> {v[0][0]:.1f} for {v[0][1]}, p {v[0][2]:.3f}" for k, v in CR.items() if k[1] == .672))
P(f"  patch: the most a region can bring is 59.5 / 5.41 = 11.0 times the 'holds' share (PD1); the largest lambda asked for is {max(v['lam'] for v in T3R.values()):.1f} (upper end {max(v['hi'] for v in T3R.values()):.1f}): room to spare")
def energy(v):
    lam = v["lam"]; Mb_ = 10 ** v["lg"]; Mt = Mb_ * (1 + XN * lam); rc = 2.775e11 * .49 * (.3 * (1 + v["z"]) ** 3 + .7); R = (3 * Mt / (4 * math.pi * 500 * rc)) ** (1 / 3); vv = 4.30e-9 * Mt / R / 299792.458 ** 2; c = 3.0; ph = lambda x: -np.log(1 + c * x) / x / (math.log(1 + c) - c / (1 + c)); x = np.linspace(.005, 1, 400); w = x ** 2 / (1 + (x / .15) ** 2); mp = float((ph(x) * w).sum() / w.sum()); Ms = v["fs"] / (1 + v["fs"]) * Mb_
    return [(lam - 1) * Mb_ * vv * (float(ph(np.array(xo))) - mp) / (.1 * .004 * Ms) for xo in (2.0, 10.0)] + [(lam - 1) * Mb_, Mt]
P("  energy to lift the lost baryons, as a share of 0.1 M_BH c^2 with M_BH = 0.004 of the stars held (x 2 for 0.002, x 0.8 for 0.005); to 2 R500 / to the turnaround radius:")
for n, v in T3R.items():
    if v["lam"] > 1.05: e = energy(v); v["energy"] = e; P(f"    {n:17s} lost {e[2]:.1e} M_sun of a {e[3]:.1e} M_sun system: {100 * e[0]:.0f} % / {100 * e[1]:.0f} %")
RES["T3"] = T3R
# ================================================================ T4 new content
P("\nT4 NEW CONTENT. The same clusters with the same baryons fallen in: standard cosmology (NFW, closed box at 0.157) over rule 5 as written, in dex"); T4 = {}
for s in ("kids", "hsc"):
    for l in (1.0, 1.5):
        a = []
        for k in ("S1", "S"):
            D = []; t0 = t1_ = 0
            for gB, gS in zip(GR[s, .672, "B2"], GR[s, .672, k]): j = gB["R"] > .46; b = gB["m"][list(LS).index(l)][j]; c = gS["m"][list(LS).index(l)][j]; D.append(np.log10(c / b)); Ci = cinv(gB, j); t0 += float((c - b) @ Ci @ (c - b)); aa = float(c @ Ci @ b / (b @ Ci @ b)); t1_ += float((c - aa * b) @ Ci @ (c - aa * b))
            T4[f"{s}|{l}|{k}"] = dict(dex=[x.tolist() for x in D], sig=math.sqrt(t0), shape=math.sqrt(t1_)); a.append(f"{'with neighbours' if k == 'S' else 'halo alone'} {np.min(D):+.3f} to {np.max(D):+.3f}, mean {np.mean(np.concatenate(D)):+.3f} (these data would tell them apart at {math.sqrt(t0):.1f} sigma if lambda were known, {math.sqrt(t1_):.1f} if not)")
        P(f"  {s}, lambda {l}: " + "; ".join(a))
P(f"  the two constants: 5.2715 (native; 5.41 fitted) against {(1 - .157) / .157:.3f} cold per baryon: {math.log10((1 + XN) / (1 / .157)):+.4f} dex in total mass"); RES["T4"] = T4
# ================================================================ the gate card's cell
P("\nG13a's CELL (KiDS outer, heavy third) under the reading as written, information only")
for h in HS:
    w, b = KEYS["G-OUT-M3"]; y = np.array([math.log10(KDAT[h]["nv"][w][:, b].sum() / (KDAT[h]["W"] * M)[w][:, b].sum()) for M in SH["kids", h, "B2"]]); c = cel[f"h0{int(round(h * 1000))}"]["G-OUT-M3"]; e = c["s"] / c["meas"] / LN; lv = lambda q: math.exp(np.interp(-q, -y, nodes_x)); mb = float(np.median(PB["kids", h][0]["Mb500"][T3 == 2])); RES[f"G13a|{h}"] = dict(level=float(y[0]), err=e, lam=lv(0), lo=lv(e), hi=lv(-e)); P(f"  h {h}: data / 'holds' prediction {y[0]:+.3f} +- {e:.3f} dex; one-sided score from below {y[0] / e:+.1f} (it could only fail under -2); lambda that puts it at zero {lv(0):.2f} ({lv(e):.2f} to {lv(-e):.2f}), so {lv(0) - 1:.2f} x {mb:.1e} = {(lv(0) - 1) * mb:.1e} M_sun of baryons per cluster would have to be found outside")
# ================================================================ words
T1pw = pw[.75]; W = "FLOOR BROKEN" if not T1ok else "SHAPE BROKEN" + (" [INNER ONLY]" if T2in else "") if not T2ok else "NO POWER" if T1pw < .5 or all(noT2.values()) else "RULE HOLDS, AMOUNT NOT PREDICTED"; fragT2 = [k for k, v in SWT.items() if (min(v["B2"]) >= .05) != T2ok]; WL = "FLOOR BROKEN" if not T1okL else "SHAPE BROKEN" if not T2okL else "RULE HOLDS, AMOUNT NOT PREDICTED"
P(f"\nWORD, rule 5 as written: {W}" + (f" [FRAGILE: {'; '.join(fragT1 + fragT2)}]" if fragT1 + fragT2 else "") + (" [LOW POWER]" if .5 <= T1pw < .8 else "") + "".join(f" [{k} shape: NO POWER]" for k, v in noT2.items() if v)); P(f"WORD, standard cosmology, same tests: {WL}"); RES.update(word=W, fragile=fragT1 + fragT2, word_lcdm=WL)
json.dump(RES, open(os.path.join(HERE, "cld01.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld01.out"), "w").write("\n".join(OUT) + "\n")
