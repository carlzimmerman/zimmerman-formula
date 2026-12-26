"""STW1 addendum A1, second program, written from ADDENDUM_A1.md alone.
    nice -n 5 python3 -B -W ignore b_stw1_a1.py lists | checks | test1 | after | test2 LIGHT WHICH | join        in that order; LIGHT = frozen or both; WHICH = main, rows or plg1rows
Corrected lists and the parts of the output are kept in the folder named by STW1_A1_WORK, outside the repository. join puts the parts together as b_stw1_a1.out.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob
import numpy as np, pandas as pd
from scipy.special import erf
import b_stw1 as S1
from b_stw1 import L, H, CL, EXT, TOP, HERE, RULE, J as NUM, law, ring, simple, share, root, alike, say, OUT, END
WORK = os.environ.get("STW1_A1_WORK", "."); LSP = os.path.join(TOP, "closure_2026_12_23", "LSP1_light_against_spin"); PLG = os.path.join(TOP, "closure_2026_12_25", "PLG1_does_the_law_come_out_by_itself")
KT = json.load(open(os.path.join(HERE, "..", "stw1_kcor_tables.json"))); HF, HO = 74., 70.; SR, SO = NUM["star_light"]["c1"], 1.097; FLOOR = .05; LINE8 = 8.; BROAD = .2; MLO, MHI, DLO = 9.3, 11.2, 30.
RULE3 = dict(RULE, C=(0., 1.))

# ---------------------------------------------------------------- the recipe
def kpoly(a, z, c): return sum(a[i][j] * z ** i * c ** j for i in range(len(a)) for j in range(len(a[i])))
def dstar(z, c, s, sets=(0, 1)):
    """change of log star mass by the K-corrections in g and r; the mean of the two sets of tables (0: 4 and 5; 1: 13 and 14)"""
    kg = np.mean([kpoly(KT[("g_tab4", "g_tab13")[q]], z, c) for q in sets], 0); kr = np.mean([kpoly(KT[("r_tab5", "r_tab14")[q]], z, c) for q in sets], 0); return -s * (kg - kr) + .4 * kr
def found(S, W, rms_beam):
    """FASHI's formula: share of lines found; S in Jy km/s, W in km/s, noise in mJy"""
    w = L(W); f = rms_beam; l50 = .586 - 1.670 * w + .582 * w * w + f - .362 - L(10 ** (.775 * (f - .447)) + 10 ** (-1.485 * (f - .447))); return .5 * (1 + erf((L(S) - l50) / (.935 - .649 * w + .167 * w * w)))
def sn_w(W): return np.where(W < 400, W ** -.5, 20. / W)          # how signal to noise goes with width at one flux, as in FASHI's own column (slope -0.500 below 400 km/s, -1.00 above)
def lspeed(R, x): p = np.array([RULE3[t] for t in R.tel]); return L(150) + p[:, 0] + p[:, 1] * L(R.W.values / (2 * np.sin(np.radians(R.inc.values))) / 150) + NUM["lean"] * x
def lwidth(lv, R, x): p = np.array([RULE3[t] for t in R.tel]); return L(150) + (lv - L(150) - p[:, 0] - NUM["lean"] * x) / p[:, 1] + L(2 * np.sin(np.radians(R.inc.values)))
def prepare(R, sets=(0, 1)):
    """adds: star mass corrected (msk) and gas share, speed with it; the signal to noise the line would have if 0.2 dex broader than usual (snb); weight"""
    R = R.copy(); R["dk"] = dstar(R.cz.values / CL, R.gr.values, SR, sets); R["msk"] = R.lms + R.dk; R["x0"], R["xk"] = share(R.lms.values, R.lmhi.values), share(R.msk.values, R.lmhi.values); R["lv0"], R["lvk"] = lspeed(R, R.x0.values), lspeed(R, R.xk.values)
    a, b = R.msk.values - 10, R.lmhi.values - 9.6; M = np.c_[np.ones(len(R)), a, b, a * a, a * b, b * b]; u = M @ np.linalg.lstsq(M, R.lvk.values, rcond=None)[0]; W = 10 ** (lwidth(u, R, R.xk.values) + BROAD); R["snb"] = R.snr.values * sn_w(W) / sn_w(R.W.values); R["wt"] = np.where(R.tel == "F", 1 / np.maximum(R.comp.fillna(1.).values, FLOOR), 1.); return R
def radio_all():
    R = pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")).reset_index(drop=True); F = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv"), usecols=["fashi_id", "completeness", "rms", "rms_beam"]).set_index("fashi_id"); f = (R.tel == "F").values
    for c, n in (("completeness", "comp"), ("rms", "rms"), ("rms_beam", "rms_beam")): v = np.full(len(R), np.nan); v[f] = F[c].reindex(R.id[f].astype("int64")).values; R[n] = v
    assert np.isfinite(R.comp[f]).all(); return R

# ---------------------------------------------------------------- reading radio discs
def wmed(x, w): k = np.argsort(x); c = np.cumsum(w[k]); return float(x[k][np.searchsorted(c, c[-1] / 2)])
def lad(A, y, w, it=80):
    p = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
    for _ in range(it):
        q = w / np.maximum(np.abs(y - A @ p), 1e-3); n = np.linalg.solve((A * q[:, None]).T @ A, (A * q[:, None]).T @ y)
        if np.abs(n - p).max() < 1e-4: return n
        p = n
    return p
def pulls(R, k, f=1.):
    """k: star masses corrected; f: factor on distance"""
    r = ring(R.lmhi.values) * f; ms = (R.msk if k else R.lms).values + 2 * L(f); lv = (R.lvk if k else R.lv0).values; return 2 * lv - L(r), simple(ms, R.lmhi.values + 2 * L(f), r) / r, ms, R.lmhi.values + 2 * L(f)
def fall(R, k=True, weight=True, cut=LINE8, draws=200, seed=3):
    """a0 and its fall per factor ten in distance at one star mass and hydrogen mass"""
    R = R[(R.snb >= cut)] if cut else R; y, g, ms, hi = pulls(R, k); w = R.wt.values if weight else np.ones(len(R)); t = root(y, g)
    def go(m): i = m > 0; a = wmed(t[i], (w * m)[i]); q = a + np.clip(t[i] - a, -1.5, 1.5); return a, lad(np.c_[np.ones(i.sum()), ms[i] - 10.2, hi[i] - 9.8, L(R.D.values[i]) - 2.1], q, (w * m)[i])[3]
    a, b = go(np.ones(len(R))); rng = np.random.default_rng(seed); e = np.array([go(np.bincount(rng.integers(0, len(R), len(R)), minlength=len(R)).astype(float)) for _ in range(draws)]) if draws else np.zeros((2, 2)); return dict(n=len(R), a=a, fall=b, ea=e[:, 0].std(ddof=1), efall=e[:, 1].std(ddof=1), draws=e)
def inrange(R): return R[(R.msk >= MLO) & (R.msk < MHI) & (R.D >= DLO)].reset_index(drop=True)
u10 = lambda a: 10 ** (a + 10)
def curves(kcor=True):
    """STW1's discs of this program, the star mass by light corrected too"""
    D = S1.sparc() + S1.others(); S1.pictures(D); S1.lines(D); T, _ = S1.two_ways(D); P = {q["name"]: q["pic"] for q in D if q["pic"]}
    if kcor: z = np.array([P[n]["z_leda"] for n in T.name]); c = np.array([P[n]["g_mag_sb26"] - 3.214 * P[n]["ebv"] - P[n]["r_mag_sb26"] + 2.165 * P[n]["ebv"] for n in T.name]); T["dk"] = dstar(z, c, SR); T["msW"] += T.dk; x = share(T.msW.values, T.hiW.values); T["lvW"] += NUM["lean"] * (x - T.x.values); T["x"] = x
    return T
def discs_part(T, R, k=True, weight=True, cut=LINE8, h=HF, near=60, draws=500):
    R = R[R.snb >= cut] if cut else R; f = np.where(R.tel == "F", h, HO) / H; y, g, ms, hi = pulls(R, k, f); W = dict(ms=ms, hi=hi, ra=R.ra.values, dec=R.dec.values); w = R.wt.values if weight else np.ones(len(R))
    J, ok = alike(T.msW.values, T.hiW.values, W, near, ra=T.ra.values, dec=T.dec.values); _, _, yW, gW = S1.cw(T[ok]); yC, gC, _, _ = S1.cw(T[ok]); J = J[ok]; t = root(y, g); tW, tC = root(yW, gW), root(yC, gC); rng = np.random.default_rng(1); q = lambda i: (np.median(tW[i]), wmed(t[J[i]].ravel(), w[J[i]].ravel()), np.median(tC[i])); a, n, c = q(np.arange(len(J))); e = np.array([q(rng.integers(0, len(J), len(J))) for _ in range(draws)]); return dict(num=len(J), W=a, N=n, C=c, d=a - n, e=(e[:, 0] - e[:, 1]).std(ddof=1), whole=c - n, ewhole=(e[:, 2] - e[:, 1]).std(ddof=1), far=float(np.median(R.D.values[J])))

# ---------------------------------------------------------------- made-up surveys
def sky(R, la, rng, n=18000, scat=.06):
    """parents: pairs of star mass, hydrogen mass, colour, tilt and noise of the real lines, weighted by one over the volume they are seen in and by the listed share; placed evenly in space from 30 to 380 Mpc; every one turns by the law with a0 = la; lines found with FASHI's formula and signal to noise 8 and more. Star light is then seen in shifted bands"""
    F = R[(R.tel == "F") & (R.D > DLO)]; p = (1 / np.maximum(F.comp.values, FLOOR)) * 10 ** (-1.5 * (F.lmhi.values - 9.6)); p /= p.sum(); o = []; got = 0; zt = np.linspace(0, .12, 400); dt = CL / HF * zt * (1 + .775 * zt)          # luminosity distance to second order
    while got < n:
        q = F.iloc[rng.choice(len(F), 400000, p=p)][["msk", "lmhi", "gr", "inc", "rms", "rms_beam", "tel"]].reset_index(drop=True); m = len(q); q["D"] = (DLO ** 3 + rng.random(m) * (380. ** 3 - DLO ** 3)) ** (1 / 3); q["lmhi"] += rng.normal(0, .05, m); ms = q.msk.values + rng.normal(0, .05, m); q["cz"] = np.interp(q.D, dt, zt) * CL
        r = ring(q.lmhi.values); lv = (law(simple(ms, q.lmhi.values, r) / r, la) + L(r)) / 2 + rng.normal(0, scat, m); q["W"] = 10 ** lwidth(lv, q, share(ms, q.lmhi.values)); S = 10 ** q.lmhi.values / 2.356e5 / q.D.values ** 2; q["snr"] = 10 ** 2.446 * S * sn_w(q.W.values) / q.rms.values; q["comp"] = found(S, q.W.values, q.rms_beam.values); q["lms"] = ms - dstar(q.cz.values / CL, q.gr.values, SR); k = (rng.random(m) < q.comp.values) & (q.snr.values >= 8); o.append(q[k].drop(columns="msk")); got += k.sum()
    return prepare(pd.concat(o, ignore_index=True).iloc[:n].reset_index(drop=True))

# ---------------------------------------------------------------- PLG1's list
def desi(evcut, sets=None):
    """LSP1's table() and spinners() for the DESI discs, with or without the cut on speed error; sets None: star masses as they were"""
    sys.path.insert(0, LSP); import lsp1_lib as X; c = X.W0.cat(); a = X.BS.atlas(); z = np.load(os.path.join(EXT, "opc1", "discs.npz")); O = pd.DataFrame({k: z[k] for k in z.files if len(z[k]) == 7748}); O["k"] = O.sga_id.astype(int).map(dict(zip(a.sga_id.values, range(len(a))))); rk = set(pd.read_pickle(os.path.join(EXT, "lsp1", "radio_all.pkl")).k); old = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); o = {}
    for name, ev, s in (("old", True, None), ("no cut", False, None), ("stars", True, (0, 1)), ("both", False, (0, 1))):
        q = O.copy(); ms = np.asarray(__import__("opc1_lib").mstar(q.g_mag_sb26, q.r_mag_sb26, q.ebv, q.D, q.z)[0], float)
        if s: ms = ms + dstar(q.z.values, (q.g_mag_sb26 - 3.214 * q.ebv - q.r_mag_sb26 + 2.165 * q.ebv).values, SO, s)
        q["lms"] = ms; q["rk"] = q.Ras * q.D / (1 + q.z) / 206.265; q["h"] = q.r_sma50 * q.D / (1 + q.z) / 206.265 / 1.678; q["lmg"] = L(X.OL.gas(ms)); q["mb"] = L(10 ** q.lms + 10 ** q.lmg); q["lvo"] = L(q.V); q["r26"] = q.sma_sb26; q["cz"] = q.z * X.C; q["z"] = q.zc.where(q.zc > .003, q.z)
        k = (q.V > 0) & np.isfinite(q.lms) & (q.lms > 8.5) & (q.lms < 11.5) & (q.inc >= 45) & (q.h > 0) & ((q.eV < .15 * q.V) if ev else True); q = q[k & ~q.k.isin(rk) & (q.D > 30) & (q.z < .12)].reset_index(drop=True)
        i = np.flatnonzero((c["fl"] == 0) & (c["z"] < .13)); s_, j = X.cKDTree(X.uv(c["ra"][i], c["de"][i])).query(X.uv(q.ra.values, q.dec.values)); j = i[j]; ok = (s_ < 5 / 206265) & (np.abs(c["z"][j] * X.C - q.cz.values) < 400); q = q[ok].copy(); q["row"], q["lmd"], q["quiet"], q["zd"] = j[ok], c["lm"][j[ok]], c["q"][j[ok]], c["z"][j[ok]]; q = q[(q.quiet == 0) & ~q.row.isin(old.row[old.kind == "radio"])].drop_duplicates("row").reset_index(drop=True); q["kind"] = "optical"; q["set"] = "O"; o[name] = q
    return o, old
REP = 4
def build(name, old, R, O):
    """stars, weight, cut (0, 8, 12), and which DESI list"""
    st, we, cu, de = VAR[name]; r = old[old.kind == "radio"].merge(R[["k", "msk", "xk", "lvk", "snb", "wt"]], on="k", how="left"); assert len(r) == 2647 and r.snb.notna().all()
    if st: r["mb"] = L(10 ** r.msk + 1.33 * 10 ** r.lmhi); r["lms"], r["x"], r["lv"] = r.msk, r.xk, r.lvk
    if cu: r = r[r.snb >= cu]
    if we: r = r.loc[np.repeat(r.index.values, np.rint(REP * r.wt.values).astype(int))]
    return pd.concat([r, O[de]], ignore_index=True)[list(old.columns)]
VAR = {"unchanged": (0, 0, 0, "old"), "corrected": (1, 1, 8, "both"), "star masses alone": (1, 0, 0, "stars"), "FASHI's shares alone, as weights": (0, 1, 0, "old"), "cut on a broader line alone": (0, 0, 8, "old"), "weights and cut, no more": (0, 1, 8, "old"), "DESI without the cut on speed error, alone": (0, 0, 0, "no cut"), "corrected, cut at 12": (1, 1, 12, "both")}
fn = lambda n: os.path.join(WORK, "list_" + "".join(q if q.isalnum() else "_" for q in n) + ".pkl")

def plg1(path, light):
    """PLG1's second program as it stands, its text read and run with the path of the list replaced"""
    f = os.path.join(PLG, "BLIND", "b_plg1.py"); s = open(f).read(); a = 'pd.read_pickle(os.path.join(X, "lsp1", "spinners.pkl"))'; assert s.count(a) == 1; g = {"__file__": f, "__name__": "b_plg1"}; exec(compile(s.replace(a, f"pd.read_pickle({path!r})"), "b_plg1", "exec"), g)
    if light != "frozen": g["L"] = np.load(os.path.join(PLG, f"plg1_light_{light}.npz")); g["LM"] = g["L"]["lm"]; g["fit_line"].__defaults__ = (g["LM"],); g["KN"] = g["noise_k"]()
    return g
def line(t, q, n): return f"   {t:44s} {n:6d} {q['word']:28s} " + " ".join(f"{a}:{b}" for a, b in q["lines"].items()) + f" | L1 {q['d']:+.3f} +- {q['e']['L1']:.3f} (a0 light {q['a0_light'] * 1e10:.3f}, speeds {q['a0_spin'] * 1e10:.3f}) | L2 climb {q['climb_light']:+.3f} less {q['climb_spin']:+.3f} = {q['dclimb']:+.3f} +- {q['e']['L2']:.3f}, {abs(q['dclimb']) / q['e']['L2']:.2f} errors | L3 {q['gas_slope']:+.4f}, {abs(q['gas_slope'] + .062) / q['e']['L3']:.2f} errors | L4 {q['L4']['ratio1']:.3f} {q['L4']['ratio2']:.3f}"

# ---------------------------------------------------------------- stages
def lists():
    R = prepare(radio_all()); R.to_pickle(os.path.join(WORK, "radio.pkl")); O, old = desi(None); say("LISTS"); o = old[old.kind != "radio"].reset_index(drop=True); n = O["old"]; same = len(n) == len(o) and set(n.k) == set(o.k); m = n.merge(o, on="k"); say(f"   {'PASS' if same else 'FAIL'} DESI's discs built anew with the old cut: {len(n)}, stored {len(o)}, same discs {same}; largest difference star mass {abs(m.lms_x - m.lms_y).max():.1e}, gas {abs(m.lmg_x - m.lmg_y).max():.1e}, ordinary mass {abs(m.mb_x - m.mb_y).max():.1e}, DESI's star mass {abs(m.lmd_x - m.lmd_y).max():.1e}"); r = R.merge(old[old.kind == "radio"][["k", "lv", "x", "mb"]], on="k", suffixes=("", "_o")); say(f"   radio discs: speed and gas share made anew against stored, largest difference {abs(r.lv0 - r.lv).max():.1e}, {abs(r.x0 - r.x_o).max():.1e}")
    say("   DESI's discs: " + ", ".join(f"{k} {len(v)}" for k, v in O.items()))
    for v in VAR:
        D = build(v, old, R, O); D.to_pickle(fn(v)); k = D.kind == "radio"; say(f"   {v:44s} radio rows {k.sum()} from {D[k].k.nunique()} discs, DESI {(~k).sum()}")
    r = R[R.k.isin(old.k[old.kind == "radio"])]; z = r.cz / CL; say("   change of log star mass by redshift, radio: " + ", ".join(f"{a:.2f} to {b:.2f}: {r.dk[(z >= a) & (z < b)].median():+.3f}" for a, b in ((.01, .02), (.02, .04), (.04, .06), (.06, .09)))); n = O["both"]; q = n.merge(O["no cut"][["k", "lms"]], on="k"); d = q.lms_x - q.lms_y; z = q.cz / CL; say("   the same, DESI: " + ", ".join(f"{a:.2f} to {b:.2f}: {d[(z >= a) & (z < b)].median():+.3f}" for a, b in ((.01, .04), (.04, .06), (.06, .08), (.08, .11))))
def checks():
    R = pd.read_pickle(os.path.join(WORK, "radio.pkl")); say("CHECKS"); F = pd.read_csv(os.path.join(EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv")); d = abs(found(F.S_bf / 1000, F.W_50, F.rms_beam) - F.completeness); ok = np.nanpercentile(d, 90) < .02; say(f"   {'PASS' if ok else 'FAIL'} (b) FASHI's formula against its listed column, {len(F)} sources: within 0.02 for {np.mean(d < .02):.3f} of them, 9 of 10 within {np.nanpercentile(d, 90):.4f}")
    A = np.c_[np.ones(5000), np.random.default_rng(1).normal(size=(5000, 2))]; y = A @ [1, .5, -.3] + np.random.default_rng(2).standard_t(2, 5000) * .3; from scipy.optimize import linprog; n = 5000; lp = linprog(np.r_[np.zeros(6), np.ones(2 * n)], A_eq=np.c_[A, -A, np.eye(n), -np.eye(n)], b_eq=y, method="highs").x; say(f"   the fit by least absolute misses against a linear program: largest difference {abs(lp[:3] - lp[3:6] - lad(A, y, np.ones(n))).max():.1e}")
    good = True
    def spread(M): M = M[M.snb >= LINE8]; a, b = M.msk.values - 10, M.lmhi.values - 9.6; A = np.c_[np.ones(len(M)), a, b, a * a, a * b, b * b]; w = M.wt.values; r = M.lvk.values - A @ lad(A, M.lvk.values, w); return 1.4826 * wmed(abs(r), w)
    say(f"   spread of log speed about a smooth surface in the two masses, real unused discs: {spread(inrange(R[R.tel == 'F'])):.3f} (no a0 enters)")
    for la, sc, fl, vote in ((-10.25, .05, FLOOR, 1), (-10.25, .06, FLOOR, 1), (-10.0, .06, FLOOR, 1), (-10.25, .10, FLOOR, 0), (-10.25, .10, 1e-4, 0)):
        q = []
        for s in range(6):
            M = inrange(sky(R, la, np.random.default_rng(100 + s), scat=sc)); M["wt"] = 1 / np.maximum(M.comp, fl); a, b = fall(M, False, False, 0, 0), fall(M, draws=0); q.append((a["a"] - la, a["fall"], b["a"] - la, b["fall"], b["n"] / a["n"]))
        q = np.array(q); m, e = q.mean(0), q.std(0, ddof=1); ok = abs(m[2]) < .03 and abs(m[3]) < .05; good &= ok or not vote; say(f"   {'PASS' if ok else 'FAIL'} (a) six made-up surveys, a0 {u10(la):.3f}, own scatter of speeds {sc:.2f}{'' if vote else ', twice the real one'}, {'floor 0.05' if fl == FLOOR else 'no floor'}: as found a0 {m[0]:+.3f} ({e[0]:.3f}), fall {m[1]:+.3f} ({e[1]:.3f}); after the recipe a0 {m[2]:+.3f} ({e[2]:.3f}), fall {m[3]:+.3f} ({e[3]:.3f}); share kept {m[4]:.2f}")
    for lt, st in (("frozen", json.load(open(os.path.join(PLG, "BLIND", "b_plg1.json")))["A"]), ("both", json.load(open(os.path.join(PLG, "BLIND", "b_plg1_follow.json")))["both"])):
        q, _ = plg1(fn("unchanged"), lt)["partA"](); df = max(abs(q["d"] - st["d"]), abs(q["dclimb"] - st["dclimb"]), abs(q["gas_slope"] - st["gas_slope"]), *(abs(q["e"][k] - st["e"][k]) for k in q["e"])); ok = df < 1e-3 and q["word"] == st["word"]; good &= ok; say(f"   {'PASS' if ok else 'FAIL'} (c) PLG1's second program on the unchanged list, light {lt}: word {q['word']}, largest difference of lines and errors from the stored ones {df:.1e}")
    say(f"   {'ALL CHECKS WITH A VOTE PASS' if good else 'A CHECK FAILED'}")
def fword(f1, f2): return "EXPLAINED" if abs(f2["fall"]) <= .10 or abs(f2["fall"]) < 2 * f2["efall"] else "NOT EXPLAINED" if f2["fall"] / f1["fall"] > .5 else "PARTLY"
def f4word(o): return "GONE" if o["d"] < 2 * o["e"] or o["d"] < .05 else "HALVED" if o["d"] < .07 else "STANDS"
def frow(t, o): say(f"   {t:62s} {o['n']:6d}  a0 {u10(o['a']):.3f} ({o['ea']:.3f} dex)  fall {o['fall']:+.3f} +- {o['efall']:.3f}")
def prow(t, o): say(f"   {t:62s} {o['num']:3d}  W {u10(o['W']):.3f}  N {u10(o['N']):.3f}  discs {o['d']:+.3f} +- {o['e']:.3f}  {f4word(o):7s} whole {o['whole']:+.3f} +- {o['ewhole']:.3f}  look-alikes at {o['far']:.0f} Mpc")
def test1():
    A = pd.read_pickle(os.path.join(WORK, "radio.pkl")); old = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); P = A.k.isin(old.k[old.kind == "radio"]); U0 = A[~P & (A.tel == "F")]; U = inrange(U0); say(f"TEST 1: FASHI's discs not in PLG1's list {len(U0)}; star mass 9.3 to 11.2 and 30 Mpc or more {len(U)}; middle distance {U.D.median():.0f} Mpc")
    f1 = fall(U, False, False, 0); f2 = fall(U); frow("F1 as found", f1); frow("F2 after the recipe", f2); d = f2["a"] - f1["a"]; e = np.hypot(f1["ea"], f2["ea"])
    there = f1["fall"] < -.15 and f1["fall"] < -3 * f1["efall"]; say(f"   F1: the effect is {'THERE' if there else 'NOT THERE'} ({-f1['fall'] / f1['efall']:.1f} errors); F2: {fword(f1, f2)}; F3: {d:+.3f} dex, error at most {e:.3f}")
    T, T0 = curves(), curves(False); o = discs_part(T, U); prow("F4 W less N, look-alikes from these discs after the recipe", o); say(f"   F4: {f4word(o)}")
    say("   ROWS, fall"); V = {"star masses alone": dict(k=True, weight=False, cut=0), "weights alone": dict(k=False, weight=True, cut=0), "cut alone": dict(k=False, weight=False), "weights and cut": dict(k=False), "recipe, cut at 12": dict(cut=12.)}
    for t, k in V.items(): frow(t, fall(U, **k))
    for t, q in (("recipe, tables 4 and 5 alone", (0,)), ("recipe, tables 13 and 14 alone", (1,))): X = inrange(prepare(A, q)); frow(t, fall(X[X.k.isin(U0.k)]))
    b = U[U.gr < .65]; frow("bluer than 0.65: as found", fall(b, False, False, 0)); frow("bluer than 0.65: recipe", fall(b)); r = U[U.gr >= .65]; frow("redder than 0.65: as found", fall(r, False, False, 0)); frow("redder than 0.65: recipe", fall(r)); X = inrange(A[~P & (A.tel == "A")]); frow("ALFALFA's discs: as found", fall(X, False, False, 0)); frow("ALFALFA's discs: recipe (weight 1)", fall(X))
    q = U[(U.D >= 60)]; frow("beyond 60 Mpc: as found", fall(q, False, False, 0)); frow("beyond 60 Mpc: recipe", fall(q)); X = inrange(A[P]); frow("PLG1's own radio discs, for comparison: as found", fall(X, False, False, 0)); frow("PLG1's own radio discs, for comparison: recipe", fall(X))
    say("   ROWS, STW1's part discs"); prow("these discs as found", discs_part(T0, U, False, False, 0)); prow("star masses alone", discs_part(T, U, True, False, 0)); prow("weights alone", discs_part(T0, U, False, True, 0)); prow("cut alone", discs_part(T0, U, False, False)); prow("weights and cut", discs_part(T0, U, False)); prow("recipe, cut at 12", discs_part(T, U, cut=12.)); prow("recipe, FASHI's distances as on 70", discs_part(T, U, h=70.)); prow("recipe, 120 look-alikes", discs_part(T, U, near=120)); b = U[U.gr < .65]; prow("recipe, look-alikes bluer than 0.65", discs_part(T, b)); prow("recipe, look-alikes from PLG1's own radio discs", discs_part(T, inrange(A[P]))); prow("recipe, eight discs without sb26 light left out", discs_part(T[~T.total].reset_index(drop=True), U)); X = pd.concat([U, inrange(A[P])], ignore_index=True); prow("recipe, look-alikes from both together", discs_part(T, X)); prow("recipe, SPARC alone", discs_part(T[T.part == "SPARC"].reset_index(drop=True), U)); prow("recipe, the others alone", discs_part(T[T.part != "SPARC"].reset_index(drop=True), U))
def after():
    R = pd.read_pickle(os.path.join(WORK, "radio.pkl")); old = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); P = R.k.isin(old.k[old.kind == "radio"]); U = inrange(R[~P & (R.tel == "F")])
    say("AFTER THE READING, no vote: what the rest of the fall in test 1 depends on")
    def full(R,k=True,weight=True,cut=8.,sq=False,draws=100,floor=None):
        R=R[R.snb>=cut] if cut else R; y,g,ms,hi=pulls(R,k); w=(1/np.maximum(R.comp.values,floor) if floor else R.wt.values) if weight else np.ones(len(R)); t=root(y,g); a=wmed(t,w); q=a+np.clip(t-a,-1.5,1.5); m,h=ms-10.2,hi-9.8; A=np.c_[np.ones(len(R)),m,h]
        if sq: A=np.c_[A,m*m,m*h,h*h]
        A=np.c_[A,L(R.D.values)-2.1]; rng=np.random.default_rng(3); e=[lad(A,q,w*np.bincount(rng.integers(0,len(R),len(R)),minlength=len(R)))[-1] for _ in range(draws)]; return len(R),lad(A,q,w)[-1],np.std(e,ddof=1),float(np.mean(t-a<-1.5))
    def p(t,*a): say(f"   {t:60s} {a[0]:6d}  fall {a[1]:+.3f} +- {a[2]:.3f}  held at -1.5: {a[3]:.3f}")
    p("recipe",*full(U)); p("second-order terms in the two masses",*full(U,sq=True)); p("no floor under the completeness",*full(U,floor=1e-4))
    for c in (10.,12.,15.,20.): p(f"recipe, cut at {c:.0f}",*full(U,cut=c)); p(f"   the same, weights 1",*full(U,cut=c,weight=False))
    for a,b in ((9.3,9.8),(9.8,10.3),(10.3,10.7),(10.7,11.2)): q=U[(U.msk>=a)&(U.msk<b)]; p(f"star mass {a} to {b}: recipe",*full(q)); p("   bluer than 0.65",*full(q[q.gr<.65]))
    M=inrange(sky(R,-10.15,np.random.default_rng(7),scat=.05)); p("one made-up survey, recipe",*full(M)); p("   its discs redder than 0.65",*full(M[M.gr>=.65])); p("   its second-order fit",*full(M,sq=True))
    K = R.table.isin(["T1", "T2"]).values; say(f"   lowest signal to noise of FASHI's lines by part of the table: F {R.snr[(R.set == 'F')].min():.1f}, N {R.snr[(R.set == 'N')].min():.1f}, KMP3's {R.snr[K & (R.tel == 'F').values].min():.1f}: KMP3's {(K & (R.tel == 'F').values).sum()} lines were taken from 10 up, so a cut at 8 is not enough for them")
    V = U.copy(); V["snb"] = V.snb - np.where(V.table.isin(["T1", "T2"]), 2., 0.) ; o = fall(V); frow("recipe, each part cut at its own line, 8 or 10", o); say(f"      by the page's rule for F2 this would be {fword(dict(fall=-1.), o)}"); q = V[~V.table.isin(["T1", "T2"])]; frow("recipe, KMP3's lines left out", fall(q)); frow("recipe, cut at 10 for all", fall(U, cut=10.)); T = curves(); prow("F4, each part cut at its own line", discs_part(T, V)); prow("F4, cut at 10 for all", discs_part(T, U, cut=10.)); prow("F4, cut at 15", discs_part(T, U, cut=15.))
def test2(light, which):
    say(f"TEST 2, light {light}, {which}")
    if which in ("main", "rows"):
        for v in ("unchanged", "corrected") if which == "main" else [q for q in VAR if q not in ("unchanged", "corrected")]:
            g = plg1(fn(v), light); q, _ = g["partA"](); say(line(v, q, len(g["D"])))
            if which == "main": say("      errors L2: " + ", ".join(f"{a} {b:.3f}" for a, b in q["errs"]["L2"].items()) + "; climb of the speeds alone: " + ", ".join(f"{n} {g['climb'](g['VOBS'], g['own_v2'](), g['mb_of'](), (k,))[0]:+.3f}" for n, k in zip(("radio", "DESI"), g["KINDS"])) + f"; a0 of speeds radio, DESI {q['a0_spin_radio_DESI'][0] * 1e10:.3f}, {q['a0_spin_radio_DESI'][1] * 1e10:.3f}")
    else:
        g = plg1(fn("corrected"), light)
        for k, c in g["ROWS"].items(): q, _ = g["partA"](c); say(line("corrected, " + k, q, len(g["D"])))
def join():
    o = []
    for n in ("lists", "checks", "test1", "after", "test2_frozen_main", "test2_frozen_rows", "test2_both_main", "test2_both_rows", "test2_frozen_plg1rows", "test2_both_plg1rows"): o.append(open(os.path.join(WORK, f"part_{n}.txt")).read())
    open(os.path.join(HERE, "b_stw1_a1.out"), "w").write("\n".join(o) + "\n" + END + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]; globals()[a[0]](*a[1:])
    if a[0] != "join": open(os.path.join(WORK, "part_" + "_".join(a) + ".txt"), "w").write("\n".join(OUT) + "\n")
