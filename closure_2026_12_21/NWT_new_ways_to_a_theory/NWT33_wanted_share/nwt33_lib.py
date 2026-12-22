#!/usr/bin/env python3
"""NWT33 library: rows(keep, footing). The law g^2/(a0 + g) = g_N on baryons only, everywhere, plus kept cold dark energy at its own Newtonian weight:
    M(<r) = law(M_b(<r)) + keep(M_200, r, type) x 0.844 M_200 NFW(<r) / NFW(<R_200).
keep(M200, r, type): kept share inside r (kpc) of the counted lump of mass M200 (Msun); type in TYPES. It gets numpy arrays that broadcast and must return an array (a number is fine).
All graders are the record's, read-only. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; warnings.filterwarnings("ignore", message=".*encountered in matmul")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); PAR = os.path.join(HERE, "..")
for d_ in ("NWT28_halo_budget", "NWT27_either_or"): sys.path.insert(0, os.path.join(PAR, d_))
import nwt33_g13a as G13
with contextlib.redirect_stdout(io.StringIO()): import nwt28_g10a as T10, nwt27_hot as T27
FEET = ("canonical", "alt"); A0 = T10.A0; G, MSUN, KPC = T10.G, T10.MSUN, T10.KPC; COLDF = 5.41 / 6.41; TYPES = ("disc", "milkyway", "lens", "elliptical", "group", "cluster", "cluster_shear")
ZT = dict(disc=0.0, milkyway=0.0, elliptical=0.0, lens=0.3, group=0.02, cluster=0.07, cluster_shear=0.3); CUT = dict(cluster_shear=2.0)
mn = lambda x: np.log1p(x) - x / (1 + x); CNT = json.load(open(os.path.join(HERE, "nwt33_count.json"))); RC = T10.N["rhoc_kpc"]; LGB, LGL = np.array(CNT["gal_lgMb"]), np.array(CNT["gal_lgM200"])
def lump_gal(Mb): Mb = np.asarray(Mb, float); return Mb * 10 ** np.interp(np.log10(Mb), LGB, LGL - LGB)                       # NWT28's budget (a)
def lump_hot(Mgas500, cnt=None): c = cnt or CNT; return 10 ** np.interp(np.log10(Mgas500), c["lgMgas"], c["lgM200"])
def pars(M200, z=0.0):
    """concentration and R200 in kpc (Duffy, h 0.7)"""
    return 5.71 * (np.asarray(M200, float) / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47, (3 * np.asarray(M200, float) / (800 * math.pi * RC(z))) ** (1 / 3)
def lump(M200, r, z=0.0, cut=1.0, coldf=COLDF): c, R = pars(M200, z); return coldf * M200 * mn(np.minimum(r, cut * R) * c / R) / mn(c)
def vesc(M200, kind): c, R = pars(M200, ZT[kind]); return np.sqrt(2 * G * M200 * MSUN / (R * KPC) * c ** 2 / (1 + c) / mn(c)) / 1e3   # km/s, centre, all of M200, cut at R200
def lawM(Mb, r, a0): return 0.5 * Mb + np.sqrt(0.25 * Mb ** 2 + Mb * a0 * (r * KPC) ** 2 / G / MSUN)
def base(Mb, r, foot, law): return lawM(Mb, r, A0[foot]) if law else Mb
def puffed(share, p=1.0):
    """share(M200, type) and a puff p >= 1 -> keep function"""
    def keep(M200, r, kind):
        s = share(M200, kind)
        if p == 1.0: return s * np.ones(np.broadcast(M200, r).shape)
        c, R = pars(M200, ZT[kind]); k = CUT.get(kind, 1.0); x = np.maximum(r, 1e-12) / R; return s * mn(np.minimum(x / p, k) * c) / mn(np.minimum(x, k) * c)
    return keep
def curve(fam, var, a, x0, n, p=1.0):
    """fam F: a / (1 + (x0/x)^n); G: a + (1 - a) / (1 + (x0/x)^n); var v (escape speed, km/s) or M (Msun)"""
    def share(M200, kind): x = vesc(M200, kind) if var == "v" else np.asarray(M200, float); u = 1 / (1 + np.exp(np.clip(n * np.log(x0 / x), -600, 600))); return a * u if fam == "F" else a + (1 - a) * u
    return puffed(share, p)
def ev(keep, M200, r, kind): M200, r = np.broadcast_arrays(np.asarray(M200, float), np.asarray(r, float)); return np.broadcast_to(np.asarray(keep(M200, r, kind), float), M200.shape)
# ------------------------------------------------------------------ SPARC, all points of all galaxies stacked
GALS = T10.GALS; _w = [(np.where(q["OK"], q["W"][:, None], 0.0) * np.ones((1, len(T10.N["UPS"])))) for q in GALS]; S_ = dict(R=np.concatenate([q["R"] for q in GALS]), Rm=np.concatenate([q["Rm"] for q in GALS]), GB=np.concatenate([np.maximum(q["GB"], 0) for q in GALS]), GO=np.log10(np.concatenate([q["GO"] for q in GALS])), W=np.concatenate(_w))
S_["i0"] = np.concatenate([[0], np.cumsum([len(q["R"]) for q in GALS])])[:-1]; S_["Mb"] = np.concatenate([np.repeat(T10.N["Mb_nodes"](q)[None], len(q["R"]), 0) for q in GALS]); S_["L"] = lump_gal(S_["Mb"]); S_["A0"] = np.add.reduceat(S_["W"], S_["i0"], 0)
LAWG = {(f, l): (T10.f_law(S_["GB"], A0[f]) if l else S_["GB"]) for f in FEET for l in (True, False)}; GCOLD = lambda c: G * lump(S_["L"], S_["R"][:, None], coldf=c) * MSUN / S_["Rm"][:, None] ** 2; GC1 = GCOLD(COLDF)
def rms_disc(add, foot, law=True):
    r = S_["GO"][:, None] - np.log10(np.maximum(LAWG[foot, law] + add, 1e-300)); r = np.where(S_["W"] > 0, r, 0.0); a2 = np.add.reduceat(S_["W"] * r * r, S_["i0"], 0); k = np.argmin(a2 / np.maximum(S_["A0"], 1e-300), 1); i = np.arange(len(k)); return float(math.sqrt(a2[i, k].sum() / S_["A0"][i, k].sum()))
# ------------------------------------------------------------------ lenses: NWT14's matrix
Z = np.load(os.path.join(HERE, "cache", "response.npz")); KD = np.load(os.path.join(HERE, "cache", "kids.npz")); RG = Z["RG"]; LGA = Z["lga"]; LMB = 10 ** LGA; IX = Z["IX"]; RR = Z["RR"]; LL = lump_gal(LMB); DK = Z["d"]; COV = Z["COV"]; PK = np.linalg.inv(COV[np.ix_(IX, IX)])
PR = np.linalg.inv(KD["CR"][np.ix_(IX, IX)]) * float(KD["hart"]); INN = [np.isin(IX, KD["INNER"][b]) for b in range(4)]; PIN = [np.linalg.inv(KD["CR"][np.ix_(IX[i], IX[i])]) for i in INN]; RESP = {}
for q_, f in enumerate(FEET):
    R60 = np.zeros((len(LGA), 60, len(RG))); ia = lambda v: int(np.argmin(abs(LGA - round(float(v), 4))))
    for k, l in enumerate(Z["lgl"]): R60[ia(l)] += (Z["WL"][k][:, None, None] * Z["L15"][None]).reshape(60, -1)
    for k, l in enumerate(Z["lgn"]): R60[ia(l)] += Z["NBA"][q_, k].reshape(60, -1)
    for b in range(4): R60[ia(Z["HM"][b]), 15 * b:15 * b + 15] += Z["HOST"][b]
    RESP[f] = R60; RESP[f + "0"] = {l: Z["PTA"][q_].reshape(60) + sum(R60[a] @ np.diff(base(LMB[a], RG * 1e3, f, l) * np.ones(len(RG)), prepend=0.0) for a in range(len(LGA))) for l in (True, False)}
LUMPL = np.array([lump(M, RG * 1e3, 0.3, coldf=1.0) for M in LL])
def lens_vec(add, foot, law=True): return RESP[foot + "0"][law] + np.einsum("aik,ak->i", RESP[foot], np.diff(add, prepend=0.0, axis=1))
def krr(m, d=None): r = ((DK if d is None else d) - m)[IX]; return float(r @ PK @ r)
def raw(m):
    u, d = m[IX], KD["dR"][IX]; L = np.array([(u[i] @ P @ d[i]) / (u[i] @ P @ u[i]) for i, P in zip(INN, PIN)]); t = d - L[IX // 15] * u; return float(t @ PR @ t), L
# ------------------------------------------------------------------ groups, X-COP, ellipticals
GRP = T27.GRP; 
def grp_model(q, r25, s, keep, foot, law, cnt=None):
    st = T27.kvm(q["M5"]); Mb = (q["g25"] + s * st) if r25 else q["g5"] + st * max(1.0, s); r = q["R25"] if r25 else q["R5"]; M = lump_hot(q["g5"], cnt); return float(base(Mb, r, foot, law) + ev(keep, M, r, "group") * lump(M, r, q["z"])), Mb, r, M
def grp_E(keep, foot, law=True, r25=True, s=0.75, low=0.0, b=0.0, cnt=None): return {q["name"]: math.log10((q["M25"] if r25 else q["M5"]) * (1 - low) / (1 - b) / grp_model(q, r25, s, keep, foot, law, cnt)[0]) for q in GRP}
def groups(keep, foot, law=True, r25=True, b=0.0, cnt=None, mult=1.0): B, w = T27.gline(lambda s=0.75, low=0.0: {k: v + math.log10(mult) for k, v in grp_E(keep, foot, law, r25, s, low, b, cnt).items()}); m, e = B["s 0.75"]; return dict(median=m, err=e, brackets=B, word=w, ok=w == "FOLLOW", excess=max(0.0, abs(m) - max(0.10, 2 * e)) / 0.10 + (0.0 if w == "FOLLOW" else 1e-3))
XC, XS = T27.XC, T27.XS
def xcop(keep, foot, law=True, b=0.0, cnt=None, mult=1.0):
    o = []
    for p in XC: q = XS[p["name"]]; M = lump_hot(q["g5"], cnt); r = p["r_kpc"]; o.append(math.log10(mult * p["M_obs"] / (1 - b) / float(base(p["M_b"], r, foot, law) + ev(keep, M, r, "cluster") * lump(M, r, q["z"]))))
    return np.array(o)
# ------------------------------------------------------------------ Milky Way: the published-curve rule of G12, form B's curve replaced
_MW = {}
def mw():
    if _MW: return _MW
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")); os.environ.pop("DIAG_RMAX", None)
    with contextlib.redirect_stdout(io.StringIO()): import g12_rule as R
    S, C = R.S, R.C; _MW.update(R=R, S=S, C=C, orig=S.curve_at_s, band=S.band, Mb=np.array([float(C.LF.baryon_profile(S.d, v)(60.0)) for v in R.MW.VAR]), pub=R.published(), rq=dict(C.LF.SCAL)); return _MW
def mw_V(V, r, k, keep, foot, law):
    """circular speed (km/s) at r kpc: V = form B's sealed round-cold curve = the law on the disc's own pull; without the law that pull is g^2/(a0 + g)"""
    if not law: g = (V * 1e3) ** 2 / (r * KPC); V = np.sqrt(g * g / (A0[foot] + g) * r * KPC) / 1e3
    M = lump_gal(mw()["Mb"][k]); return np.sqrt(V ** 2 + G * ev(keep, M, r, "milkyway") * lump(M, r) * MSUN / (r * KPC) / 1e6)
def milkyway(keep, foot, law=True):
    q = mw(); R, S = q["R"], q["S"]; n = len(q["Mb"])
    def cs(model, ft): c = q["orig"](model, ft); return c if model != "RMv" else np.array([mw_V(c[k], S.Rc, k, keep, ft, law) for k in range(n)])
    def bd(model, ft, name):
        lo, hi, a = q["band"](model, ft, name)
        if model != "RMv" or name not in q["rq"]: return lo, hi, a
        a = np.array([mw_V(a[k], np.array(q["rq"][name]), k, keep, ft, law) for k in range(n)], float); return float(a.min()), float(a.max()), a
    try:
        S.curve_at_s, S.band = cs, bd; [x.seen.clear() for x in (R.gate, R.votes)]; w, rows = R.word(q["pub"], foot); C_ = cs("RMv", foot); V = [[float(np.interp(r, S.Rc, c)) for r in (8.122, 20.0)] for c in C_]
    finally: del S.curve_at_s, S.band; [x.seen.clear() for x in (R.gate, R.votes)]
    return dict(word=w, ok=w != "FAILS", against=[f"{r}: {i}" for r, v in rows.items() for i, x, y in v if x == "against"], V=V, votes={r: [x for _, x, _ in v] for r, v in rows.items()})
# ------------------------------------------------------------------ G13a in the harness itself
def g13a_table(keep):
    c = [pars(10 ** l, 0.3)[1] for l in G13.GM]; return np.array([ev(keep, 10 ** l, 10 ** np.array(G13.GX) * R, "cluster_shear") for l, R in zip(G13.GM, c)])
def g13a(keep, foot, law=True, cnt=None, mult=1.0):
    t = g13a_table(keep); O = G13.run_table({f: t for f in FEET}, law, count=cnt); o = {}
    for h in ("h0672", "h0686"): v = O["keys"][foot][h]["G-OUT-M3"]; o[h] = (v["meas"] * mult - v["pred"]) / (v["s"] * mult)
    return dict(Z=o, ok=all(abs(z) <= 2 for z in o.values()), all_keys={h: {k: v["Z"] for k, v in O["keys"][foot][h].items()} for h in o})
def rows(keep, footing, law=True, b=0.0, cnt=None, mult=1.0, shear=True):
    """every row at one keep function. b = hydrostatic masses taken b too low; mult multiplies the observed cluster and group masses (MUTATE); shear=False skips G13a's harness run (about 40 s, cached by content)"""
    r = {}; x = rms_disc(ev(keep, S_["L"], S_["R"][:, None], "disc") * GC1, footing, law); r["G10a"] = dict(value=x, line=0.0660, ok=x <= 0.0660, excess=max(0, x / 0.0660 - 1))
    m = lens_vec(ev(keep, LL[:, None], np.maximum(RG, 1e-9)[None] * 1e3, "lens") * COLDF * LUMPL, footing, law); c = krr(m); rw, lv = raw(m); r["G11a"] = dict(value=c, line=73.68, ok=c <= 73.68, excess=max(0, c / 73.68 - 1), raw_D7=rw, raw_line=68.71)
    y = xcop(keep, footing, law, b, cnt, mult); r["XCOP"] = dict(value=float(y.mean()), line=0.05, ok=abs(y.mean()) <= 0.05, excess=max(0, abs(y.mean()) / 0.05 - 1), rms=float(np.sqrt((y ** 2).mean())))
    for k, a in (("groups_R2500", True), ("groups_R500", False)): g = groups(keep, footing, law, a, b, cnt, mult); r[k] = dict(g, value=g["median"], beside=not a)
    if shear: g = g13a(keep, footing, law, cnt, mult); z = max(abs(v) for v in g["Z"].values()); r["G13a"] = dict(g, value=[g["Z"]["h0672"], g["Z"]["h0686"]], line=2.0, excess=max(0, z / 2 - 1))
    g = milkyway(keep, footing, law); r["MW"] = dict(g, value=g["word"], excess=0.0 if g["ok"] else 1.0); r["failed"] = [k for k in ("G10a", "G11a", "XCOP", "groups_R2500", "G13a", "MW") if k in r and not r[k]["ok"]]; return r
def show(r):
    g = r["groups_R2500"]; h = r["groups_R500"]; z = r.get("G13a", dict(value=[float("nan")] * 2))["value"]; t = lambda k: "" if r[k]["ok"] else "*"
    return f"G10a {r['G10a']['value']:.4f}{t('G10a')} | G11a {r['G11a']['value']:.1f}{t('G11a')} (raw D7 {r['G11a']['raw_D7']:.1f}) | X-COP {r['XCOP']['value']:+.3f}{t('XCOP')} | groups R2500 {g['median']:+.3f} +- {g['err']:.3f} {g['word']}{t('groups_R2500')}, R500 {h['median']:+.3f} +- {h['err']:.3f} {h['word']} | G13a {z[0]:+.2f}, {z[1]:+.2f}{t('G13a') if 'G13a' in r else ''} | MW {r['MW']['word']} V20 {r['MW']['V'][2][1]:.0f}{t('MW')} | fails {len(r['failed'])}"
if __name__ == "__main__":
    print("rows(keep, footing) called with keep = 0 and keep = 1")
    for f in FEET:
        for k in (0.0, 1.0): print(f"[{f}] keep = {k:.0f}: " + show(rows(lambda M, r, t, k=k: k, f)), flush=True)
