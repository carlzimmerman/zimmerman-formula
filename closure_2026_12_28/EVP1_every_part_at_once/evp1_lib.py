"""EVP1 library: one formula for all rule sets, graded on parts 1 to 8 and 19 (FROZEN_CRITERIA.md). Graders are the record's, read only.
A rule set P: X0 (supply at 1e10 Msun; inf = no limit; 0 = no calm part), a, b, s0, k, p, reads (the law reads the free part), w (gas weight in the law), q (flat share in the Milky Way).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
for v_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v_] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
for d_ in ("closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share", "closure_2026_12_22/GSH1_gas_share_of_equal_discs", "closure_2026_12_24/HBM4_second_program"): sys.path.insert(0, os.path.join(REPO, d_))
with contextlib.redirect_stdout(io.StringIO()): import nwt33_lib as L, gsh1 as G1
FEET = L.FEET; GK = 4.30091e-6; AK = {f: L.A0[f] * L.KPC / 1e6 for f in FEET}      # a0 in (km/s)^2 per kpc
LAW = lambda g, a: .5 * g + np.sqrt(.25 * g * g + a * g); TOP = 5.41 / 6.41 / .011      # cold per ordinary matter in galaxies if ALL cold stuff sat in galaxies: stars and cold gas are 0.011 of all matter (OVL1)
LINE = dict(p1=.0660, p7=73.68); NAMES = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19", "p1b"]
WORDS = dict(p1="spin of 153 galaxies", p1b="gas-rich dwarfs with curves", p2="gas-rich against star-rich discs", p3="gas-rich ultra-diffuse galaxies", p4="AGC 114905", p5="light inside 0.3 Mpc", p6="light 0.3 to 1 Mpc, our lone galaxies", p7="light to 2.7 Mpc as printed (gate G11a)", p8="Milky Way", p19="the cosmic amount")
base = dict(X0=np.inf, a=0., b=0., s0=0., k=0., p=1., reads=0, w=1., q=1.)
def share(M, tab=((8.5, .3), (9.5, .5), (10.5, .8), (11.5, .92))): x, y = zip(*tab); return np.interp(np.log10(M), x, y)      # stars over stars and gas, lenses of all kinds (an approximation, varied in a row)
def supply(M, s, P):
    """cold charge per ordinary mass; floor (added after the criteria, no vote): a galaxy that only ever LOST ordinary matter can not have less than the universe's 5.41"""
    if not np.isfinite(P["X0"]): return np.inf
    X = P["X0"] * (M / 1e10) ** P["a"] * (2 * np.maximum(s, 1e-3)) ** P["b"]; return np.maximum(X, P["floor"]) if P.get("floor") and P["X0"] > 0 else X
_v = {}
def free(M, r, P, z=0.):
    """free cold mass inside r (kpc) of a galaxy of ordinary mass M"""
    if P["s0"] == 0: return 0. * r * M
    H = L.lump_gal(M); c, R = L.pars(H, z); v = np.sqrt(2 * L.G * H * L.MSUN / (R * L.KPC) * c * c / (1 + c) / L.mn(c)) / 1e3; return np.minimum(P["s0"] * (v / 500.) ** -P["k"], 1.) * L.COLDF * H * L.mn(np.minimum(r / (P["p"] * R), 1.) * c) / L.mn(c)
def pull(gs, gg, M, s, r, P, a0, z=0.):
    """whole pull, (km/s)^2 per kpc; gs, gg: Newton's pull of stars and of gas"""
    gb = gs + gg; f = GK * free(M, r, P, z) / r ** 2; rd = gs + P["w"] * gg + (f if P["reads"] else 0.); E = LAW(rd, a0) - rd if P["X0"] > 0 else 0. * rd; X = supply(M, s, P)
    return gb + f + (np.minimum(E, GK * X * M / r ** 2) if np.any(np.isfinite(X)) else E)
# ---- part 1: SPARC
S_ = L.S_; UPS = np.asarray(L.T10.N["UPS"], float); CV = L.KPC / 1e6      # m/s^2 to (km/s)^2 per kpc
_i, _j = 0, len(UPS) - 1; _u = UPS[None]; GAS = np.maximum((S_["GB"][:, [_i]] * UPS[_j] - S_["GB"][:, [_j]] * UPS[_i]) / (UPS[_j] - UPS[_i]), 0.) * CV; MGAS = np.maximum((S_["Mb"][:, [_i]] * UPS[_j] - S_["Mb"][:, [_j]] * UPS[_i]) / (UPS[_j] - UPS[_i]), 1e3)
GBK = S_["GB"] * CV; GAS = np.minimum(GAS, GBK); GST = GBK - GAS; SSH = np.clip(1 - MGAS / S_["Mb"], .01, 1.); R1 = S_["R"][:, None]
def part1(P, f, mult=1., GO=None, sl=slice(None)):
    """the record's own scatter (nwt33_lib.rms_disc), each galaxy at its best star mass; sl: every so many-th star mass, for the search only"""
    q = lambda x: x[:, sl]; g = pull(q(GST) * mult, q(GAS if GAS.shape[1] > 1 else GAS * np.ones(len(UPS))) * mult, q(S_["Mb"]) * mult, q(SSH), R1, P, AK[f]); W, A = q(S_["W"]), q(S_["A0"]); r = np.where(W > 0, (S_["GO"] if GO is None else GO)[:, None] - np.log10(g / CV), 0.)
    a2 = np.add.reduceat(W * r * r, S_["i0"], 0); k = np.argmin(np.where(A > 0, a2 / np.maximum(A, 1e-300), 1e9), 1); i = np.arange(len(k)); return float(math.sqrt(a2[i, k].sum() / A[i, k].sum()))
# ---- row 1b (addendum A1): gas-rich galaxies with rotation curves, last measured point
K5 = int(np.argmin(abs(np.log10(UPS / .5)))); LAST = np.r_[S_["i0"][1:], len(S_["R"])] - 1; _q = L.GALS; _g = lambda k: np.array([q["meta"][k] for q in _q], float); _I, _LN = np.radians(_g("Inc")), math.log(10)
EB = np.sqrt((2 * np.array([q["eV"][-1] / q["Vobs"][-1] for q in _q]) / _LN) ** 2 + (2 * np.radians(_g("eInc")) / np.tan(_I) / _LN) ** 2 + (_g("eD") / _g("D") / _LN) ** 2 + .06 ** 2); SB = SSH[LAST, K5]; UB = (SB < .35) & (np.degrees(_I) >= 30); LB = LAST[UB]; EB = EB[UB]; NB = [q["name"] for q, u in zip(_q, UB) if u]
def part1b(P, f, GO=None):
    """miss of each galaxy (dex), weighted mean, its error, galaxies faster by over 2 errors"""
    g = pull(GST[LB, K5], GAS[LB, 0], S_["Mb"][LB, K5], SSH[LB, K5], S_["R"][LB], P, AK[f]); m = (S_["GO"] if GO is None else GO)[LB] - np.log10(g / CV); w = EB ** -2; a = float((w * m).sum() / w.sum()); x = float((w * (m - a) ** 2).sum() / (len(m) - 1)); return m, a, math.hypot(math.sqrt(max(x, 1) / w.sum()), .05), int((m > 2 * EB).sum())
# ---- part 2: GSH1
T2 = G1.sample(); T2G = dict(gs=1.12 * GK * 10 ** T2["ms"] / T2["r"] ** 2, gg=1.28 * GK * 10 ** T2["mg"] / T2["r"] ** 2, M=10 ** T2["ms"] + 10 ** T2["mg"]); T2G["s"] = 10 ** T2["ms"] / T2G["M"]
with open(os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs", "gsh1.json")) as h_: ST2 = json.load(h_)
Y2 = {f: T2["v"] - G1.fore(dict(T2), "law", G1.P.A0[f]) for f in FEET}; E2 = {f: ST2[f]["models"]["law"]["err"] for f in FEET}
def _row(y, x, mb, step=.25, need=20):
    """GSH1's slope as one weighted sum of the misses, its robust weights held where the law's own misses put them (search only)"""
    j = np.floor((mb - 9) / step).astype(int); j -= j.min(); n = np.bincount(j); k = n[j] >= need; w0 = np.ones(k.sum()); y, x, j, m = y[k], x[k], j[k], mb[k]; w = w0.copy(); p = np.zeros(2)
    for _ in range(25): c = np.maximum(np.bincount(j, w), 1e-12); q = lambda a: a - (np.bincount(j, w * a) / c)[j]; A = np.stack([q(x), q(m)], 1); H = np.linalg.solve((A.T * w) @ A, A.T * w); new = H @ q(y); r = q(y) - A @ new; sc = 1.4826 * np.median(abs(r)); w1 = w; w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
    h = H[0]; o = np.zeros(len(k)); o[k] = h - w1 * (np.bincount(j, h) / c)[j]; return o
H2 = {f: _row(Y2[f], T2["x"], T2["mb"]) for f in FEET}
def part2(P, f, y=None, fast=False):
    g = pull(T2G["gs"], T2G["gg"], T2G["M"], T2G["s"], T2["r"], P, AK[f]); l = LAW(T2G["gs"] + T2G["gg"], AK[f]); d = (Y2[f] if y is None else y) - .5 * np.log10(g / l); return float(H2[f] @ d) if fast else G1.beta(d, T2["x"], T2["mb"])
# ---- parts 3 and 4: gas-rich ultra-diffuse galaxies
_c = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_24", "HBM4_second_program"))
with contextlib.redirect_stdout(io.StringIO()): import load as LD; U = LD.load()
os.chdir(_c); D3 = dict(canonical=(-.318, .082), alt=(-.357, .082)); D4 = dict(canonical=(-.719, .13), alt=(-.758, .13)); AGC = dict(M=1.42e9, s=.092, r=10.)
def off(P, f, M, s, r): gn = GK * M / r ** 2; return np.log10(pull(gn * s, gn * (1 - s), M, s, r, P, AK[f]) / LAW(gn, AK[f]))
U["AC"] = {k: np.concatenate([np.asarray(U["A"][k], float), np.asarray(U["C"][k], float)]) for k in ("Mb", "Ms", "R")}      # HBM5's joint number is for both samples, 143 galaxies
def part3(P, f, k="AC"): u = U[k]; return float(np.mean(off(P, f, u["Mb"], u["Ms"] / u["Mb"], u["R"])))
def part4(P, f): return float(off(P, f, *[np.array([AGC[k]]) for k in ("M", "s", "r")])[0])
# ---- parts 5, 6, 7: light
LI = json.load(open(os.path.join(HERE, "evp1_light.json"))); NODE = 10 ** np.array(LI["LGM"]); EDGE = np.array(LI["EDGE"]); RE = {f: {k: np.array(v) for k, v in LI["feet"][f]["resp"].items()} for f in FEET}; RL = np.maximum(L.RG, 1e-9) * 1e3
IN = np.isin(np.arange(60) % 15, np.where(L.RR <= .3)[0]); IN = np.where(IN)[0]; PI = np.linalg.inv(L.COV[np.ix_(IN, IN)])
def extra(M, r, P, f, z=0., tab=None): s = share(M, tab) if tab else share(M); gn = GK * M / r ** 2; return (pull(gn * s, gn * (1 - s), M, s, r, P, AK[f], z) - gn) * r ** 2 / GK
def lone(P, f, tab=None):
    """near height (sets 0 and 1), near and far (set 0) of the light, over the law's own"""
    e = extra(NODE[:, None], EDGE[None], P, f, .03, tab) / NODE[:, None]; e = np.c_[1 + e[:, 0], np.diff(e, axis=1)]; return [float((RE[f][k] * e).sum()) for k in ("near01", "near0", "far0")]
_R = {f: np.ascontiguousarray(np.moveaxis(L.RESP[f], 1, 0).reshape(60, -1)) for f in FEET}
NC = 10; RC = RL[NC - 1::NC]      # the search sums the light in 300 wide shells, each answering as the law's own mass in it does
def _coarse(f): d = np.diff(extra(L.LMB[:, None], RL[None], base, f, .3), prepend=0., axis=1); q = lambda x: x.reshape(*x.shape[:-1], -1, NC).sum(-1); w = q(d); w = np.where(abs(w) > 0, w, 1e-300); return (q(_R[f].reshape(60, *d.shape) * d[None]) / w[None]).reshape(60, -1)
_RC = {f: np.ascontiguousarray(_coarse(f)) for f in FEET}
def light(P, f, tab=None, fast=False): R, G = (_RC[f], RC) if fast else (_R[f], RL); return L.RESP[f + "0"][False] + R @ np.diff(extra(L.LMB[:, None], G[None], P, f, .3, tab), prepend=0., axis=1).ravel()
OBS = {f: dict(near=LI["feet"][f]["near"], far=LI["feet"][f]["far"], cov=np.array(LI["feet"][f]["cov"]), h=LI["feet"][f]["height"], eh=LI["feet"][f]["eheight"]) for f in FEET}
# ---- part 8: MWF1's fits on a grid of flat share and free mass
MW = json.load(open(os.path.join(HERE, "evp1_milky.json"))); FG = np.log10(np.array(MW["F"]) + 1e9); MWI = {}
for f in FEET: q = [r for r in MW["fits"] if r["foot"] == f]; A = np.array([[r["chi2"], max(map(abs, r["dV"])), max(map(abs, r["t"][:4]))] for r in q]).reshape(len(MW["Q"]), len(MW["F"]), 3); MWI[f] = RGI((MW["Q"], FG), A)
MM = 6.2e10
def part8(P, f):
    """1 = on MWF1's line between STRAINED and FAILS"""
    m = float(free(np.array([MM]), np.array([20.]), P)[0]); r = np.array([20., 50.]); s = .8; gn = GK * MM / r ** 2; g = pull(gn * s, gn * (1 - s), MM, s, r, P, AK[f]); full = pull(gn * s, gn * (1 - s), MM, s, r, dict(P, X0=np.inf), AK[f]); hole = float(np.max((1 - np.sqrt(g / full)) * np.array([211.3 / 3.9, 182.8 / 13.7])))
    c, v, t = MWI[f]((P["q"], np.log10(min(m, MW["F"][-1]) + 1e9))); over = max(0., m / MW["F"][-1] - 1); return float(max(c / 77.9, v / 3, t / 3) + over + max(0., hole - 1) / 3)
_m = np.geomspace(1e7, 1e12, 60); _w = (_m / 5e10) ** -.25 * np.exp(-_m / 5e10) * _m
def part19(P):
    if not np.isfinite(P["X0"]): return 0.      # a law of gravity needs no supply
    X = supply(_m, share(_m), P) if P["X0"] > 0 else 0 * _m; return float((_w * (X + free(_m, 1e9, P) / _m)).sum() / _w.sum())
def grade(P, f, tab=None, raw=False, sky=None, sl=slice(None)):
    """value over its line for each part: 1 or less is met"""
    k = sky or {}; o, v = OBS[f] if not sky else sky["obs"], {}
    v["p1"] = part1(P, f, GO=k.get("GO"), sl=sl); v["p2"] = part2(P, f, k.get("y"), fast=sl != slice(None)); d3, d4 = k.get("d3", D3[f]), k.get("d4", D4[f]); v["p3"] = part3(P, f); v["p4"] = part4(P, f)
    n, a, b = lone(P, f, tab); Q = b / a; c = o["cov"]; zs = (o["far"] - Q * o["near"]) / math.hypot(math.sqrt(c[1, 1] - 2 * Q * c[0, 1] + Q * Q * c[0, 0]), LI["SYS"]); zh = (o["h"] - n) / math.hypot(o["eh"], .12); m = light(P, f, tab, fast=sl != slice(None)); d = k.get("DK", L.DK); w = PI @ m[IN]; nn = float(m[IN] @ w); A = float(w @ d[IN]) / nn; zk = (A - 1) / math.hypot(nn ** -.5, .12); v.update(near=n, shape=Q, zs=zs, zh=zh, A=A, zk=zk); v["p7"] = L.krr(m, k.get("DK"))
    b1 = part1b(P, f, k.get("GO")); v.update(m1b=b1[1], e1b=b1[2], n1b=b1[3])
    g = dict(p1b=max(abs(b1[1]) / (2 * b1[2]), b1[3] / 4), p1=v["p1"] / LINE["p1"], p2=abs(v["p2"]) / (2 * E2[f]), p3=abs(v["p3"] - d3[0]) / (2 * d3[1]), p4=abs(v["p4"] - d4[0]) / (2 * d4[1]), p5=max(abs(zh), abs(zk)) / 2, p6=abs(zs) / 2, p7=v["p7"] / LINE["p7"], p8=part8(P, f), p19=part19(P) / TOP); return (g, v) if raw else g
