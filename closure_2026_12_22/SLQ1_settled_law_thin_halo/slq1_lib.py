#!/usr/bin/env python3
"""SLQ1 library (FROZEN_CRITERIA.md, committed alone first): the amounts, the places of the missing cold component, the law read from settled matter with a reach.
Graders are NWT33's and ALL17's, read-only; NWT33's folder is used through a scratch mirror (_external_data/slq1/m, links plus a copy) because its G13a harness writes files. Mirror: see DEPARTURES.md.
Units: Msun, kpc. MUTATE (argument): a0 doubled. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); EXT = os.path.join(REPO, "_external_data", "slq1"); MUT = "MUTATE" in sys.argv
D22 = os.path.join(REPO, "closure_2026_12_22"); os.environ["NWT33_DIR"] = os.path.join(EXT, "m", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share")
sys.path.insert(0, os.path.join(D22, "ALL17_one_candidate"))
import all17_lib as A
L = A.L; FEET = ("canonical", "alt"); A0 = {f: L.A0[f] * (2.0 if MUT else 1.0) for f in FEET}; mn = L.mn; CF = L.COLDF; NAMES = {"canonical": ("A1", "A2L", "A2M", "A3", "A0", "AF", "AX"), "alt": ("A1", "A2L", "A3", "A0", "AF", "AX")}
REACH = {"canonical": (75, 500, 1000, 3000), "alt": (50, 500, 1000, 3000)}; RSUN = L.G * L.MSUN / L.KPC ** 2           # pull of 1 Msun at 1 kpc
def extra(S, r, f, Re=None):
    """extra mass the law adds inside r for settled mass S(<r); nothing beyond Re"""
    x = -0.5 * S + np.sqrt(0.25 * S * S + S * A0[f] * r * r / RSUN); return x if Re is None else np.where(r <= Re, x, 0.0)
# ---- ordinary matter of a lump
CNT = L.CNT; GB, GL = np.array(CNT["gal_lgMb"]), np.array(CNT["gal_lgM200"]); HG, HM_ = np.array(CNT["lgMgas"]), np.array(CNT["lgM200"])
central = lambda m: (lambda l: 10 ** np.where(l < np.interp(11.3, GB, GL), np.interp(l, GL, GB), 11.3 + 0.35 * (l - np.interp(11.3, GB, GL))))(np.log10(m))      # OVL1's, ovl1_placed.py
sats = lambda m: 0.012 * m * (1 - np.exp(-m / 1e13)); hotgas = lambda m: np.where(np.log10(m) >= HM_[0], 10 ** np.interp(np.log10(m), HM_, HG), 0.0); kstar = lambda M5: 1.7e12 * (M5 / 1e14) ** 0.6
# ---- the liquid (criteria section 6)
NODE = np.arange(-1, 7.01); CLIQ = {"canonical": (204, 146, 199, 45, 1687, 436, 1535, 970, 968), "alt": (200, 152, 185, 46, 1678, 440, 752, 312, 312)}; RL = np.geomspace(3, 6000, 500); RC0 = 136.0; GK = 4.30092e-6
def balance(lc, lr0, Mb):
    """cold mass inside RL for central ln densities lr0 (today's critical density) and ordinary matter Mb (n, 500): d ln rho / dr = - G M / (r^2 c^2)"""
    lr = np.array(lr0, float); Mc = 4 / 3 * math.pi * RL[0] ** 3 * RC0 * np.exp(lr); out = [Mc.copy()]
    for i in range(1, len(RL)):
        c2 = np.exp(2 * np.interp(lr / math.log(10), NODE, lc)); m = 0.5 * (Mb[:, i] + Mb[:, i - 1]) + Mc; lr = np.maximum(lr - GK * m * (RL[i] - RL[i - 1]) / (RL[i] * RL[i - 1]) / c2, -30); Mc = Mc + 4 * math.pi / 3 * (RL[i] ** 3 - RL[i - 1] ** 3) * RC0 * np.exp(lr); out.append(Mc.copy())
    return np.array(out).T
def liquid(f, hot):
    """table of the cold mass inside RL for lumps of 10^GM Msun; hot: ordinary matter = gas + stars, else = the galaxy"""
    g = np.arange(12.8, 16.0, 0.1) if hot else np.arange(7.5, 14.61, 0.1); M = 10 ** g; r = RL[None]
    if hot: gas = 10 ** np.interp(g, HM_, HG); c, R = L.pars(M, 0.07); M5 = 0.65 * M; R5 = 0.65 * R; Mb = gas[:, None] * mn(np.minimum(r / R[:, None], 1) * c[:, None]) / mn(0.65 * c)[:, None] + kstar(M5)[:, None] * mn(np.minimum(r / R[:, None], 0.65) * c[:, None]) / mn(0.65 * c)[:, None]; T = 5.41 * (gas + kstar(M5))
    else: b = 10 ** np.interp(g, GL, GB); x = r / (2.8 * (b[:, None] / 1e10) ** 0.3); Mb = b[:, None] * (1 - (1 + x) * np.exp(-x)); T = 5.41 * b
    lo, hi = np.full(len(g), -25.0), np.full(len(g), 60.0); lc = np.log(CLIQ[f])
    for _ in range(40): mid = 0.5 * (lo + hi); up = balance(lc, mid, Mb)[:, -1] < T; lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    m = balance(lc, 0.5 * (lo + hi), Mb); return g, m, T, m[:, -1] / T
_LQ = {}
def liq(f, hot):
    fn = os.path.join(EXT, f"liquid_{f}_{int(hot)}.npz")
    if (f, hot) not in _LQ:
        if not os.path.exists(fn): g, m, T, q = liquid(f, hot); np.savez(fn, g=g, m=m, T=T, q=q)
        _LQ[f, hot] = dict(np.load(fn))
    return _LQ[f, hot]
def liqM(f, hot, M, r):
    """cold mass inside r of a lump M (broadcast)"""
    q = liq(f, hot); M, r = np.broadcast_arrays(np.asarray(M, float), np.asarray(r, float)); i = np.clip((np.log10(M) - q["g"][0]) / 0.1, 0, len(q["g"]) - 1.001); j = np.clip(np.interp(np.log(np.maximum(r, 1e-9)), np.log(RL), np.arange(500)), 0, 498.999); a, b = i.astype(int), j.astype(int); u, v = i - a, j - b; m = np.log(q["m"])
    o = np.exp((1 - u) * ((1 - v) * m[a, b] + v * m[a, b + 1]) + u * ((1 - v) * m[a + 1, b] + v * m[a + 1, b + 1])); return np.where(r < RL[0], o * (r / RL[0]) ** 3, o)
# ---- share and puff as functions of the lump
def vesc(M, z): c, R = L.pars(M, z); return np.sqrt(2 * L.G * M * L.MSUN / (R * L.KPC) * c ** 2 / (1 + c) / mn(c)) / 1e3
def ax(f, Re): return json.load(open(os.path.join(HERE, "slq1_ax.json")))[f"{f}|{Re}"]
def sp(name, f, M, z, Re=None):
    """share kept and puff"""
    M = np.asarray(M, float); one = np.ones(M.shape); v = vesc(M, z)
    if name == "A0": return 0 * one, one
    if name == "AF": return one, one
    if name == "A1": return A.high(f, v), one
    if name in ("A2L", "A2M"): return A.sp(f, A.pick(f, "lens" if name == "A2L" else "mw")[2], v)
    q = ax(f, Re); t = np.clip(np.log(v / A.V1) / math.log(A.V2 / A.V1), 0, 1); s = np.interp(np.log10(M), q["lgM"], q["s"]); return s + (A.high(f, v) - s) * t, q["p"] + (1 - q["p"]) * t
def env(r, R): return np.clip((r / R - 1) / 4, 0, 1)                                                       # reading N: share of the missing mass inside r, density as r^-2 from R200 to 5 R200
HOT = ("group", "cluster", "cluster_shear")
def keep_of(name, f, place, Re=None, table=None):
    """NWT33's keep function: kept share inside r, so that keep x (counted cold mass inside r) is the cold mass there. table = (share, puff) by hand, for AX"""
    def keep(M, r, kind):
        z = L.ZT[kind]; k = L.CUT.get(kind, 1.0); M, r = np.broadcast_arrays(np.asarray(M, float), np.asarray(r, float)); c, R = L.pars(M, z); x = np.maximum(r, 1e-9) / R; full = CF * M * mn(np.minimum(x, k) * c) / mn(c)
        if name == "A3": m = liqM(f, kind in HOT, M, r); miss = np.maximum(CF * M - liqM(f, kind in HOT, M, 6000.0 + 0 * r), 0)
        else: s, p = sp(name, f, M, z, Re) if table is None else table(M); m = CF * M * s * mn(np.minimum(x / p, k) * c) / mn(c); miss = CF * M * (1 - s)
        return (m + (miss * env(r, R) if place == "N" else 0)) / np.maximum(full, 1e-300)
    return keep
