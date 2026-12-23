"""LSP1 common part: do discs bend light as much as they spin? Discs with a measured rotation speed (radio widths: KMP1B's and KMP3's tables; DESI speeds: OPC1's) under the shear maps of KiDS Legacy north and DECADE. Shear loop, masks and simulated galaxies are WFI7's, distances of the sources WFI21's, all unchanged but for the rings.
LSP1 = _external_data/lsp1 (outside git). kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, types, time, json; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
H = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(H)); E_ = os.path.join(TOP, "_external_data"); S = os.path.join(E_, "lsp1"); C22 = os.path.join(TOP, "closure_2026_12_22"); H7 = os.path.join(C22, "WFI7_equal_mass_by_light")
os.environ["WFI7_STORE"] = os.path.join(E_, "wfi21", "store"); os.environ.setdefault("WFI7_CAT", os.path.join(E_, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"))
sys.path[:0] = [H7, os.path.join(C22, "WFI21_decade_light_own_distances"), os.path.join(C22, "KMP1B_blind_crowding"), os.path.join(TOP, "closure_2026_12_23", "OPC1_optical_discs_in_crowds")]
_s = open(os.path.join(H7, "wfi7_lib.py")).read(); _o = "ED = np.array([60., 75, 95, 120, 150, 190, 240, 300, 400, 550, 750, 1000]); NR = len(ED) - 1; IN = 7"; assert _s.count(_o) == 1      # the rings, in kpc: from the edge of the discs to 1 Mpc; the first IN lie within 300 kpc
W0 = types.ModuleType("wfi7_lib"); W0.__file__ = os.path.join(H7, "wfi7_lib.py"); sys.modules["wfi7_lib"] = W0; exec(compile(_s.replace(_o, "ED = np.array([20., 30, 45, 65, 95, 140, 205, 300, 440, 650, 1000]); NR = len(ED) - 1; IN = 7"), "wfi7_lib", "exec"), W0.__dict__)
import numpy as np, pandas as pd, wfi7_shear as SH, wfi7_new as N, b_lib as BL, b_samples as BS, opc1_law as OL; from scipy.spatial import cKDTree; from wfi7_lib import ED, NR, IN, RM, ring, DC, uv, law, A0, A0K, FT, GK, C
SH.NT = N.NT = 1; NUM = BL.NUM; np.seterr(all="ignore")
def table():
    """all discs under the maps, one row per atlas galaxy: radio first (KMP1B's FASHI, ALFALFA, weak FASHI; KMP3's), DESI speeds for the rest and beside"""
    p = os.path.join(S, "discs.pkl")
    if os.path.exists(p): return pd.read_pickle(p)
    a = BS.atlas(); t = cKDTree(BS.unit(a.ra, a.dec)); q = lambda *_: None; F, W, A = BS.fashi(a, t, log=q), BS.fashi(a, t, 8, 15, log=q), BS.alfalfa(a, t, log=q); K = pd.read_pickle(os.path.join(E_, "kmp3", "discs.pkl"))
    for d, s, tel in ((F, "F", "F"), (W, "N", "F"), (A, "A", "A")): d["set"], d["tel"] = s, tel
    K["set"] = K.table; R = pd.concat([F, A, W, K], ignore_index=True).drop_duplicates("k").reset_index(drop=True); R["ra"], R["dec"] = a.ra.values[R.k], a.dec.values[R.k]
    w = np.log10(R.W.values.astype(float) / (2 * np.sin(np.radians(R.inc.values))) / 150.); o = np.empty(len(R))
    for c, r in (("F", NUM["width_fashi"]), ("A", NUM["width_alfalfa"]), ("C", dict(p0=0., p1=1.))): k = R.tel.values == c; o[k] = r["p0"] + r["p1"] * w[k]
    R["lv"] = np.log10(150.) + o + NUM["lean"] * R.x.values; R["kind"] = "radio"; R["r26"] = a.d26.values[R.k] / 2 * 60; R["z"] = np.interp(R.D * (1 + R.cz / C) / 1., W0._c, W0._z) * 0 + np.interp(R.D, W0._c, W0._z)
    z = np.load(os.path.join(E_, "opc1", "discs.npz")); O = pd.DataFrame({k: z[k] for k in z.files if len(z[k]) == 7748}); O["k"] = O.sga_id.astype(int).map(dict(zip(a.sga_id.values, range(len(a))))); ms, _ = __import__("opc1_lib").mstar(O.g_mag_sb26, O.r_mag_sb26, O.ebv, O.D, O.z); O["lms"] = ms
    O["rk"] = O.Ras * O.D / (1 + O.z) / 206.265; O["h"] = O.r_sma50 * O.D / (1 + O.z) / 206.265 / 1.678; O["lmg"] = np.log10(OL.gas(ms.values)); O["mb"] = np.log10(10 ** O.lms + 10 ** O.lmg); O["lvo"] = np.log10(O.V); O["r26"] = O.sma_sb26; O["cz"] = O.z * C; O["z"] = O.zc.where(O.zc > .003, O.z)
    O = O[(O.V > 0) & np.isfinite(O.lms) & (O.lms > 8.5) & (O.lms < 11.5) & (O.inc >= 45) & (O.h > 0) & (O.eV < .15 * O.V)].reset_index(drop=True)
    R["lvo"] = R.k.map(O.set_index("k").lvo); O2 = O[~O.k.isin(R.k)].copy(); O2["kind"] = "optical"; O2["set"] = "O"; D = pd.concat([R, O2[["k", "ra", "dec", "D", "cz", "z", "inc", "lms", "lmg", "mb", "lvo", "rk", "h", "r26", "kind", "set", "sersic", "group_mult", "ba"]]], ignore_index=True)
    m = np.load(os.path.join(E_, "wfi21", "store", "mask.npz")); D["dec_"] = N.on(m["M"], float(m["D0"]), D.ra.values, D.dec.values); f = np.load(os.path.join(E_, "fsk1", "sky.npz")); km = f["FRESH"] | f["OLD"]; i, j = np.floor((D.ra.values - float(f["R0"])) / .1).astype(int), np.floor((D.dec.values - float(f["D0"])) / .1).astype(int); g = (i >= 0) & (i < km.shape[0]) & (j >= 0) & (j < km.shape[1]); o = np.zeros(len(D), bool); o[g] = km[i[g], j[g]]; D["kids"] = o
    D = D[(D.D > 30) & (D.z < .12)].reset_index(drop=True); D.to_pickle(os.path.join(S, "discs_everywhere.pkl")); D = D[D.dec_ | D.kids].reset_index(drop=True); D.to_pickle(p); return D
def lawmass(D, foot, dv=0.):
    """log of the ordinary mass that turns this disc at its measured speed under the law (the matter laid out as it is seen, all of it scaled alike); no star mass enters but through the layout"""
    a = BL.A0[foot] if foot in BL.A0 else foot; o = np.empty(len(D)); r = (D.kind == "radio").values; d = np.arange(-2.5, 2.51, .02)
    m, h, y = D.lms.values[r], D.lmhi.values[r], D.lv.values[r] + dv; b0 = 1.10 * 10 ** (.506 * h - 3.293) / 2; al = a * BL.KPC / 1e6
    f = lambda s: .5 * np.log10(b0 * (lambda gn: (gn + np.sqrt(gn * gn + 4 * al * gn)) / 2)(BL.G * (1.12 * 10 ** m + 1.28 * 1.33 * 10 ** h) * 10 ** s / b0 ** 2)); v = np.array([f(s) for s in d]); o[r] = D.mb.values[r] + np.array([np.interp(q, v[:, i], d) for i, q in enumerate(y)])
    q = D[~r]
    if len(q): g = lambda s: np.log10(np.sqrt(q.rk.values * .5 * (lambda gn: gn * (1 + np.sqrt(1 + 4 * al / gn)))((OL.disc(q.rk.values, 10 ** (q.lms.values + s), q.h.values) + OL.disc(q.rk.values, 10 ** (q.lmg.values + s), 2 * q.h.values)) / q.rk.values))); v = np.array([g(s) for s in d]); y = q.lvo.values + dv; o[~r] = q.mb.values + np.array([np.interp(u, v[:, i], d) for i, u in enumerate(y)])
    return o
LG = np.arange(7.5, 12.61, .05); _L = {}
def lawlight(lm, foot, rcut=1000.):
    """the law's bent light round a mass, ring means, Msun/pc^2"""
    if (foot, rcut) not in _L: _L[foot, rcut] = np.log(ring(np.array([law(10 ** l, foot, RM, rcut) for l in LG])))
    t = _L[foot, rcut]; x = np.clip((np.asarray(lm) - LG[0]) / .05, 0, len(LG) - 1.001); i = x.astype(int); f = (x - i)[:, None]; return np.exp((1 - f) * t[i] + f * t[i + 1])
def lone(D, rad=1., dv=1000., more=0.):
    """nothing with more stars than the disc (more: by this many dex) within rad Mpc across and dv km/s, among the atlas's galaxies with a redshift, DESI's and 2MRS's; each list on the disc's own star-mass scale"""
    p = os.path.join(S, "near.npz")
    if not os.path.exists(p):
        a = BS.atlas(); k = np.isfinite(a.cz.values) & (a.cz.values > 600) & (a.cz.values < 42000) & np.isfinite(a.gr) & a.good; z = a.cz.values[k] / C; r0, gr = a.r0.values[k], a.gr.values[k]; Da = DC(z); c = W0.cat(); q = (c["fl"] == 0) & (c["z"] < .14); m = BL.Big(MK=-15., Dhi=600.)
        t = cKDTree(uv(a.ra.values[k], a.dec.values[k])); s, i = t.query(uv(c["ra"][q], c["de"][q])); u = (s < 2e-5) & (np.abs(z[i] - c["z"][q]) < .001); m1 = BS.logms(r0, gr, Da); off = float(np.median((m1[i] - c["lm"][q])[u])); mk = -.4 * (m.M - 3.28) - .2; s, i = t.query(m.u); u = (s < 3e-5) & (np.abs(z[i] * C - m.cz) < 300); of2 = float(np.median((m1[i] - mk)[u]))
        ms2 = np.log10(BS.logms(r0, gr, Da) * 0 + 1) * 0 + __import__("opc1_lib").mstar(a.g_mag_sb26.values[k], a.r_mag_sb26.values[k], a.ebv.values[k], Da, z)[0]; np.savez(p, u=np.r_[uv(a.ra.values[k], a.dec.values[k]), uv(c["ra"][q], c["de"][q]), m.u], cz=np.r_[z * C, c["z"][q] * C, m.cz], lm=np.r_[m1, c["lm"][q] + off, mk + of2], src=np.r_[np.zeros(k.sum()), np.ones(q.sum()), 2 * np.ones(len(m.cz))], off=np.array([off, of2, float(np.median(ms2 - m1))]))
    Z = np.load(p); t = cKDTree(Z["u"]); x = uv(D.ra.values, D.dec.values); DA = DC(D.z.values) / (1 + D.z.values); lm = D.lms.values - np.where(D.kind == "optical", Z["off"][2], 0.); ok = np.ones(len(D), bool); hv = np.full(len(D), -9.)
    for i, v in enumerate(t.query_ball_point(x, rad / DA)):
        v = np.array(v, int); d = np.linalg.norm(Z["u"][v] - x[i], axis=1) * 206265; v = v[(np.abs(Z["cz"][v] - D.cz.values[i]) < dv) & (d > np.maximum(12., 1.0 * D.r26.values[i]))]
        if len(v): hv[i] = Z["lm"][v].max() - lm[i]
        ok[i] = hv[i] <= more
    return ok, hv
def load_sums(D):
    """[sky] -> (row of the disc, O, R) for kids and dec_"""
    o = {}
    import glob
    for sk in ("kids", "dec_"): f = [np.load(q) for q in sorted(glob.glob(os.path.join(S, f"own_{sk}_*_*.npz")))]; I = np.concatenate([q["I"] for q in f]); s = np.argsort(I); o[sk] = I[s], np.concatenate([q["O"] for q in f], 1)[:, s], np.concatenate([q["R"] for q in f], 2)[:, :, s]
    return o
def cmr(M200, dc=0.): return 10 ** (.905 - .101 * (np.log10(M200) - 12 + np.log10(.7)) + dc)      # concentration of simulated halos, Dutton and Maccio 2014, z 0
def nfwlight(M200, c, R=RM):
    """excess surface density of an NFW halo at R (kpc), Msun/pc^2"""
    rs = (M200 / (4 / 3 * np.pi * 200 * 136.)) ** (1 / 3) / c; m = np.log(1 + c) - c / (1 + c); x = R[None] / rs[:, None]; s = np.sqrt(np.abs(1 - x * x) + 1e-12); f = np.where(x < 1, np.arccosh(np.maximum(1 / x, 1)) / s, np.arccos(np.minimum(1 / x, 1)) / s); sg = 2 * (1 - f) / (x * x - 1 + 1e-12); M = 4 * (np.log(x / 2) + f) / x ** 2
    return (M200 / (4 * np.pi * rs ** 3 * m) * rs)[:, None] * (M - sg) / 1e6
def spinhalo(D, dc=0., dv=0., contract=0.):
    """log mass of the ordinary halo that, with the disc's own stars and gas, turns it at its measured speed; contract: share of speed squared added to the halo's inside by the disc's pull (0: none)"""
    r = (D.kind == "radio").values; b = np.where(r, 1.10 * 10 ** (.506 * D.lmhi.fillna(9).values - 3.293) / 2, D.rk.fillna(5).values); vb = np.where(r, BL.G * (1.12 * 10 ** D.lms.values + 1.28 * 1.33 * 10 ** D.lmhi.fillna(9).values) / b, OL.disc(b, 10 ** D.lms.values, D.h.fillna(3).values) + OL.disc(b, 10 ** D.lmg.fillna(9).values, 2 * D.h.fillna(3).values)); V = 10 ** (2 * (np.where(r, D.lv.fillna(0).values, D.lvo.fillna(0).values) + dv)); need = np.maximum(V - vb, .02 * V)
    lg = np.arange(9., 15.01, .05); M = 10 ** lg; c = cmr(M, dc); rs = (M / (4 / 3 * np.pi * 200 * 136.)) ** (1 / 3) / c; m = np.log(1 + c) - c / (1 + c); x = b[:, None] / rs[None]; v = GK * M[None] * (np.log(1 + x) - x / (1 + x)) / m[None] / b[:, None] * (1 + contract); return np.array([np.interp(q, w, lg) for q, w in zip(need, v)]), need / V, b
def spinners():
    """every disc with a measured speed that DESI's catalogue lists as star-forming, wherever it lies: its star mass on DESI's own scale. 30 Mpc to z 0.105"""
    p = os.path.join(S, "spinners.pkl")
    if os.path.exists(p): return pd.read_pickle(p)
    import lsp1_lib as me; a = BS.atlas(); q = os.path.join(S, "discs_everywhere.pkl"); D = pd.read_pickle(q); c = W0.cat(); k = np.flatnonzero((c["fl"] == 0) & (c["z"] < .13)); s, i = cKDTree(uv(c["ra"][k], c["de"][k])).query(uv(D.ra.values, D.dec.values)); i = k[i]; ok = (s < 5 / 206265) & (np.abs(c["z"][i] * C - D.cz.values) < 400); D = D[ok].copy(); D["row"] = i[ok]; D["lmd"], D["quiet"], D["zd"] = c["lm"][i[ok]], c["q"][i[ok]], c["z"][i[ok]]; D = D[D.quiet == 0].drop_duplicates("row").reset_index(drop=True); D.to_pickle(p); return D
