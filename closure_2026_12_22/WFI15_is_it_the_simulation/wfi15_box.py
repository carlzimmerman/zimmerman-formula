"""WFI15 step 1: boxes. Compact catalogues of UniverseMachine (all halos big enough to hold a companion) and Simba; star masses given anew by number; speeds, numbers and rings of companions with WFI4's rules; lone hosts for the light with WFI7's rule.
python3 -W ignore -B wfi15_box.py prep | run <variant> <draw> | ...   variants: um | umshuf | a<alpha>_s<sigma>_q<share of orphans> | simbaN | simbaS | simbaN_n<extra scatter>
WFI10_STORE, WFI7_STORE, WFI4_DESI, WFI7_CAT as in WFI10. Output in _external_data/wfi15. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, time; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(REPO, "_external_data", "wfi15"); LN = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(LN, "WFI4_equal_mass_fresh_sky"), os.path.join(LN, "WFI7_equal_mass_by_light")]
import numpy as np
from scipy.spatial import cKDTree
import wfi4_lib as F, wfi7_lib as W
L = F.L; SM, MC = F.SM, F.MC; E4 = F.E; nb = F.nb
# WFI10's settings for the two skies
OLD = (dict(near=(.02, .09), mid=(.09, .15), far=(.15, .20)), dict(near=9.5, mid=10., far=10.3))
OPT = dict(desi=dict(F.BASE, col=0., shells=OLD, got=1., meas=.80, drop=True, verr=15.), fresh=dict(F.BASE))
CUT = dict(all=(30, 300, 1500), slow=(30, 300, 1000), inner=(30, 150, 1500), outer=(150, 300, 1500)); n1 = len(L.edges(1000)) - 1
RINGS = ((30, 100), (100, 200), (200, 350), (350, 500))
UMB = dict(BOX=250., A=.842842, OM=.307, H=.678); SIB = dict(BOX=100., A=1 / 1.19202866820626086, OM=.3, H=.68)
def prep_um():
    """every halo that could hold a galaxy above DESI log star mass 9.3 in any variant: peak mass above 10^10.75 Msun/h or star mass above 10^9.1; flag 16 left out as in WFI4"""
    d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); o = []
    for i in range(0, len(d), 1000000):
        x = np.array(d[i:i + 1000000]); k = ((x["flags"] & 16) == 0) & ((x["mp"] > 10 ** 10.75) | (x["obs_sm"] > 10 ** 9.1)); o.append(x[k][["id", "upid", "flags", "pos", "vmp", "mp", "m", "v", "r", "obs_sm", "sm"]])
    g = np.concatenate(o); z = {k: g[k] for k in g.dtype.names}; z["orph"] = (g["flags"] & 8) > 0; del z["flags"]; np.savez(os.path.join(OUT, "um.npz"), **z); print(f"UM kept {len(g):,}; orphans {z['orph'].sum():,}; satellites {(g['upid'] != -1).sum():,}")
def shamorder(g, al, sg, q, r):
    """log star mass given by number in order of v_vir^(1-alpha) vmp^alpha, UM's own star mass function as the target, scatter sg; 1-q of the orphans are dropped at random"""
    n = len(g["mp"]); on = ~g["orph"] | (r.random(n) < q); p = (1 - al) / 3 * np.log10(g["mp"].astype(float)) + al * np.log10(np.maximum(g["vmp"].astype(float), 1.)); k = np.flatnonzero(on); s = np.sort(np.log10(np.maximum(g["obs_sm"].astype(float), 1.)))[::-1]; x = np.full(n, -9.); o = k[np.argsort(-p[k])]; x[o] = s[:len(o)]; return np.where(on, x + sg * r.standard_normal(n), -9.)
def catalogue(name, draw):
    """box constants, positions in comoving Mpc/h, velocities, log star-mass label x (only its order counts, except for simbaS), centrals, orphans, halo mass / radius / speed in the box's units"""
    r = np.random.default_rng(100 * draw + 1)
    if name.startswith("simba"):
        Z = np.load(os.path.join(LN, "SBL1_simba_by_light", "cache", "simba.npz")); hid, cen = Z["hid"], Z["cen"]; h = SIB["H"]; ok = hid >= 0; M = np.where(ok, Z["M"][hid], 1e9) * h; R = np.where(ok, Z["R"][hid], 1.) * h / SIB["A"]; n = len(hid); c = np.full(len(Z["M"]), -1); q = np.flatnonzero(cen & ok); c[hid[q]] = q; up = np.where(cen, -1, np.where(ok, c[hid], -2))
        return SIB, dict(id=np.arange(n), up=up, P=Z["pos"].astype(float), V=Z["vel"].astype(float), x=np.log10(Z["ms"]) + (float(name.split("_n")[1]) * r.standard_normal(n) if "_n" in name else 0.), cen=cen, orph=np.zeros(n, bool), m=M, r=R, c=np.where(ok, Z["c"][hid], 5.), hid=hid, dv=np.full(n, 1.))
    Z = np.load(os.path.join(OUT, "um.npz")); g = {k: Z[k] for k in Z.files}; P, V = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float)
    if name in ("um", "umshuf"): x = np.log10(np.maximum(g["obs_sm"].astype(float), 1.))
    else: a, s, q = (float(t[1:]) for t in name.split("_")); x = shamorder(g, a, s, q, r)
    ids = g["id"]; so = np.argsort(ids); j = np.clip(np.searchsorted(ids[so], g["upid"]), 0, len(ids) - 1); up = np.where(g["upid"] == -1, -1, np.where(ids[so][j] == g["upid"], so[j], -2))
    return UMB, dict(id=np.arange(len(ids)), up=up, P=P, V=V, x=x, cen=g["upid"] == -1, orph=g["orph"], m=g["m"].astype(float), r=g["r"].astype(float), v=g["v"].astype(float), mp=g["mp"].astype(float), vmp=g["vmp"].astype(float))
def grid(nm, o): F.shells(o); return F.density(None, nm, o)
def pairs(B, g, den, o, seed, shift=None):
    """WFI4's simpairs for any box; shift: star masses as they come, moved by this much, instead of matched by number"""
    r = np.random.default_rng(seed); F.shells(o); BOX, AS, OM = B["BOX"], B["A"], B["OM"]; lm = g["x"] + o["noise"] * r.standard_normal(len(g["x"]))
    if shift is None: a = np.sort(lm)[::-1]; t, n = den; p = np.interp(n * (BOX / .7) ** 3, np.arange(1, len(a) + 1), a); lm = L.remap(lm, (p, t))
    else: lm = lm + shift
    k = np.flatnonzero(lm > min(F.LC.values()) - .15); lm = lm[k]; new = np.full(len(g["x"]), -3); new[k] = np.arange(len(k)); VH = 100 * np.sqrt(OM / AS ** 3 + 1 - OM) * AS; kpc = 1e3 * AS / .7; true = 1e3 * AS / B["H"]; P, V, m, rv, cen = g["P"][k], g["V"][k], g["m"][k], g["r"][k], g["cen"][k]; up = g["up"][k]; upn = np.where(up >= 0, new[np.maximum(up, 0)], up); out = []
    for ax in range(3):
        q = [0, 1, 2]; q.remove(ax); X = P[:, q] % BOX; ve = o["verr"] * r.standard_normal(len(lm)); s = (P[:, ax] + (V[:, ax] + ve) / VH) % BOX; rp = 1000. / kpc; kk = rp / (1500. / VH); Lz = BOX * kk; Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * kk, Lz * (1 - 1e-6))]; H = np.flatnonzero((lm >= MC[0]) & (lm < MC[-1])); T = cKDTree(Q, boxsize=[BOX, BOX, Lz]); I, J = [], []
        for i0 in range(0, len(H), 5000): x = T.query_ball_point(Q[H[i0:i0 + 5000]], rp * 1.4143, workers=2); c = np.array([len(y) for y in x]); I.append(np.repeat(np.arange(i0, i0 + len(c)), c)); J.append(np.concatenate([np.array(y, int) for y in x]))
        I, J = np.concatenate(I), np.concatenate(J); h = H[I]; w = lambda d: d - BOX * np.round(d / BOX); dx = w(X[J] - X[h]); R = np.sqrt((dx ** 2).sum(1)); dl = w(s[J] - s[h]) * VH; u = (J != h) & (R * kpc < 1000) & (np.abs(dl) < 1500); I, J, R, dl = I[u], J[u], R[u], dl[u]; h = H[I]; dz = w(P[J, ax] - P[h, ax]); r3 = np.sqrt(dz ** 2 + R ** 2) * true
        oc = (np.floor(X[H] / BOX * 3).astype(int) @ [1, 3] + 9 * np.floor(P[H, ax] / BOX * 3).astype(int)); out.append(dict(lm=lm[H], cen=cen[H], Mv=m[H] / B["H"], Rv=rv[H] * AS / B["H"], blk=np.clip(oc, 0, 26), I=I, idh=k[H], J=k[J], R=R * kpc, dv=dl, lmj=lm[J], r3=r3, vr=V[J, ax] - V[h, ax], vh=dz * VH, ver=ve[J] - ve[h], same=cen[h] & (upn[J] == h) & (r3 < 1.3 * rv[h] * AS / B["H"]), n=len(H)))
    return out
_fit = lambda h, Wd: np.log(L.fith(h[:n1] if Wd == 1000 else h, float(Wd))[0]) if h.sum() > 20 else np.nan
def company(T, P, o, smp, ring=None, oj=None):
    """net companions per host as WFI4's prep counts them; ring: only at these distances; oj: only these partners"""
    lim = P["lim"] if oj is None else P["lim"] & oj; a, b = ring or (30, 500); far = lim & (T["R"] > 700); return np.bincount(T["I"][lim & (T["R"] > a) & (T["R"] < b) & P["wide"]], minlength=T["n"]) - np.bincount(T["I"][far], minlength=T["n"]) * (b ** 2 - a * a) / (1000 ** 2 - 700 ** 2)
def prep(T, smp, o, seen):
    P = F.prep(T, smp, o, seen); P["wide"] = seen[1] > o["col"]; P["lim"] = seen[3] & (T["lmj"] > F.LC[smp] + o["dlc"]) & (T["lmj"] <= T["lm"][T["I"]] - o["iso"]) & (np.abs(T["dv"] - o["shift"]) < o["W"]); return P
MF = (1.1, 1.25, .8, .65)         # host halo's pull times these: own satellites only (gas, cosmology, shape)
def speeds(B, g, nm, draw, shift=None):
    o = OPT[nm]; den = grid(nm, o); TT = pairs(B, g, den, o, draw, shift); r = np.random.default_rng(1000 + draw); Y = np.full((len(CUT), 9), np.nan); JK = np.full((len(CUT), 27, 9), np.nan); N = np.zeros(9); NJ = np.zeros((27, 9)); NR = np.zeros((4, 9)); NO = np.zeros((4, 9)); R = np.full((len(MF), 9), np.nan); HM = np.zeros(9); FS = np.zeros(9); PR = np.zeros(9); HN = np.zeros(9); oa = g["orph"]
    for si, s in enumerate(SM):
        PS = [prep(T, s, o, F.see(T, s, o, r)) for T in TT]; c0 = slice(3 * si, 3 * si + 3); ib = np.concatenate([P["ib"][P["ok"]] for P in PS]); bk = np.concatenate([P["blk"][P["ok"]] for P in PS]); K = np.concatenate([P["K"][P["ok"]] for P in PS]); nh = np.bincount(ib, minlength=3); N[c0] = np.bincount(ib, K, 3) / nh; HN[c0] = nh
        NJ[:, c0] = (np.bincount(ib, K, 3) - np.bincount(bk * 3 + ib, K, 81).reshape(27, 3)) / np.maximum(nh - np.bincount(bk * 3 + ib, minlength=81).reshape(27, 3), 1)
        lM = np.concatenate([np.log10(T["Mv"][P["ok"]]) for T, P in zip(TT, PS)]); ce = np.concatenate([T["cen"][P["ok"]] for T, P in zip(TT, PS)]); HM[c0] = [lM[(ib == c) & ce].mean() for c in range(3)]; FS[c0] = [(~ce)[ib == c].mean() for c in range(3)]
        for ri, rg in enumerate(RINGS):
            for tgt, oj in ((NR, None), (NO, True)): k_ = np.concatenate([company(T, P, o, s, rg, None if oj is None else oa[T["J"]])[P["ok"]] for T, P in zip(TT, PS)]); tgt[ri, c0] = np.bincount(ib, k_, 3) / nh
        pc, pb, pk, pR = (np.concatenate(z) for z in zip(*[(P["ib"][P["I"]], P["b"], P["blk"][P["I"]], T["R"][P["k"]]) for T, P in zip(TT, PS)])); PR[c0] = np.bincount(pc, minlength=3)
        for ci, (a, b, Wd) in enumerate(CUT.values()):
            u = (pR > a) & (pR < b); H = np.bincount((pk[u] * 3 + pc[u]) * nb + pb[u], minlength=81 * nb).reshape(27, 3, nb).astype(float); t = H.sum(0); Y[ci, c0] = [_fit(h, Wd) for h in t]; JK[ci][:, c0] = [[_fit(t[c] - H[j, c], Wd) for c in range(3)] for j in range(27)]
        for mi, mf in enumerate(MF):
            H = np.zeros((3, nb))
            for T, P in zip(TT, PS): k = P["k"]; dv = np.where(T["same"][k], T["vh"][k] + T["vr"][k] * np.sqrt(mf) + T["ver"][k], T["dv"][k]); w = np.abs(dv) < 1500; H += np.bincount(P["ib"][P["I"]][w] * nb + F.vb(dv[w]), minlength=3 * nb).reshape(3, nb)
            R[mi, c0] = [_fit(h, 1500) for h in H]
    return dict(Y=Y, JK=JK, N=N, NJ=NJ, NR=NR, NO=NO, R=R, HM=HM, FS=FS, PR=PR, HN=HN)
# ------------------------------------------------------------------ lone hosts for the light, WFI7's rule
_c = {}
def scales(a, V):
    """WFI7's scales() for any box volume (Mpc^3 with H0 70)"""
    if "c" not in _c: _c["c"] = W.cat()
    c = _c["c"]; ms = (c["fl"] == 0) | (c["fl"] == -1); o = []
    if "n" not in _c:
        _c["n"] = []
        for i in range(3): v = (W.DC(W.ZC[i][1]) ** 3 - W.DC(W.ZC[i][0]) ** 3) * W.AREA / 41252.96 * 4 * np.pi / 3; m = (c["z"] > W.ZC[i][0]) & (c["z"] < W.ZC[i][1]); t = np.arange(W.EB[i] - .25, 11.91, .05); _c["n"].append((np.array([np.sqrt((m & (c["lm"] > y)).sum() * (m & ms & (c["lm"] > y)).sum() / W.MEAS) for y in t]) / v, t))
    for n, t in _c["n"]: o.append((np.interp(n * V, np.arange(1, len(a) + 1), a), t))
    return o
def remap7(x, sc): p, t = sc; return np.where(x < p[0], -9., np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
def loners(B, P, V, lm, i, ax, ms):
    """W.loners of WFI7, without its loop: lone hosts of class i seen along ax"""
    BOX, AS = B["BOX"], B["A"]; KP = 1e3 * AS / .7; VH = 100 * np.sqrt(B["OM"] / AS ** 3 + 1 - B["OM"]) * AS; o = [y for y in range(3) if y != ax]; S = np.flatnonzero(lm > W.EB[i] - W.ISO - .001); X = P[S][:, o] % BOX; s = (P[S, ax] + V[S, ax] / VH) % BOX; H = np.flatnonzero(ms[S] & (lm[S] >= W.EB[i]) & (lm[S] < W.EB[i + 1])); p = cKDTree(np.minimum(X, BOX * (1 - 1e-9)), boxsize=BOX).query_pairs(1000. / KP, output_type="ndarray"); h, j = np.r_[p[:, 0], p[:, 1]], np.r_[p[:, 1], p[:, 0]]; isH = np.zeros(len(S), bool); isH[H] = True; k = isH[h]; h, j = h[k], j[k]
    dl = s[j] - s[h]; dl -= BOX * np.round(dl / BOX); k = np.abs(dl * VH) < W.WV; h, j = h[k], j[k]; d = lm[S][j] - lm[S][h]; bad = ms[S][j] & (d > -W.ISO); q = ~ms[S][j] & (d > 0); dx = X[j] - X[h]; dx -= BOX * np.round(dx / BOX); bad |= q & ((dx ** 2).sum(1) < (300 / KP) ** 2); ok = isH.copy(); ok[h[bad]] = False; return S[ok]
def lights(B, g, draw, shift=None):
    """lone hosts per class: row, axis, star mass; the light itself is put on later (wfi15_light.py)"""
    lm0 = g["x"]; a = np.sort(lm0)[::-1]; sc = scales(a, (B["BOX"] / .7) ** 3) if shift is None else None; rng = np.random.default_rng(7000 + draw); o = {}
    for i in range(3):
        lm = remap7(lm0, sc[i]) if shift is None else lm0 + shift; z = [loners(B, g["P"], g["V"], lm, i, ax, rng.random(len(lm)) < W.MEAS) for ax in range(3)]; o[f"h{i}"] = np.concatenate(z).astype("i4"); o[f"x{i}"] = np.repeat(np.arange(3), [len(t) for t in z]).astype("i1"); o[f"l{i}"] = lm[o[f"h{i}"]].astype("f4")
    return o
def run(name, draw):
    p = os.path.join(OUT, f"v_{name}_{draw}.npz")
    if os.path.exists(p): return
    t0 = time.time(); B, g = catalogue(name.replace("umshuf", "um"), draw); sh = 0. if name == "simbaS" else None; o = {}
    if name == "umshuf": k = np.flatnonzero(g["cen"] & (g["m"] > 10 ** 11.3)); q = np.random.default_rng(draw).permutation(k); g["x"][k] = g["x"][q]
    for nm in ("desi", "fresh"): o.update({f"{nm}_{k}": v for k, v in speeds(B, g, nm, draw, sh).items()})
    t1 = time.time(); o.update(lights(B, g, draw, sh)); np.savez(p + ".part.npz", **o); os.replace(p + ".part.npz", p); print(f"{name} {draw}: speeds {t1 - t0:.0f} s, hosts {time.time() - t1:.0f} s; net {np.round(o['desi_N'], 2)}", flush=True)
if __name__ == "__main__":
    np.seterr(all="ignore"); os.makedirs(OUT, exist_ok=True)
    if sys.argv[1] == "prep": prep_um()
    else:
        for nm in sys.argv[3:]: run(nm, int(sys.argv[2]))
