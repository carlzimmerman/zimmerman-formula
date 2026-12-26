"""CIR1 simulated skies. python3 -B cir1_sky.py um|tng|tng2|tng100 AXIS -> _external_data/cir1/sky_WHICH_AXIS.npz
um: UniverseMachine DR1 on Bolshoi-Planck (z 0.19); tng, tng2: TNG300 at z 0 and 0.18; tng100: TNG100 at z 0. Star masses by number density, on the real list's scale (KN, LN: lg number per cubic Mpc above each star mass).
Tables: claim, wide: host, angle, same or against, host mass, smaller companion mass, a lost galaxy in the pair, planted (1: the host's true members set on one turning disc; um only). B_*: host, angle, dv first, dv second, planted pull-back 0."""
from cir1_lib import *; from cir1_lib import _z, _c; from scipy.spatial import cKDTree; import time
KN = np.array([8.6, 9.0, 9.5, 9.9, 10.1, 10.3, 10.5, 10.7, 10.9, 11.0, 11.1, 11.3, 11.5, 11.7, 12.0]); LN = np.array([-1.62, -1.82, -2.03, -2.26, -2.38, -2.52, -2.68, -2.90, -3.20, -3.39, -3.61, -4.15, -4.84, -5.62, -7.0])
def rank(ms, V): o = np.argsort(-ms, kind="stable"); n = np.empty(len(ms)); n[o] = np.log10((np.arange(len(ms)) + .5) / V); return np.interp(-n, -LN, KN)
def box(which):
    if which == "um":
        h = .678; L = 250 / h; asc = .842842; H = 70 * np.sqrt(.307 / asc ** 3 + .693) * asc; F = "id i8,descid i8,upid i8,flags i4,ud f4,pos 6f4,vmp f4,lvmp f4,mp f4,m f4,v f4,r f4,rank1 f4,rank2 f4,ra f4,rarank f4,auv f4,sm f4,icl f4,sfr f4,osm f4,osfr f4,ouv f4,e f4"; dt = np.dtype([(a.split()[0], "f4", 6) if "6f4" in a else tuple(a.split()) for a in F.split(",")])
        a = np.memmap(os.path.join(X, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), dt, "r"); b = a[np.where(a["osm"] > 10 ** 8.7)[0]]; ms = np.log10(b["osm"].astype(float)); pos, vel = b["pos"][:, :3].astype(float) / h, b["pos"][:, 3:].astype(float); Mh = np.maximum(b["mp"], 1) / h; up = np.where(b["upid"] < 0, b["id"], b["upid"]); lost = (b["flags"] & 8) > 0
    else:
        h = .6774; f, bx, asc = dict(tng=("TNG300-1_99", 205, 1.), tng2=("TNG300-1_85", 205, 1 / 1.18), tng100=("TNG100-1_99", 75, 1.))[which]; L = bx / h; H = 67.74 * np.sqrt(.3089 / asc ** 3 + .6911) * asc; b = np.load(os.path.join(X, "tng1", f + ".npy")); b = b[b["Subhalo_Flag"]]; g = lambda s: b["Subhalo_" + s].astype(float)
        ms = np.log10(np.maximum(g("MassInRadType_stars"), 1e-6) * 1e10 / h) + np.random.default_rng(7).normal(0, .12, len(b)); pos = np.stack([g("Pos_" + c) for c in "xyz"], 1) / h / 1000; vel = np.stack([g("Vel_" + c) for c in "xyz"], 1); Mh = np.maximum(g("MassType_dm") * 1e10 / h, 1.); up = b["Subhalo_GrNr"].astype(int); lost = np.zeros(len(b), bool)
    return pos % L, vel, rank(ms, L ** 3), Mh, up, lost, L, H, asc
def sky(which, ax, lim=8.6, err=12.):
    """the box seen along one axis from far away"""
    rng = np.random.default_rng(100 + ax); *v, L, H, asc = box(which); k = v[2] > lim; pos, vel, m, Mh, up, lost = (q[k] for q in v); o = [q for q in range(3) if q != ax]; return dict(XY=pos[:, o] % L, Sz=pos[:, ax] * H + vel[:, ax] + rng.normal(0, err, len(m)), m=m, Mh=Mh, up=up, lost=lost, L=L, LV=L * H, asc=asc, rng=rng)
def sky3(which, lim, err=12., corner=0):
    """the box seen from one of its eight corners as a real sky: directions, redshifts, star masses (for the test of the reading program)"""
    pos, vel, m, *_, L, H, asc = box(which); f = np.array([1 - 2 * (corner >> q & 1) for q in range(3)]); pos, vel = np.where(f > 0, pos, L - pos), vel * f; r = np.sqrt((pos ** 2).sum(1)); k = (m > lim) & (r < .98 * L) & (r > 20); u = pos[k] / r[k, None]; zc = np.interp(r[k], _c, _z); return dict(u=u, z=(1 + zc) * (1 + ((vel[k] * u).sum(1) + np.random.default_rng(4).normal(0, err, k.sum())) / C) - 1, m=m[k], zmax=np.interp(.98 * L - 6, _c, _z))
def around(Q, h, rmax, vw, idx=None):
    """for each host: neighbours, their offsets (physical kpc), distances, speeds along the line of sight"""
    XY, Sz, L, LV = Q["XY"], Q["Sz"], Q["L"], Q["LV"]; idx = np.arange(len(Sz)) if idx is None else idx; T = cKDTree(XY[idx], boxsize=L)
    for i, l in zip(h, T.query_ball_point(XY[h], rmax / 1e3 / Q["asc"], workers=2)):
        l = idx[np.array(l)]; l = l[l != i]; dv = (Sz[l] - Sz[i] + LV / 2) % LV - LV / 2; q = np.abs(dv) < vw; l, dv = l[q], dv[q]
        if len(l) > 1: x = ((XY[l] - XY[i] + L / 2) % L - L / 2) * 1e3 * Q["asc"]; yield i, l, x, np.hypot(*x.T), dv
def disc(R, vc, rng):
    """the same distances on the sky, on one thin turning disc seen from a random side (thickness 10 per cent), circular speed vc"""
    z = rng.normal(size=3); z /= np.linalg.norm(z); e = np.cross(z, [0, 0, 1.]); e /= np.linalg.norm(e); g = np.cross(z, e); n = len(R); ph = rng.uniform(0, 2 * np.pi, (n, 40)); r3 = R[:, None] * 10 ** rng.uniform(0, .5, (n, 40)); w = r3[..., None] * (np.cos(ph)[..., None] * e + np.sin(ph)[..., None] * g + .1 * rng.normal(size=(n, 40))[..., None] * z); V = vc * (-np.sin(ph) * e[2] + np.cos(ph) * g[2]); j = np.argmin(np.abs(np.log(np.hypot(w[..., 0], w[..., 1]) / R[:, None])), 1); a = np.arange(n); return w[a, j][:, :2], V[a, j] + rng.normal(0, 17, n)
def claim_a(Q, c, plant=False):
    m, up, rng = Q["m"], Q["up"], np.random.default_rng(5); out = []
    for i, l, x, R, dv in around(Q, np.where((m > c["m"][0]) & (m < c["m"][1]))[0], c["iso"], c["isov"]):
        if not lone(m[i], l, R, dv, m, c): continue
        k = comps(m[i], l, R, dv, m, c)
        if k.sum() > 1: op, sg, a, b = pairs(x[k], dv[k]); j = l[k]; out.append(np.stack([np.full(len(op), i), op, sg, np.full(len(op), m[i]), np.minimum(m[j[a]], m[j[b]]), (Q["lost"][j[a]] | Q["lost"][j[b]]) * 1., 0 * op], 1))
        if not plant: continue
        near = (np.abs(dv) < 400) & ~(m[l] > m[i] - c["gap"]) & (R >= c["R"][0]) & (R < c["R"][1]); mine = near & (up[l] == up[i]); rest = near & ~mine
        if mine.sum() < 1 or near.sum() < 2: continue
        vc = 1.55 * (max(60., np.sqrt(np.mean(dv[mine] ** 2))) if mine.sum() > 3 else 78 * 10 ** (.3 * (m[i] - 10.2))); x2, d2 = disc(R[mine], vc, rng); x2, d2 = np.vstack([x2, x[rest]]), np.r_[d2, dv[rest]]; r2 = np.hypot(*x2.T); k = (np.abs(d2) > c["lo"]) & (np.abs(d2) < c["V"](r2)) & (r2 >= c["R"][0]) & (r2 < c["R"][1])
        if k.sum() > 1: op, sg, a, b = pairs(x2[k], d2[k]); out.append(np.stack([np.full(len(op), i), op, sg, np.full(len(op), m[i]), 0 * op, 0 * op, 1 + 0 * op], 1))
    return np.vstack(out)
def claim_b(Q, c, keep=1.):
    m = Q["m"]; seen = np.random.default_rng(9).uniform(size=len(m)) < keep; out = []
    for i, l, x, R, dv in around(Q, np.where(seen & (m > c["m"][0]) & (m < c["m"][1]))[0], c["iso2"], c["isov"], np.where(seen & (m > min(c["sat"], c["m"][0] - c["gap"])))[0]):
        t = pick_b(m[i], m[l], x, R, dv, c)
        if t is not None: a, b = t[:, 0].astype(int), t[:, 1].astype(int); out.append(np.stack([np.full(len(t), i), t[:, 2], dv[a], dv[b]], 1))
    return np.vstack(out)
if __name__ == "__main__":
    t0 = time.time(); w, ax = sys.argv[1], int(sys.argv[2]); Q = sky(w, ax); o = {nm: claim_a(Q, c, plant=w == "um") for nm, c in CUT.items()} if w != "tng2" else {}
    if w != "tng100":
        for n, v in VB.items(): o["B_" + n] = claim_b(Q, {**RB, **v})
        o["B_one in five unseen"] = claim_b(Q, RB, .8)
    np.savez(os.path.join(S, "sky_%s_%d.npz" % (w, ax)), **o); print(w, ax, {k: len(v) for k, v in o.items() if k in ("claim", "wide", "B_main")}, "smallest companion %.2f" % Q["m"].min(), "%.0fs" % (time.time() - t0), flush=True)
