"""The two worlds in simulated boxes: halos (as the box is) and law (disc speed and companions' speeds reset to the law on ordinary matter alone)."""
from b_core import *
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")); EX = os.path.join(REPO, "_external_data"); BOXES = ("TNG100", "TNG300", "EAGLE", "Simba")
lg = lambda a: np.log10(np.maximum(np.asarray(a, float), 1.))
def middle_gas(L):
    """middle gas share (log gas / stars) against star mass, from the real lone discs"""
    ms, gs = L["ms"], np.log10(np.maximum(10 ** L["mb"] - 10 ** L["ms"], 1)) - L["ms"]; b = np.arange(8.2, 11.5, .2); m = np.array([np.median(gs[abs(ms - q) < .15]) for q in b]); return lambda x: np.interp(x, b, m)
def box(name, mid, seed):
    """places in physical kpc, km/s, true star and gas mass, disc speed, M200 of the host's group, whether central"""
    rng = np.random.default_rng(seed)
    if name == "Simba":
        import h5py
        with h5py.File(os.path.join(EX, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r") as f:
            g = f["galaxy_data"]; at = f["simulation_attributes"].attrs; a = float(at["scale_factor"]); L = float(at["boxsize"]) * a; d = g["dicts"]; hz = 68. * math.sqrt(.3 / a ** 3 + .7) / 1e3; ap = sum(np.asarray(d[k][:], float) for k in ("masses.dm_30kpc", "masses.stellar_30kpc", "masses.gas_30kpc")); ms, hi, h2 = (np.asarray(d["masses." + k][:], float) for k in ("stellar", "HI", "H2"))
            pos = np.mod(g["pos"][:] * a, L); vel = g["vel"][:]; cen = g["central"][:]; par = g["parent_halo_index"][:]; mv = np.asarray(f["halo_data/dicts/virial_quantities.m200c"][:], float)[par]
        return dict(pos=pos, vel=vel, ms=lg(ms), mg=lg(1.33 * hi), host=hi > 1e9, V=np.sqrt(G * ap / 30), m200=lg(mv), cen=cen, L=L, Hz=hz)
    f = dict(TNG100="TNG100-1_99", TNG300="TNG300-1_99", EAGLE="RefL0100N1504_26")[name]; d = np.load(os.path.join(EX, "tng1", f + ".npy")); c3 = lambda s: np.stack([d[s + c].astype(float) for c in "xyz"], 1)
    if name == "EAGLE": h, a = .6777, 1 / 1.1827; L = 67770 / h * a; pos = c3("Subhalo_CentreOfPotential_") / h * a; vel = c3("Subhalo_Velocity_"); ms = d["Subhalo_MassType_Star"] * 1e10 / h; m2 = d["FoF_Group_M_Crit200"] * 1e10 / h; cen = d["Subhalo_SubGroupNumber"] == 0; hz = 67.77 * math.sqrt(.307 / a ** 3 + .693) / 1e3
    else: d = d[d["Subhalo_Flag"]]; h = .6774; L = dict(TNG100=75000., TNG300=205000.)[name] / h; pos = c3("Subhalo_Pos_") / h; vel = c3("Subhalo_Vel_"); ms = d["Subhalo_MassInRadType_stars"] * 1e10 / h; m2 = d["Group_M_Crit200"] * 1e10 / h; cen = d["Subhalo_id"] == d["Group_FirstSub"]; hz = .06774
    ms = lg(ms); return dict(pos=np.mod(pos, L), vel=vel, ms=ms, mg=ms + mid(ms) + .25 * rng.normal(size=len(ms)), host=np.ones(len(ms), bool), V=d["Subhalo_Vmax"].astype(float), m200=lg(m2), cen=cen, L=L, Hz=hz)
def nfw_v(m200, r, hz=.0687):
    """circular speed (km/s) of an ordinary halo at r kpc, with the usual mean concentration"""
    M = 10 ** m200; c = 10 ** (.905 - .101 * (m200 - 12 + math.log10(.68))); rc = 3 * (hz) ** 2 / (8 * math.pi * G); rv = (3 * M / (800 * math.pi * rc)) ** (1 / 3); m = lambda x: np.log(1 + x) - x / (1 + x); return np.sqrt(G * M * m(c * np.minimum(r / rv, 3)) / m(c) / r)
def pairs(z, mbo, rmax=1000.):
    """every pair within rmax across the sky and 2,500 km/s, along the three axes"""
    hs = np.flatnonzero(z["host"] & (mbo >= 8.7) & (mbo <= 11.8)); O = []; L = z["L"]; wrap = lambda d: d - L * np.round(d / L)
    for a in range(3):
        b = [k for k in range(3) if k != a]; t = cKDTree(np.mod(z["pos"][:, b], L), boxsize=L); nb = t.query_ball_point(np.mod(z["pos"][hs][:, b], L), rmax, workers=2); c = np.array([len(q) for q in nb]); i = np.repeat(hs, c); j = np.concatenate([np.array(q, int) for q in nb]); k = i != j; i, j = i[k], j[k]
        dx = wrap(z["pos"][j] - z["pos"][i]); pec = z["vel"][j, a] - z["vel"][i, a]; hub = z["Hz"] * dx[:, a]; k = np.abs(pec + hub) < 2500; O.append(dict(i=i[k] + a * len(mbo), j=j[k], R=np.hypot(*dx[:, b].T)[k], r3=np.sqrt((dx ** 2).sum(1))[k], pec=pec[k], hub=hub[k]))
    return {k: np.concatenate([o[k] for o in O]) for k in O[0]}, np.concatenate([hs + a * len(mbo) for a in range(3)])
def base(name, L): z = box(name, middle_gas(L), 77); return z, pairs(z, np.log10(10 ** z["ms"] + 10 ** z["mg"]))
def by_mass(r, m, ok):
    """scatter (68 per cent half range) of discs of like mass, in steps of 0.2 dex, run smoothly between"""
    e = np.arange(8.9, 11.71, .2); i = np.digitize(m, e); c, v = [], []
    for k in range(1, len(e)):
        a = np.abs(r[ok & (i == k)])
        if len(a) >= 30: c.append((e[k - 1] + e[k]) / 2); v.append(np.quantile(a, .6827))
    return np.maximum(np.interp(m, c, v), .005)
class World:
    """one box with errors in stars (es) and gas (eg); real: the real lone discs that have companions (T, P), whose mix of mass, distance and leftover error is copied"""
    def __init__(s, name, L, T, P, ft, es=.12, eg=.06, seed=1, base=None):
        s.name, s.ft = name, ft; s.rng = np.random.default_rng(seed); z, pr = base; n = len(z["ms"]); s.z = z; s.mso = z["ms"] + es * s.rng.normal(size=n); s.mgo = z["mg"] + eg * s.rng.normal(size=n); s.mbo = np.log10(10 ** s.mso + 10 ** s.mgo); s.mbt = np.log10(10 ** z["ms"] + 10 ** z["mg"]); mid = middle_gas(L); s.x = s.mgo - s.mso - mid(s.mso); s.p, s.hs = pr; s.real = T, P
        vh = np.where(z["cen"], np.sqrt(nfw_v(z["m200"], 150.) ** 2 + G * 10 ** s.mbt / 150), z["V"] * .95); s.ratio = v_law(10 ** s.mbt, 150., A0[ft]) / vh; rh = lambda mg: 10 ** (.506 * (mg - HE) - 3.293) / 2; s.vlaw = np.log10(v_law(10 ** s.mbt, rh(z["mg"]), A0[ft])); s.fore = np.log10(v_law(10 ** s.mbo, rh(s.mgo), A0[ft])); s.n = n
    def leftover(s, world, rng, sharp_ok=True, squeeze=False):
        """disc's log speed less the forecast on observed masses, less a smooth run; noise added so that the whole scatter is a real host's (or, squeeze: shrunk to it where it is already larger)"""
        y = (lg(s.z["V"]) if world == "halos" else s.vlaw) - s.fore; ok = s.z["host"] & (s.mbo > 8.9) & (s.mbo < 11.7) & np.isfinite(y); m = s.mbo - 10.3; cols = [m, m ** 2, m ** 3, s.x, s.x ** 2]; use = ok.copy()
        for _ in range(5): r = np.where(ok, y, 0) - smooth_out(np.where(ok, y, 0), cols, use.astype(float) + 1e-12); sd = by_mass(r, s.mbo, use); use = ok & (np.abs(r) < 4 * sd)
        T, P = s.real; act = np.unique(P["h"]); o = np.argsort(T["mb"][act]); q = np.clip(np.searchsorted(T["mb"][act][o], s.mbo) + rng.integers(-60, 61, s.n), 0, len(o) - 1); sr = T["s"][act][o][q]; more = np.sqrt(np.maximum(sr ** 2 - sd ** 2, 0)); d = r + more * rng.normal(size=s.n)
        if squeeze: d = np.where(sd > sr, r * sr / sd, d)
        return d, sr, sd
    def read(s, world, d, sr, iso=500., drop=.5, W=800., R=(30., 300.), gas=True, floor="full", sharp=True, cut=3., rng=None, target=None, third=THIRD, w_host=None, smax=9., extra_scale=0., full=False):
        p, n = s.p, s.n; i0 = p["i"] % n; pec = p["pec"]
        if world == "law": pec = pec * np.where(p["r3"] < 600, s.ratio[i0], 1.)
        dv = pec + p["hub"] + (EV * rng.normal(size=len(pec)) if rng is not None else 0); big = (p["R"] < iso) & (np.abs(dv) < 1000) & (s.mso[p["j"]] > s.mbo[i0] - drop); lone = np.ones(3 * n, bool); lone[p["i"][big]] = False; lone &= np.tile((s.mbo >= 9.) & (s.mbo <= 11.5), 3)
        k = lone[p["i"]] & (p["R"] >= R[0]) & (p["R"] < R[1]) & (np.abs(dv) < W) & (np.abs(d[i0]) < cut * sr[i0]) & (sr[i0] < smax); i, r, dv = i0[k], p["R"][k], dv[k]; T = dict(mb=s.mbo, x=s.x); Pk = dict(h=i, R=r); X = design(T, Pk, third=third, gas=gas, floor=floor)
        a = lambda mb, r_: np.clip(((mb - 9) / .2).astype(int), 0, 12) * 8 + np.digitize(r_, (55., 80., 115., 150., 190., 230., 265.)); TT, PP = s.real; g = np.bincount(a(TT["mb"][PP["h"]], PP["R"]), minlength=104).astype(float); c = np.bincount(a(s.mbo[i], r), minlength=104); w = (g / np.maximum(c, 1))[a(s.mbo[i], r)]; w = np.minimum(w, 12 * np.average(w)); w = w * len(PP["h"]) / w.sum()
        if w_host is not None: w = w * w_host[i]
        z_ = zscore(d[i], sr[i], sharp); s0 = width(s.mbo[i], r, s.ft); q = fit(dv, s0, z_, X, d[i], W, w=w, full=True); q["n"] = len(i); q["hosts"] = len(np.unique(i)); q["neff"] = w.sum() ** 2 / (w ** 2).sum(); return q
