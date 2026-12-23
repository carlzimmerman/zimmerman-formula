"""TNG1B, the blind second program of lane TNG1: tables of satellites and the fit of t. Written from FROZEN_CRITERIA.md of TNG1 alone.
t moves a galaxy that lost its halo in UniverseMachine (UM) from the recipe's speed (0) to its neighbours' (1); q says how many of them exist.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); EXT = os.path.join(os.path.dirname(UP), "_external_data"); BIG = os.path.join(EXT, "tng1_blind")
G = 4.30091727e-6                                    # kpc (km/s)^2 / Msun
EDGE = np.array([.08, .20, .35, .60, 1.0]); NB = 4
TGRID = np.round(np.arange(-.5, 2.0001, .01), 2); TWIDE = np.round(np.arange(-1.5, 4.0001, .01), 2)
HC = np.array([12.7, 13.2])                          # host classes in log M200
# WFI15's printed table: neighbours' speed over lost galaxies' speed, by host log virial mass (12, 12.7, 13.2, 14) and r over the virial radius (0, .15, .3, .5, .75, 1)
RAT = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22],
                [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92],
                [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])
QD, QM = np.array([60., 100., 150., 250.]), np.array([.32, .55, .75, .92, 1.])


def qnum(name, d):
    """how many lost galaxies at true distance d (physical kpc) exist"""
    if name == "one":
        return np.ones(len(d))
    w = QM[np.searchsorted(QD, d, side="right")]
    return w if name == "main" else .5 * w


def mu(x): return np.log1p(x) - x / (1 + x)
def crit(h, om, a): return 3 * (h / 10) ** 2 * (om / a ** 3 + 1 - om) / (8 * math.pi * G)      # Msun per physical kpc^3, h in units of 100
def hub(h, om, a): return h / 10 * math.sqrt(om / a ** 3 + 1 - om)                               # km/s per physical kpc


def bisect(f, y, lo, hi, n=70):
    """x with f(x) = y for a rising f, element by element, in the log"""
    y = np.asarray(y, float); lo = np.full(y.shape, math.log(lo)); hi = np.full(y.shape, math.log(hi))
    for _ in range(n):
        c = .5 * (lo + hi); up = f(np.exp(c)) > y; hi = np.where(up, c, hi); lo = np.where(up, lo, c)
    return np.exp(.5 * (lo + hi))


# ------------------------------------------------------------------ UniverseMachine
UB, UA, UH, UOM = 250., .842842, .678, .307
UVOL = (UB / UH) ** 3                                # comoving Mpc^3


def um():
    p = BIG + "/um.npz"
    if not os.path.exists(p):
        z = np.load(EXT + "/ktp1/sc/simbase.npz"); b = {k: z[k] for k in z.files}
        T = np.dtype([(n, "i8") for n in ("id", "descid", "upid")] + [("flags", "i4"), ("updist", "f4"), ("pos", "f4", 6)] + [(n, "f4") for n in ("vmp", "lvmp", "mp", "m", "v", "r", "rank1", "rank2", "ra", "rarank", "A_UV", "sm", "icl", "sfr", "obs_sm", "obs_sfr", "obs_uv", "empty")])
        c = np.memmap(EXT + "/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", T, "r"); keep = []
        for i in range(0, len(c), 3000000):
            x = c[i:i + 3000000]; keep.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)]))
        c = np.concatenate(keep)
        if len(c) != len(b["lm"]) or np.abs(c["pos"][:, :3] - b["P"]).max() > 1e-6:                # not in the same order: join by place
            from scipy.spatial import cKDTree
            dd, j = cKDTree(c["pos"][:, :3]).query(b["P"]); assert dd.max() < 1e-6 and len(np.unique(j)) == len(j); c = c[j]
        o = np.argsort(c["id"]); k = np.minimum(np.searchsorted(c["id"][o], c["upid"]), len(o) - 1); hst = o[k]
        good = (c["upid"] >= 0) & (c["id"][hst] == c["upid"]) & b["cen"][hst] & (b["lm"][hst] >= 10.6) & (b["lm"] >= 9.95)
        s = np.flatnonzero(good); h = hst[s]; kpc = 1e3 * UA / UH
        D = b["P"][s].astype(float) - b["P"][h].astype(float); D -= UB * np.round(D / UB); D *= kpc
        r = np.sqrt((D * D).sum(1)); v = b["V"][s].astype(float) - b["V"][h].astype(float) + hub(UH, UOM, UA) * D; v2 = (v * v).sum(1) / 3
        M, R, Vm = b["M"][h].astype(float), b["Rv"][h].astype(float), c["v"][h].astype(float)
        cv = bisect(lambda x: .2162166 * x / mu(x), np.maximum(Vm ** 2 * R / (G * M), 1.0001), 2.17, 60.)       # concentration from the highest speed
        rc = crit(UH, UOM, UA)
        y2 = bisect(lambda y: -(M * mu(cv * y) / mu(cv)) / (4 / 3 * math.pi * (y * R) ** 3 * rc), np.full(len(M), -200.), .1, 2.)
        R2 = y2 * R; M2 = M * mu(cv * y2) / mu(cv); Vc2 = G * M * mu(cv * r / R) / mu(cv) / r
        cc = np.flatnonzero(b["cen"] & (b["lm"] >= 10.6))
        np.savez(p + ".tmp.npz", P=b["P"][s] / UB, d=r, x=r / R2, xv=r / R, u2=v2 / Vc2, vv=v2 / (G * M2 / R2), lost=(c["flags"][s] & 8) > 0, ls=b["lm"][s], lh=b["lm"][h], lMv=np.log10(M), lM=np.log10(M2), c2=cv * y2, host=h, ranked=np.sort(b["lm"])[::-1], ncen=len(cc))
        os.replace(p + ".tmp.npz", p)
    z = np.load(p); return {k: z[k] for k in z.files}


def factor(U):
    """(neighbours over lost) - 1 for each UM satellite"""
    i = np.clip(np.searchsorted([12.7, 13.2], U["lMv"]), 0, 2); j = np.clip(np.searchsorted([.15, .3, .5, .75], U["xv"]), 0, 4)
    return RAT[i, j] - 1


# ------------------------------------------------------------------ simulations with gas and stars
def inner_share():
    """share of M200 inside 0.3 r200c in UM-like halos, median, against log M200 (only for the cap on the centre's stars)"""
    U = um(); f = mu(.3 * U["c2"]) / mu(U["c2"]); e = np.arange(12., 14.81, .4)
    return e + .2, np.array([np.median(f[(U["lM"] >= a) & (U["lM"] < a + .4)]) for a in e])


def table(ms, pos, vel, md, cenof, M2, R2, M5, R5, box, conv, H, vol, prof=None):
    """satellites round centres. ms, md, M in Msun; pos in the unit of box, times conv = physical kpc; R physical kpc; vel peculiar km/s; H km/s per physical kpc; vol comoving Mpc^3;
    cenof = row of the centre of each galaxy's halo (its own row: it is a centre; -1: the centre is not in the list)"""
    U = um(); al = U["ranked"]; n = len(ms); o = np.argsort(-ms, kind="stable"); lm = np.empty(n)
    lm[o] = np.interp(np.arange(1, n + 1) * UVOL / vol, np.arange(1, len(al) + 1), al, right=0.)             # equal number per volume
    cen = cenof == np.arange(n); s = np.flatnonzero((cenof >= 0) & ~cen & (lm >= 9.95)); s = s[(lm[cenof[s]] >= 10.6) & (M2[cenof[s]] > 0)]; h_ = cenof[s]
    D = pos[s].astype(float) - pos[h_].astype(float); D -= box * np.round(D / box); D *= conv
    r = np.sqrt((D * D).sum(1)); v = vel[s].astype(float) - vel[h_].astype(float) + H * D; v2 = (v * v).sum(1) / 3
    m2, r2 = M2[h_], R2[h_]
    if prof is None:
        e, sh = inner_share(); st = np.minimum(ms[h_], .5 * m2 * np.interp(np.log10(m2), e, sh)); ma, ra = M5[h_], R5[h_]
    else:                                             # LHL1's own shape and cap (mass inside r2500c), for the known answer only
        ma, ra = prof[0][h_], prof[1][h_]; st = np.minimum(ms[h_], .5 * ma)
    c = bisect(lambda x: mu(x * ra / r2) / mu(x), np.clip((ma - st) / (m2 - st), 1e-3, .9999), .3, 80.); Vc2 = G * (st + (m2 - st) * mu(c * r / r2) / mu(c)) / r
    cc = np.flatnonzero(cen & (lm >= 9.95)); lmd = np.log10(np.maximum(md, 1e6)); mid, med = [], []
    for a in np.arange(9.95, 11.76, .1):              # median dark mass of centres of equal star mass
        k = (lm[cc] >= a) & (lm[cc] < a + .1)
        if k.sum() > 4: mid.append(a + .05); med.append(np.median(lmd[cc][k]))
    return dict(P=(pos[s] / box) % 1., d=r, x=r / r2, u2=v2 / Vc2, vv=v2 / (G * m2 / r2), ls=lm[s], lh=lm[h_], lM=np.log10(m2), host=h_, c2=c, w=v / np.sqrt(G * m2 / r2)[:, None], dark=lmd[s] - np.interp(lm[s], mid, med), ncen=int((cen & (lm >= 10.6)).sum()), vol=vol, capped=float(np.mean(st < ms[h_])), lowest=float(lm.min()))


BOXES = {"TNG300-1_84": (205000., 1 / 1.1973), "TNG300-1_99": (205000., 1.), "TNG300-1_78": (205000., 1 / 1.3), "TNG100-1_84": (75000., 1 / 1.1973), "TNG100-1_99": (75000., 1.)}


def tng(name, total=False):
    z = np.load(f"{EXT}/tng1/{name}.npy", allow_pickle=False); z = z[z["Subhalo_Flag"]]; box, a = BOXES[name]; h, om = .6774, .3089; u = 1e10 / h
    ident = z["Subhalo_id"].astype("i8"); o = np.argsort(ident); f = z["Group_FirstSub"].astype("i8"); k = np.minimum(np.searchsorted(ident[o], f), len(o) - 1); cenof = np.where(ident[o][k] == f, o[k], -1)
    ms = z["Subhalo_MassType_stars" if total else "Subhalo_MassInRadType_stars"].astype(float) * u
    pos = np.stack([z["Subhalo_Pos_" + x] for x in "xyz"], 1).astype(float); vel = np.stack([z["Subhalo_Vel_" + x] for x in "xyz"], 1).astype(float); g = lambda n: z["Group_" + n].astype(float)
    return table(ms, pos, vel, z["Subhalo_MassType_dm"].astype(float) * u, cenof, g("M_Crit200") * u, g("R_Crit200") * a / h, g("M_Crit500") * u, g("R_Crit500") * a / h, box, a / h, hub(h, om, a), (box / 1e3 / h) ** 3)


def eagle():
    z = np.load(EXT + "/tng1/RefL0100N1504_26.npy", allow_pickle=False); h, om, a, box = .6777, .307, 1 / 1.1827, 67770.; u = 1e10 / h
    g = z["Subhalo_GroupNumber"].astype("i8"); first = np.flatnonzero(z["Subhalo_SubGroupNumber"] == 0); o = first[np.argsort(g[first])]; k = np.minimum(np.searchsorted(g[o], g), len(o) - 1); cenof = np.where(g[o][k] == g, o[k], -1)
    c3 = lambda n: np.stack([z[f"Subhalo_{n}_" + x] for x in "xyz"], 1).astype(float); q = lambda n: z["FoF_Group_" + n].astype(float)
    return table(z["Subhalo_MassType_Star"].astype(float) * u, c3("CentreOfPotential"), c3("Velocity"), z["Subhalo_MassType_DM"].astype(float) * u, cenof, q("M_Crit200") * u, q("R_Crit200") * a / h, q("M_Crit500") * u, q("R_Crit500") * a / h, box, a / h, hub(h, om, a), (box / 1e3 / h) ** 3)


def simba(inner=2500):
    """Simba's catalogue; inner = 2500: shape from M200 and M2500 as LHL1; 500: this lane's shape"""
    import h5py
    with h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r") as f:
        g, hd, at = f["galaxy_data"], f["halo_data/dicts"], f["simulation_attributes"].attrs; a, box = float(at["scale_factor"]), float(at["boxsize"]); H = 68. * float(at["E_z"]) / 1e3
        ms = g["dicts/masses.stellar"][:].astype(float); pos, vel, p, cen = g["pos"][:].astype(float), g["vel"][:].astype(float), g["parent_halo_index"][:], g["central"][:].astype(bool)
        first = np.full(len(hd["masses.total"]), -1); q = np.flatnonzero(cen & (p >= 0)); first[p[q]] = q; cenof = np.where(p >= 0, first[np.maximum(p, 0)], -1)
        V = lambda n: hd["virial_quantities." + n][:].astype(float)[np.maximum(p, 0)] * (a if n[0] == "r" else 1.)
        M2 = np.where(V("m2500c") > 0, V("m200c"), 0.); prof = (V("m2500c"), V("r2500c")) if inner == 2500 else None
        return table(ms, pos, vel, np.ones(len(ms)), cenof, M2, V("r200c"), V("m500c"), V("r500c"), box, a, H, (box / 1e3) ** 3, prof=prof)


# ------------------------------------------------------------------ classes, speeds, fit
def cls(T, c):
    k = (T["d"] > 40) & (T["x"] >= EDGE[0]) & (T["x"] < EDGE[-1]) & (T["ls"] >= 9.95) & (T["lh"] >= 10.6)
    if c == "P": k = k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5)
    if c == "F": k = k & (T["ls"] < 10.6) & (T["lh"] < 11.7)
    return k


def rooms(P, n=3): i = np.minimum((P * n).astype(int), n - 1); return i @ np.array([1, n, n * n])
def cube(b, rm, v): return np.bincount(b * 27 + rm, v, NB * 27).reshape(NB, 27)
def lno(A): return A.sum(-1, keepdims=True) - A              # sums with one room left out
def jk(v): v = np.asarray(v, float); return np.sqrt(26 / 27 * ((v - v.mean(-1, keepdims=True)) ** 2).sum(-1))
def bins(T, k): return np.digitize(T["x"][k], EDGE) - 1


def gas_side(T, c, key="u2", add=None):
    """ln s per bin, its 27 left-out values, its error, numbers; add = (number, mean square) of satellites put back per bin"""
    k = cls(T, c); b, rm = bins(T, k), rooms(T["P"][k]); n, u = cube(b, rm, np.ones(k.sum())), cube(b, rm, T[key][k]); N, S, Nj, Sj = n.sum(1), u.sum(1), lno(n), lno(u); N0 = N
    if add is not None:
        m, q = add; N, S = N + m, S + m * q; Nj, Sj = Nj + (m * 26 / 27)[:, None], Sj + (m * q * 26 / 27)[:, None]
    y, J = .5 * np.log(S / N), .5 * np.log(Sj / Nj); return y, J, np.maximum(jk(J), 1 / np.sqrt(6 * N0)), N0


def um_side(U, c, q, key="u2", w=None):
    """UM's sums per bin and room of w, w u, w u f, w u f^2 (lost galaxies count q and move by 1 + t f)"""
    k = cls(U, c); b, rm, lost, u = bins(U, k), rooms(U["P"][k]), U["lost"][k], U[key][k]; f = np.where(lost, factor(U)[k], 0.); ww = np.where(lost, qnum(q, U["d"][k]), 1.) * (1. if w is None else w[k])
    return np.stack([cube(b, rm, ww * x) for x in (np.ones(len(f)), u, u * f, u * f * f)])


def um_ln(C, T): return .5 * np.log((C[1][..., None] + 2 * T * C[2][..., None] + T ** 2 * C[3][..., None]) / C[0][..., None])


def best(y, m, e, prior, T, use=slice(None)):
    """least chi-square over the common factor K (ln, 0 +- prior), for each t"""
    w = (1 / e ** 2)[use]; d = (y[:, None] - m)[use]; K = (w[:, None] * d).sum(0) / (w.sum() + 1 / prior ** 2); X = (w[:, None] * (d - K) ** 2).sum(0) + (K / prior) ** 2; j = int(X.argmin()); return float(T[j]), float(K[j]), float(X[j])


def solve(S, U, c, q="main", key="u2", prior=.05, use=slice(None), add=None, w=None, T=TGRID, both=False):
    y, Jy, e, N = gas_side(S, c, key, add); C = um_side(U, c, q, key, w); m = um_ln(C.sum(2), T); mj = um_ln(lno(C), T)
    eu = jk(um_ln(lno(C), np.zeros(1))[:, :, 0]); ef = np.hypot(e, eu) if both else e; t, K, X = best(y, m, ef, prior, T, use)
    eS = float(jk([best(Jy[:, i], m, ef, prior, T, use)[0] for i in range(27)])); eU = float(jk([best(y, mj[:, i], ef, prior, T, use)[0] for i in range(27)]))
    return dict(t=t, err=max(math.hypot(eS, eU), .05), eS=eS, eU=eU, K=K, chi2=X, y=y, e=e, eu=eu, N=N, m=m, T=T, edge=bool(t <= T[0] or t >= T[-1]))


def cell(T, k): return bins(T, k) * 3 + np.searchsorted(HC, T["lM"][k], side="right")


def stripped(S, U, c, q="main"):
    """marks the satellites of the gas simulation with the least dark mass for their stars, the same share as UM's lost ones in each bin and host class"""
    ks, ku = cls(S, c), cls(U, c); cs, cu = cell(S, ks), cell(U, ku); lost = U["lost"][ku]; w = np.where(lost, qnum(q, U["d"][ku]), 1.)
    sh = np.bincount(cu, w * lost, 12) / np.maximum(np.bincount(cu, w, 12), 1e-9); mark = np.zeros(ks.sum(), bool); dk = S["dark"][ks]
    for i in range(12):
        j = np.flatnonzero(cs == i); mark[j[np.argsort(dk[j], kind="stable")[:int(round(sh[i] * len(j)))]]] = True
    return ks, mark, sh


def direct(S, U, c, q="main", T=TGRID, use=slice(None)):
    """t_d: stripped over others in the gas simulation against lost over others in UM; no common factor, it cancels"""
    ks, mark, sh = stripped(S, U, c, q); b, rm, u = bins(S, ks), rooms(S["P"][ks]), S["u2"][ks]; A = [cube(b, rm, x) for x in (mark * 1., mark * u, ~mark * 1., ~mark * u)]
    ra = lambda a, s, n, o: .5 * np.log((s / a) / (o / n)); y = ra(*[x.sum(1) for x in A]); Jy = ra(*[lno(x) for x in A]); e = np.maximum(jk(Jy), 1 / np.sqrt(6 * A[0].sum(1)))
    k = cls(U, c); b, rm, lost, u = bins(U, k), rooms(U["P"][k]), U["lost"][k], U["u2"][k]; f, w = factor(U)[k], qnum(q, U["d"][k]) * lost
    C = np.stack([cube(b, rm, w * x) for x in (np.ones(len(f)), u, u * f, u * f * f)]); O = np.stack([cube(b, rm, ~lost * 1.), cube(b, rm, ~lost * u)]); g = lambda C_, O_: um_ln(C_, T) - .5 * np.log(O_[1] / O_[0])[..., None]
    m = g(C.sum(2), O.sum(2)); mj = g(lno(C), lno(O)); fit = lambda y_, m_: best(y_, m_, e, 1e-6, T, use); t, _, X = fit(y, m)
    eS = float(jk([fit(Jy[:, i], m)[0] for i in range(27)])); eU = float(jk([fit(y, mj[:, i])[0] for i in range(27)])); per = [float(T[np.abs(y[i] - m[i]).argmin()]) for i in range(NB)]
    return dict(t=t, err=max(math.hypot(eS, eU), .05), eS=eS, eU=eU, chi2=X, y=y, e=e, m=m, T=T, n=A[0].sum(1), per=per, share=sh, s_strip=np.sqrt(A[1].sum(1) / A[0].sum(1)), s_other=np.sqrt(A[3].sum(1) / A[2].sum(1)), edge=bool(t <= T[0] or t >= T[-1]))


def missing(S, U, c, q="main"):
    """satellites the gas simulation lacks per bin against what the real sky wants (UM's others + q x lost, per centre): share present, number lacking"""
    k = cls(U, c); w = np.where(U["lost"][k], qnum(q, U["d"][k]), 1.); want = np.bincount(bins(U, k), w, NB) / float(U["ncen"]) * S["ncen"]; n = np.bincount(bins(S, cls(S, c)), minlength=NB); return n / want, np.maximum(want - n, 0.)


def hostweights(S, U, c, q="main"):
    """weights that give UM's class the host masses (log M200, steps of 0.2) of the gas simulation's class"""
    e = np.arange(11.4, 15.41, .2); ks, ku = cls(S, c), cls(U, c); wq = np.where(U["lost"][ku], qnum(q, U["d"][ku]), 1.); a, b = np.histogram(S["lM"][ks], e)[0] / ks.sum(), np.histogram(U["lM"][ku], e, weights=wq)[0] / wq.sum()
    r = np.divide(a, b, out=np.zeros(len(a)), where=b > 0); w = np.zeros(len(U["x"])); w[ku] = r[np.clip(np.digitize(U["lM"][ku], e) - 1, 0, len(r) - 1)]; return w


def f3(v, d=3): return " ".join(f"{float(x):.{d}f}" for x in v)
