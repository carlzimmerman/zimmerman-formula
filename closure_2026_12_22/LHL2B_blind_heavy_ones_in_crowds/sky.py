"""LHL2B: simulated skies of crowds of heavy galaxies, any direction. Blind second program, own code.
  python3 -B sky.py cat            the box's heavy galaxies with host, mark 'lost' and speed change per unit t
  python3 -B sky.py um [WRONG]     96 directions, all t, three amounts of lost galaxies (WRONG: marks on other satellites)
  python3 -B sky.py simba          the gas simulation the same way
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np; np.seterr(divide='ignore', over='ignore', invalid='ignore')     # false alarms of this machine's matrix product; results are checked to be finite
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); EXT = os.path.join(os.path.dirname(UP), "_external_data"); OUT = EXT + "/lhl2b"
LO = 10.6; TT = (-.5, 0., .5, 1., 1.5, 2.); QN = ("main", "one", "half"); NV = 96
QD, QM = np.array([60., 100., 150., 250.]), np.array([.32, .55, .75, .92, 1.])
def share(q, d):
    m = QM[np.searchsorted(QD, d, "right")]; return m if q == "main" else np.ones(len(d)) if q == "one" else .5 * m
RAT = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22], [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92], [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])
def directions(n):
    k = np.arange(n) + .5; z = k / n; p = math.pi * (1 + 5 ** .5) * k; s = np.sqrt(1 - z * z); return np.c_[s * np.cos(p), s * np.sin(p), z]        # half a sphere, evenly
def catalogue():
    DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
    z = np.load(EXT + "/ktp1/sc/simbase.npz"); k = z["lm"] >= LO; P0, V0, lm = z["P"][k], z["V"][k], z["lm"][k]
    d = np.memmap(EXT + "/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", DT, "r"); g = []
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)]))
    g = np.concatenate(g); q, j = cKDTree(g["pos"][:, :3]).query(P0); assert q.max() < 1e-6 and len(np.unique(j)) == len(j); s = g[j]; assert np.abs(s["pos"][:, 3:] - V0).max() < .1
    need = np.unique(s["upid"][s["upid"] >= 0]); H = []                                                      # hosts looked up in the full file, whatever their star mass
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; H.append(np.array(x[np.isin(x["id"], need)]))
    H = np.concatenate(H); H = H[np.argsort(H["id"])]; w = np.clip(np.searchsorted(H["id"], s["upid"]), 0, len(H) - 1); ok = H["id"][w] == s["upid"]; h = H[w]
    a, hh, om = .842842, .678, .307; E = math.sqrt(om / a ** 3 + 1 - om); hub = 100 * E * a                   # km/s per box unit (comoving Mpc/h)
    D = P0.astype(float) - h["pos"][:, :3]; D -= 250 * np.round(D / 250); W = V0.astype(float) - h["pos"][:, 3:] + hub * D; r = np.sqrt((D ** 2).sum(1)); lost = (s["flags"] & 8) > 0
    # host mass and radius: simbase's own where the host is in it (its units are Msun and physical kpc), else the file's m (Msun) and r (comoving kpc/h)
    M = h["m"].astype(float); Rv = h["r"].astype(float); b, jb = cKDTree(z["P"]).query(h["pos"][:, :3]); inb = ok & (b < 1e-6); print("mass and radius, file over simbase:", np.median(M[inb] / z["M"][jb][inb]), np.median(Rv[inb] / z["Rv"][jb][inb]), "hosts not in simbase", int((ok & ~inb).sum()))
    fm, fr = np.median(M[inb] / z["M"][jb][inb]), np.median(Rv[inb] / z["Rv"][jb][inb]); M /= fm; Rv /= fr; M[inb], Rv[inb] = z["M"][jb][inb], z["Rv"][jb][inb]; dk = r * 1e3 * a / hh
    f = RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), np.log10(M)) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], dk / Rv) - 1, 0, 4)] - 1
    print("heavy galaxies", len(lm), "satellites", int(ok.sum()), "lost", int(lost.sum()), "lost without a host", int((lost & ~ok).sum()), "median distance of lost, kpc", np.median(dk[lost & ok]), "median f of lost", np.median(f[lost & ok]))
    np.savez(OUT + "/cat.npz", P=P0.astype(float) % 250, V=V0.astype(float), lm=lm, lost=lost, sat=ok, d=dk, A=np.where(ok[:, None], f[:, None] * W, 0.), hub=hub, kpc=1e3 * a / hh, L=250.)
def simba():
    import h5py; f = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, at = f["galaxy_data"], f["simulation_attributes"].attrs; a, bx, E = float(at["scale_factor"]), float(at["boxsize"]), float(at["E_z"])
    ms = g["dicts/masses.stellar"][:]; al = np.sort(np.load(EXT + "/ktp1/sc/simbase.npz")["lm"])[::-1]; o = np.argsort(-ms); lm = np.zeros(len(ms)); vol = (250 / .678) ** 3 / (bx / 1e3) ** 3; print("Simba: a, box, E, h", a, bx, E, float(at["hubble_constant"]) if "hubble_constant" in at else "")
    lm[o] = np.interp(np.arange(1, len(ms) + 1) * vol, np.arange(1, len(al) + 1), al, right=0.); k = lm >= LO; L = bx / 1e3; print("heavy galaxies", int(k.sum()))
    return dict(P=(g["pos"][:][k].astype(float) / 1e3) % L, V=g["vel"][:][k].astype(float), lm=lm[k], lost=np.zeros(k.sum(), bool), sat=np.zeros(k.sum(), bool), d=np.zeros(k.sum()), A=np.zeros((k.sum(), 3)), hub=68 * E * a, kpc=1e3 * a, L=L)
def select(i, j, R, dv, lm, n):
    """pairs i (centre) to j, |dv| < 2000: the page's crowds. Gives the kept rows and N of the centre"""
    near = np.abs(dv) < 1500; heavier = np.zeros(n, bool); heavier[i[near & (lm[j] > lm[i])]] = True; N = np.bincount(i[near], minlength=n); dl = lm[i] - lm[j]
    k = np.flatnonzero((lm[i] < 12) & ~heavier[i] & (N[i] >= 2) & (dl >= 0) & (dl <= .5) & (R >= 50) & (R < 800) & ~((R >= 350) & (R < 400))); return k, N[i[k]]
def view(c, u, seed, tt=TT, qn=QN, miss=.2, err=15.):
    L, hub, kpc = float(c["L"]), float(c["hub"]), float(c["kpc"]); n = len(c["lm"]); pad = 45 / (.678 if L < 200 and kpc < 1000 else 1.); rng = np.random.default_rng(seed)
    if "pd" not in c:
        q, ix = [c["P"]], [np.arange(n)]
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for e in (-1, 0, 1):
                    if (a, b, e) == (0, 0, 0): continue
                    X = c["P"] + np.array([a, b, e]) * L; k = ((X > -pad) & (X < L + pad)).all(1); q.append(X[k]); ix.append(np.flatnonzero(k))
        c["pd"] = (np.concatenate(q), np.concatenate(ix))
    X, ix = c["pd"]; e1 = np.cross(u, [1., 0, 0] if abs(u[0]) < .7 else [0, 1., 0]); e1 /= np.linalg.norm(e1); e2 = np.cross(u, e1); xy = np.c_[X @ e1, X @ e2]; z = X @ u
    see = rng.random(n) > miss; uq = rng.random(n); eps = rng.normal(size=n) * err / math.sqrt(2); use = np.flatnonzero(see); m = np.flatnonzero(see[ix])                     # 15 km/s on a difference
    S = cKDTree(xy[use]).sparse_distance_matrix(cKDTree(xy[m]), 1000 / kpc, output_type="ndarray"); i = use[S["i"]]; J = m[S["j"]]; dz = z[J] - z[i]; k = (np.abs(dz) * hub < 4200) & (J != i); i, J, dz, R = i[k], J[k], dz[k], S["v"][k] * kpc; j = ix[J]; v0 = (c["V"] @ u) + eps; ac = (c["A"] @ u) * c["lost"]; out = []
    for q in qn:
        kp = ~c["lost"] | (uq < share(q, c["d"])); s = np.flatnonzero(kp[i] & kp[j]); a, b = i[s], j[s]
        for t in tt:
            v = v0 + t * ac; dv = v[b] - v[a] + hub * dz[s]; w = np.flatnonzero(np.abs(dv) < 2000); r, N = select(a[w], b[w], R[s][w], dv[w], c["lm"], n); r = w[r]
            out.append(np.c_[np.full(len(r), qn.index(q)), np.full(len(r), tt.index(t)), a[r], N, R[s][r], dv[r], c["lost"][b[r]]].astype("f4"))
    out = np.concatenate(out); assert np.isfinite(out).all(); return out
_c = {}
def job(x):
    kind, v = x; 
    if kind not in _c:
        if kind == "simba": _c[kind] = simba()
        else:
            z = np.load(OUT + "/cat.npz"); c = {k: z[k] for k in z.files}
            if kind == "wrong": s = np.flatnonzero(c["sat"]); c["lost"] = c["lost"] & ~c["sat"]; m = z["lost"][s]; c["lost"][s] = np.random.default_rng(11).permutation(m)
            _c[kind] = c
    U = directions(NV); return view(_c[kind], U[v], 1000 + v, **(dict(tt=(0.,), qn=("one",)) if kind == "simba" else dict(qn=("main",)) if kind == "wrong" else {}))
if __name__ == "__main__":
    md = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
    if md == "cat": catalogue(); sys.exit()
    kind = "wrong" if "WRONG" in sys.argv else md
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(2) as ex: A = list(ex.map(job, [(kind, v) for v in range(NV)]))
    v = np.repeat(np.arange(NV), [len(a) for a in A]); A = np.concatenate(A); np.savez(f"{OUT}/{kind}.npz", A=A, v=v.astype("i2")); print(kind, "rows", len(A), "per view at t 0", (A[:, 1] == (1 if kind != "simba" else 0)).sum() / NV)
