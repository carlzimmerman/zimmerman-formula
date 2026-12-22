"""BRC2 rows G10a, G10b: the added pulls on the 175 SPARC galaxies.   nice -n 10 python3 -B sparc.py cache | solve   ($BRC2_SCRATCH holds the cache; solve writes sparc_pulls.npz there, not committed)
Matter: QX8's arrays (upper half, doubled), all cells in radius and height; UGC02953's gas refitted (`robust` of PKW's quick_look/fix.py, read, not rewritten). Halos: blw6_lib's m200 and coldin.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, pickle, sys, time
from balls import *
import warnings; warnings.filterwarnings("ignore")
P7 = os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"); SC = os.environ.get("BRC2_SCRATCH", os.path.join(HERE, "cache"))
_a = sys.argv; sys.argv = ["x"]; sys.path[:0] = [P7, os.path.join(REPO, "closure_2026_12_22", "BLW_window_law", "BLW6_with_cold")]
import spd1 as SP, blw6_lib as L6                                                          # grader, loader; counted halos
sys.argv = _a; Q8, NODES = SP.Q8, SP.NODES; KEYS = ("Mg", "Md", "Mb"); VK = ("gas", "disk", "bul")
wt = lambda U: np.array([1., U, 1.4 * U])


def refit(q, g, dep, C):
    import scipy.sparse.linalg as spla; from scipy.optimize import lsq_linear
    src = open(os.path.join(REPO, "closure_2026_12_22", "PKW_peaked_windows", "quick_look", "fix.py")).read(); ns = dict(np=np, math=math, Q8=Q8, A=Q8.A, spla=spla, lsq_linear=lsq_linear, y=np.sign(q["Vgas"]) * q["Vgas"] ** 2); exec(src[src.index("def robust"):src.index("Mg,x,fit=")], ns)
    M, _, fit = ns["robust"](q, g, dep); return dict(C, Mg=M, v2=dict(C["v2"], gas=fit))


def matter(q, grid):
    g = Q8.grid_for(q, grid); dep = Q8.Dep(g); C = Q8.components(q, g, dep); return g, refit(q, g, dep, C) if q["name"] == "UGC02953" else C


def bundle(q, gC, dr=0.02):
    g, C = gC
    rc = np.exp(g.xc); tc = .5 * (g.tf[1:] + g.tf[:-1]); R, z = rc[:, None] * np.sin(tc)[None], rc[:, None] * np.cos(tc)[None]; r = rgrid(LCUT, max(60 * q["R"][-1], 4e3), dr); ed = np.exp(g.xf); lr = np.log(r); b = dict(r=r, R=np.asarray(q["R"], float), name=q["name"], v2=np.array([C["v2"][k] for k in VK]))
    b["mass"] = np.array([2 * C[k].sum() for k in KEYS]); b["M"] = np.array([np.interp(lr, np.log(ed), np.concatenate([[0], np.cumsum(2 * C[k].sum(1))])) for k in KEYS]); b["mom"] = {f: moments(R, z, [2 * C[k] for k in KEYS], r, f) for f in ((F3, 5.) if dr == .02 else (F3,))}
    s = r * r / F3; ring = []
    for k, h in zip(KEYS, (Q8.ZG, float(np.mean(C["zd"])), 0.)): S = np.exp(-rc[None] ** 2 / 2 / s[:, None]) @ np.vstack([2 * C[k].sum(1), 2 * C[k].sum(1) * rc ** 2]).T; f = np.sqrt(s / (s + h * h)); ring.append([S[:, 0] * f, S[:, 1] * f, S[:, 0] * f * s * h * h / (s + h * h)])
    b["ring"] = np.array(ring); return b


def cache_one(i):
    out = os.path.join(SC, f"b{i:03d}.pkl")
    if not os.path.exists(out):
        q = Q8.load_sparc()[i]; m = matter(q, Q8.GRID); o = dict(base=bundle(q, m))
        if i % 15 == 0: o["fine"] = bundle(q, matter(q, Q8.LADDER), dr=.01); o["fine_r"] = bundle(q, m, dr=.01)
        pickle.dump(o, open(out + ".tmp", "wb")); os.replace(out + ".tmp", out)
    return i


def halo(Mb, r):
    M2 = float(L6.m200(Mb)); return L6.coldin(M2, r, 0.), L6.shells(M2, 0., 240)


def pulls(b, U, f, cold=True, mom=None, q=Q, F=F3, X=(XB, XM), sigma=SIGMA, answered=False, full=False):
    """extra pulls at the data radii in (km/s)^2/kpc: dict N, c, T1, T2 (T2 on the baryons alone if cold is off), D and the push parts"""
    a0 = A0K[f]; r, R = b["r"], b["R"]; w = wt(U); Mb = w @ b["M"]; mo = np.tensordot(w, b["mom"][F] if mom is None else b[mom], axes=1); kb, km = kernels(q, F, sigma); C = np.zeros_like(r); hm = 0.; lR = np.log(R); lr = np.log(r)
    if cold: C, (ha, hmass) = halo(w @ b["mass"], r)
    T1 = Term(r, Mb, C, mo, kb, a0, X[0], RHOB, q, F); C0 = C
    if cold and answered:
        c0 = G * C0 / r ** 2; gb = G * Mb / r ** 2
        for _ in range(12): y = c0 + gb - T1.D * T1.open; C1 = np.maximum.accumulate(C0 * L6.answer(y, c0)); d = np.abs(C1 / C - 1).max(); C = .5 * (C + C1); T1 = Term(r, Mb, C, mo, kb, a0, X[0], RHOB, q, F)
        hmass = np.diff(np.interp(np.log(np.maximum(np.concatenate([[1e-9], ha]), 1e-9)), lr, C, left=0.)) if True else hmass
    if cold: hm = shellmoments(ha, hmass, r, F)
    o = dict(N=(w @ b["v2"]) / R, c=G * np.interp(lR, lr, C) / R ** 2); (d1, _), (p1, _) = T1.pull(R, 0., True); o["T1"] = d1 + p1; o["push1"] = p1; o["D1"] = np.interp(lR, lr, T1.D)
    if km is not None and full: T2 = Term(r, Mb + C, 0 * r, mo + hm, km, a0, X[1], RHOM, q, F); (d2, _), (p2, _) = T2.pull(R, 0., True); o["T2"] = d2 + p2; o["push2"] = p2
    if full: bad = ~T1.ok & (Mb > 1e-3 * Mb[-1]); o["hollow"] = float(r[bad].max()) if bad.any() else 0.
    return o


def solve_one(i):
    z = pickle.load(open(os.path.join(SC, f"b{i:03d}.pkl"), "rb")); b = z["base"]; n = len(b["R"]); o = {}
    for f in FOOT:
        for iu, U in enumerate(NODES):
            m, a, g, g2 = pulls(b, U, f, full=True), pulls(b, U, f, cold=False, full=True), pulls(b, U, f, mom="ring"), pulls(b, U, f, cold=False, mom="ring"); an = pulls(b, U, f, answered=True, full=True); c0 = m["c"]
            Mb_ = wt(U) @ b["M"]; yb = G * np.interp(np.log(b["R"]), np.log(b["r"]), Mb_) / b["R"] ** 2; row = dict(N=m["N"], c=c0, T1h=m["T1"], T2h=m["T2"], T1a=a["T1"], T2a=a["T2"], push1h=m["push1"], push1a=a["push1"], D1=m["D1"], T1h_ring=g["T1"], T1a_ring=g2["T1"], c_ans=an["c"], T1_ans=an["T1"], T2_ans=an["T2"], c_ansN=c0 * L6.answer(c0 + yb, c0), hollow=np.full(n, m["hollow"]))
            for tag, kw in dict(q25=dict(q=.25), q100=dict(q=1.), s5=dict(F=5.), X1=dict(X=(1., 1.)), X10=dict(X=(10., 1.)), sig3=dict(sigma=.03), sig8=dict(sigma=.08)).items(): v = pulls(b, U, f, full=True, **kw); row["v_" + tag] = v["T1"] + v["T2"]
            for k in ("fine", "fine_r"):
                if k in z: v = pulls(z[k], U, f, full=True); w = pulls(z[k], U, f, cold=False); row[k + "_h"] = v["N"] * 0 + m["N"] + v["c"] + v["T1"] + v["T2"]; row[k + "_a"] = m["N"] + w["T1"]
            for k, v in row.items(): o.setdefault(f"{f}|{k}", np.zeros((len(NODES), n)))[iu] = v
    return i, o


if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(SC, exist_ok=True); n = len(Q8.load_sparc()); t0 = time.time(); D = {}
    with Pool(2) as p:
        for k, x in enumerate(p.imap_unordered(cache_one if sys.argv[1] == "cache" else solve_one, range(n)), 1):
            if sys.argv[1] == "solve": D.update({f"{x[0]:03d}|{a}": v for a, v in x[1].items()})
            if k % 25 == 0 or k == n: print(f"{k}/{n} [{time.time() - t0:.0f} s]", flush=True)
    if sys.argv[1] == "solve": np.savez_compressed(os.path.join(SC, "sparc_pulls.npz"), **{a: v.astype(np.float32) for a, v in D.items()})
