"""OPR7B gate G6 with the neighbours' halos. python3 -B b7_kids_nb.py pairs <0..4> (five parts), net <known|theta:mu> <foot> (parts), then python3 -B b7_kids_nb.py join <theta:mu ...>
Every catalogued galaxy within 230 Mpc in depth and near enough on the sky carries this action's own largest halo (mass factor k as the lens). The mean over a cell of the tangential shear of a point mass at distance d is exact: 4 G M/(pi (r2^2 - r1^2)) [2 ln(r2/max(r1, d)) - (1 if d lies in the cell)]. A halo is spread by moving its point: NDR random places drawn from its own mass profile (linear in mass, so the mean is right). The same sum with each lens put at the place of another one, drawn from all lenses lonely to 1.0 R_h as in the source (NSH draws), is taken off."""
from b7_kids import *
NDR, NSH = 4, 4; KN = np.array([1.0, 1.8, 3.0, 5.0, 9.0])
ra, de, zz, mm = catalogue(); cN = chi_of(zz); xN = uv(ra, de); Mn = 10 ** mm * (1 + 10 ** (-0.69 * mm + 6.63)); lMn = np.log10(Mn)
li0 = idx; W1 = np.where(lonely(1.0))[0]; at = np.r_[li0, W1]   # places: first the lenses themselves, then every lens lonely to 1.0 R_h (the source's pool for exchanging places)
xL = uv(l["ra"], l["dec"])[at]; selfr, selfd = l["ra"][at], l["dec"][at]; key = {(a, b): i for i, (a, b) in enumerate(zip(ra, de))}; me = np.array([key[(a, b)] for a, b in zip(selfr, selfd)]); cL = l["chi"][li0]; DA = cL / (1 + l["z"][li0]) * 1e3; mL = ML[li0]
rMk = lambda M, a0: np.sqrt(Go * M * Mo / a0) / Mp * 1e3
r1 = np.sqrt(Go * mL[:, None] * Mo / E[[b + 1 for b in BINS]][None]) / Mp * 1e3; r2 = np.sqrt(np.minimum(Go * mL[:, None] * Mo / E[BINS][None], R2)) / Mp * 1e3; okc = r2 > r1; r2 = np.where(okc, r2, r1 * 1.0001); RH = np.minimum(3, np.sqrt(Go * mL * Mo / 1e-15) / Mp) * 1e3
def pairs(i):
    """pair list of one set of places (0 the true ones, 1 to NSH exchanged ones), wide enough for the largest halo tried (share 59.5 M_b at k 9); kept in the scratch folder"""
    fn = f"{SC}/pairs_{i}.npz"
    if os.path.exists(fn): z = np.load(fn); return z["li"], z["jn"], z["d"]
    r_ = np.random.default_rng([7012, i]); n = len(li0); at_ = np.arange(n) if i == 0 else n + r_.permutation(len(W1))[:n]; xs, mes = xL[at_], me[at_]; LI, JN, DD = [], [], []; a0 = A0["canonical"]; X = 59.51
    for b0, b1 in ((7, 9.5), (9.5, 10.3), (10.3, 10.8), (10.8, 11.2), (11.2, 14)):
        ii = np.where((mm >= b0) & (mm < b1))[0]; T = cKDTree(xN[ii]); rt = np.sqrt(X * (X + 1)) * rMk(KN[-1] * Mn, a0); ext = rt[ii].max()
        for a in range(0, n, 500):
            s = slice(a, min(a + 500, n)); Ls = T.query_ball_point(xs[s], 2 * np.sin((RH[s] + ext) / DA[s] / 2)); c = np.array([len(q) for q in Ls])
            if c.sum() == 0: continue
            k = a + np.repeat(np.arange(len(c)), c); q = ii[np.concatenate([np.array(v, int) for v in Ls if v])]; g = (q != mes[k]) & (np.abs(cN[q] - cL[k]) < 230); k, q = k[g], q[g]; d = 2 * np.arcsin(np.minimum(np.linalg.norm(xN[q] - xs[k], axis=1) / 2, 1)) * DA[k]; g = d < RH[k] + rt[q]; LI.append(k[g]); JN.append(q[g]); DD.append(d[g])
    li, jn, d = np.concatenate(LI).astype(np.int32), np.concatenate(JN).astype(np.int32), np.concatenate(DD); np.savez(fn, li=li, jn=jn, d=d); return li, jn, d
def lib():
    import ctypes as C, subprocess
    so, src = SC + "/b7p.so", HERE + "/b7_pairs.c"
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", so, src, "-lm"])
    f = C.CDLL(so).nbterm; pd, pi = C.POINTER(C.c_double), C.POINTER(C.c_int); f.argtypes = [C.c_long, pi, pi, pd, pd, pd, pd, C.c_double, pd, pd, pd, C.c_int, C.c_uint64, pd]; f.restype = None; return f, pd, pi
def term(i, a0, Xf):
    """per lens and cell, for each k of KN: 4 G <shear mass> in m/s^2"""
    f, pd, pi = lib(); li, jn, d = pairs(i); out = np.zeros((len(KN), len(li0), 10)); D_ = lambda a: a.ctypes.data_as(pd); A_, B_ = np.ascontiguousarray(np.where(okc, r1, 1.0)), np.ascontiguousarray(np.where(okc, r2, 0.0)); ndr = NDR
    for ik, k in enumerate(KN): X = np.ascontiguousarray(Xf(lMn + np.log10(k)) * 1.0); rM = np.ascontiguousarray(rMk(k * Mn, a0)); f(len(li), li.ctypes.data_as(pi), jn.ctypes.data_as(pi), D_(d), D_(A_), D_(B_), D_(RH), float(k), D_(X), D_(rM), D_(Mn), ndr, 7012 + 10 * i + ik, D_(out[ik]))
    return out * 4 * Go * Mo / (Mp / 1e3) ** 2, len(li)
import functools
@functools.lru_cache(None)
def share(tag, f):
    if tag == "known": X = dict(canonical=59.4861, alt=59.5029)[f]; return lambda q: np.full(np.shape(q), X)
    th, mu = (float(v) for v in tag.split(":")); return Xof(A0[f], mu, th)[0]
def net(tag, f):
    """true places minus the mean of the exchanged ones; kept in the scratch folder so members can run side by side"""
    fn = f"{SC}/net_{tag.replace(':', '-')}_{f}.npz"
    if not os.path.exists(fn): t, n = term(0, A0[f], share(tag, f)); np.savez(fn, t=t - sum(term(i, A0[f], share(tag, f))[0] for i in range(1, NSH + 1)) / NSH, n=n)
    z = np.load(fn); return z["t"], int(z["n"])
def extra_of(t):
    """patch sums at every k of the fit's grid, linear in ln k of the term per unit k"""
    pa = patch[li0]; W = p["WW"][li0][:, BINS]; ex = {}
    for nm, sel in (("all", np.ones(len(li0), bool)), ("late", typ == 0), ("early", typ == 1)):
        s = np.array([[np.bincount(pa[sel], (W * t[ik])[sel, c], NP_) / KN[ik] for c in range(10)] for ik in range(len(KN))]).transpose(0, 2, 1); q = np.empty((len(KK),) + s.shape[1:])
        for i, k in enumerate(KK): f = np.interp(np.log(k), np.log(KN), np.arange(len(KN))); a = min(int(f), len(KN) - 2); q[i] = k * ((1 - f + a) * s[a] + (f - a) * s[a + 1])
        ex[nm] = q
    return ex
if __name__ == "__main__":
    if sys.argv[1] == "pairs": print(len(pairs(int(sys.argv[2]))[0])); sys.exit()
    if sys.argv[1] == "net": net(sys.argv[2], sys.argv[3]); sys.exit()
    O = []; P_ = lambda s: (O.append(s), print(s, flush=True)); RES = {}; bad = False
    for f, ref in (("canonical", (-1.141, -1.459, -0.651)), ("alt", (-0.232, -1.231, 0.214))):
        t, n = net("known", f); r = grade(A0[f], share("known", f), extra_of(t)); v = (r["all"]["z"], r["late"]["z"], r["early"]["z"]); w = max(abs(a - b) for a, b in zip(v, ref)); bad |= w > 0.3; P_(f"{f} share 59.5 with neighbours ({n:,} pairs): {line(r)}; MK1's {ref}; largest difference {w:.3f} errors (line 0.3)")
    P_("KNOWN ANSWER " + ("FAIL" if bad else "PASS"))
    if not bad:
        for tag in sys.argv[2:]:
            th, mu = (float(v) for v in tag.split(":"))
            for f in A0: t, n = net(tag, f); r = grade(A0[f], share(tag, f), extra_of(t)); r0 = json.load(open(HERE + "/b7_kids.json"))[f"{f}|{th:g}|{mu:g}"]; RES[f"{f}|{th:g}|{mu:g}"] = r; P_(f"theta {th:g} {f} mu_L {mu:g} with neighbours ({n:,} pairs): {line(r)}; own halo only: largest {r0['worst']:.2f}, with neighbours {r['worst']:.2f}")
        json.dump(RES, open(HERE + "/b7_kids_nb.json", "w"), indent=0)
    open(HERE + "/b7_kids_nb.out", "w").write("\n".join(O) + "\n")
