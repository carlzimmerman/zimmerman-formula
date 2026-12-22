"""RDS1, addendum A2: the sharper disc test. Errors of the tables go into each disc's forecast (120 forecasts per disc, likelihood = their mean); made-up skies say what the statistic T(A) = 2 [ln L(0) - ln L(A)] is worth.
python3 -B rds1_sharp.py mock <foot> <halo> <live1|live2> <part> <parts> [h slope err [x1|i]]   ->  _external_data/rds1/sharp_mock_*.npz ; 'mock' prints nothing about the real sky
                         real <foot> <halo> <live1|live2> <parts> [h slope err [x1|i|plant]]       ->  rds1_sharp_*.out (joins the mocks); plant = control, a bend of the table's size put on the real sky: must not be ruled out
halo = table, c1 .. c5. Rules: FROZEN_CRITERIA_ADDENDUM_2.md. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
from rds1_lib import *; import time, json; from scipy.optimize import minimize; t0 = time.time(); mode, foot, halo, md = sys.argv[1:5]; a_ = sys.argv[5:]; fi = FOOT.index(foot); NK, NS = 120, 60
if mode == "mock": part, parts = int(a_[0]), int(a_[1]); a_ = a_[2:]
else: parts = int(a_[0]); a_ = a_[1:]
h, g, EX = (float(a_[0]), float(a_[1]), float(a_[2])) if len(a_) >= 3 else (0.2, 0.5, 1.0); cut = a_[3] if len(a_) > 3 else ""; tag = f"{foot}_{halo}_{md}_{h}_{g}_{EX}" + (f"_{cut}" if cut in ("x1", "i") else "")
SO, SR, SHM, SHC = (EX * s for s in (0.2, 0.1, 0.2, 0.1)); F = fitter(foot, "mock" if mode == "mock" else "real"); w, e = F["data"]("r"); wi, ei = F["data"]("i"); oki = N["ok_i"][I]; nd = len(w); AS = (0.0, 0.55, 1.0)
fm = np.load(ED + "/fc_main.npz")["dA"][:, :, fi]; tr = fm[:, :, 0]; med = np.median(np.linalg.norm(fm, axis=2), 1); siz = np.linalg.norm(fm, axis=2).mean(1); Z = [np.load(os.path.join(XD, f"scatter_{k}.npz")) for k in range(4)]; ix = np.concatenate([z["idx"] for z in Z]); ob = np.concatenate([z["D"] for z in Z])[:, 1, :, fi]; tb = tr[ix].mean(1)
er = (ob.mean(1) - tb) * np.sign(tb) / np.where(siz[ix] > 0, siz[ix], np.inf); assert np.abs(er).max() < 10; o = np.argsort(siz[ix]); rk = np.searchsorted(siz[ix][o], siz); Mc, Rc, rc = counted(); M, R2, rs = (M0, R0, rs0) if halo == "table" else (AMOUNT[foot][int(halo[1]) - 1] * Mc, Rc, rc); be = np.polyfit(np.log10(Mb), np.log10(M), 1)[0]
# the bend per pull as a function of the four errors: exact at 1 + 24 sets of errors per disc, a quadratic in the four logs between them (checked below), so that thousands of forecasts per disc cost little
def poly(u): return np.concatenate([np.ones((1,) + u.shape[1:]), u] + [(u[i] * u[j])[None] for i in range(4) for j in range(i, 4)])
def table_of_bends():
    fn = os.path.join(XD, f"sharp_poly_{foot}_{halo}_{h}_{g}.npz")
    if os.path.exists(fn): z = np.load(fn); return {k: z[k] for k in z.files}
    rng = np.random.default_rng(5); u = np.concatenate([np.zeros((4, 1)), rng.uniform(-2.2, 2.2, (4, 30))], 1); D_ = {k: [] for k in ("rigid", "live1", "live2")}
    for j in range(u.shape[1]):
        f1, f2, fh, fc = 10 ** (np.array([0.2, 0.1, 0.2, 0.1]) * u[:, j]); Mo = M * f1 ** be * fh; c = (Mo / M) ** (1 / 3); b = bends_raw(foot, h, g, Mb * f1, T50 * f2, Mo, R2 * c, rs * c * fc, OB, KAP[h]); [D_[k].append(b[k]) for k in D_]
    X = poly(u); out = {}
    for k in D_: Y = np.log(np.maximum(np.array(D_[k]), 1e-3)); co, *_ = np.linalg.lstsq(X[:, :25].T, Y[:25], rcond=None); res = X[:, 25:].T @ co - Y[25:]; out[k] = co; out[k + "|err"] = np.nanpercentile(np.abs(res), [50, 95])
    np.savez(fn[:-4] + f".{os.getpid()}.npz", **out); os.replace(fn[:-4] + f".{os.getpid()}.npz", fn); return out
PB = table_of_bends(); co = PB[md]
def errs(rng, n):
    """n sets of errors for every disc: log10-unit deviates (sd 1 at EX = 1) of the four table entries, and the pull's error over its mean size"""
    u = EX * rng.normal(size=(4, n, nd)); don = o[np.clip(rk + rng.integers(-20, 21, (n, nd)), 0, len(o) - 1)]; return u, EX * er[don]
def blur(u): return np.exp(np.einsum("pd,pnd->nd", co, poly(np.clip(u, -4, 4))) - 0)          # bend per pull, [set, disc]
S0 = np.sign(tr.mean(1)); B0 = np.exp(co[0]); k = (med < 0.5 * largest(Mb, size(KAP[h]), M, R2, rs)) & np.isfinite(B0) & np.isfinite(w) & np.isfinite(e); LG = lambda r, v: -0.5 * (r * r / v + np.log(2 * np.pi * v))
def forecasts(rng, u0, p0):
    """120 forecasts per disc from tables that carry the errors (u0, p0): [disc, 120]"""
    u, p = errs(rng, NK); d = rng.integers(0, 24, (NK, nd)); a = tr[np.arange(nd), d] + ((p0 + p) * siz * S0); return (a * blur(u0[:, None] + u)).T
class Sky:
    def __init__(s, y, ey, G, kk): s.y, s.e2, s.G, m = y[kk], ey[kk] ** 2, G[kk].astype(np.float32), np.abs(G[kk].mean(1)); s.b = np.digitize(m, np.percentile(m, [75, 95, 99])); s.x = None
    def nll(s, p, A):
        """minus ln L and its exact slopes (offset, outlier share, outlier width, four core widths)"""
        fo, so = 1 / (1 + math.exp(-p[1])), math.exp(p[2]); cw = np.exp(p[3:7])[s.b]; v = cw ** 2 + s.e2; r = s.y - p[0] * 1e-4; vo = so ** 2 + s.e2
        if A == 0: c, m1, m2 = LG(r, v), r, r * r
        else:
            u = r[:, None].astype(np.float32) - np.float32(A) * s.G; q = (-0.5 / v)[:, None].astype(np.float32) * u * u; t = q.max(1); W = np.exp(q - t[:, None]); Zw = W.sum(1); c = t + np.log(Zw / W.shape[1]) - 0.5 * np.log(2 * np.pi * v); W *= u; m1 = W.sum(1) / Zw; W *= u; m2 = W.sum(1) / Zw
        a, b = math.log(1 - fo) + c, math.log(fo) + LG(r, vo); l = np.logaddexp(a, b); po = np.exp(b - l); pc = 1 - po; dv = pc * (m2 / v ** 2 - 1 / v) / 2; dq = po * (r * r / vo ** 2 - 1 / vo) / 2
        g = np.r_[1e-4 * (pc * m1 / v + po * r / vo).sum(), (po - fo).sum(), 2 * so ** 2 * dq.sum(), np.bincount(s.b, 2 * cw ** 2 * dv, 4)]
        return -l.sum(), -g
    def best(s, A):
        x = np.array([0, -2.5, math.log(4e-3)] + [math.log(9e-4)] * 4) if s.x is None else s.x; q = minimize(s.nll, x, args=(A,), jac=True, method="L-BFGS-B", bounds=F["LO"][1:], options=dict(ftol=1e-10)); s.x = q.x if s.x is None else s.x; return q.fun
    def T(s): z = s.best(0.0); return [2 * (s.best(A) - z) for A in (0.55, 1.0)]
y1, e1 = (wi, ei) if cut == "i" else (w, e)
def kept(G):
    """discs used with these forecasts: SYN14's rules, and the cut of the attack (seen by the observer)"""
    kk = k & np.isfinite(G).all(1) & np.isfinite(y1) & np.isfinite(e1) & (oki if cut == "i" else True)
    if cut == "x1": m = np.abs(G.mean(1)); kk = kk & (m < np.percentile(m[kk], 99))
    return kk
if mode == "mock":
    c0 = np.median(y1[k & np.isfinite(y1)]); R = []
    for r in range(part, NS, parts):
        rng = np.random.default_rng([51, fi, len(halo), r]); u0, p0 = errs(rng, 1); G = forecasts(rng, u0[:, 0], p0[0]); y0 = (y1 - c0) * rng.choice([-1, 1], nd); b = tr[np.arange(nd), rng.integers(0, 24, nd)] * B0; kk = kept(G); R.append([r] + [t for A in AS for t in Sky(y0 + A * np.nan_to_num(b), e1, G, kk).T()])
    np.savez(os.path.join(XD, f"sharp_mock_{tag}_{part}.npz"), R=np.array(R)); print(f"mock {tag} part {part}: {len(R)} skies, {time.time()-t0:.0f} s; quadratic against exact bends, 50 and 95 per cent {PB[md+'|err'].round(3)}", flush=True); sys.exit(0)
L = []
def P(*a): s = " ".join(map(str, a)); L.append(s); print(s, flush=True)
R = np.concatenate([np.load(os.path.join(XD, f"sharp_mock_{tag}_{p}.npz"))["R"] for p in range(parts)]); rng = np.random.default_rng([52, fi]); G = forecasts(rng, np.zeros((4, nd)), np.zeros(nd)); kk = kept(G); y, ey = y1, e1
if cut == "plant": y = (w - np.median(w)) * rng.choice([-1, 1], nd) + tr[np.arange(nd), rng.integers(0, 24, nd)] * np.nan_to_num(B0)
Tr = Sky(y, ey, G, kk).T(); hw = lambda v: max(v.std(ddof=1), 0.5 * np.diff(np.percentile(v, [16, 84]))[0]); J = {0.0: R[:, 1:3], 0.55: R[:, 3:5], 1.0: R[:, 5:7]}; out = []
P(f"RDS1 sharp test, {foot}, {halo}, {md}, h {h}, slope {g}, table errors x {EX}{', cut '+cut if cut else ''}: {kk.sum()} discs, {len(R)} made-up skies of each kind; quadratic against exact bends, 50 and 95 per cent {PB[md+'|err'].round(3)}")
for j, A in enumerate((0.55, 1.0)):
    n0, nA = J[0.0][:, j], J[A][:, j]; s = hw(nA); z = (Tr[j] - nA.mean()) / s; pw = (n0.mean() - nA.mean()) / s; low = float(np.mean(n0 < Tr[j])); top = int((nA >= Tr[j]).sum()); W = "NO POWER" if pw < 3 else "RULED OUT" if z >= 5 and top == 0 else "STRAINED" if z >= 3 else "NOT DECIDED"; out.append((W, z, pw))
    P(f"   true bend {A}: T real {Tr[j]:+.1f}; skies without a bend {n0.mean():+.1f} +- {hw(n0):.1f} (share below the real one {low:.2f}{'' if 0.01 <= low <= 0.99 else ', OUTSIDE 0.01 to 0.99: NOT USABLE'}); skies with it {nA.mean():+.1f} +- {s:.1f}, highest {nA.max():+.1f}; real sky {z:.1f} errors from them, power {pw:.1f}" + (f"; WORD {W}" if j == 0 else ""))
json.dump(dict(word=out[0][0], z=out[0][1], power=out[0][2]), open(os.path.join(XD, f"sharp_real_{tag}{'_plant' if cut == 'plant' else ''}.json"), "w")); P(f"[{time.time()-t0:.0f} s]"); open(os.path.join(HERE, f"rds1_sharp_{tag}{'_plant' if cut == 'plant' else ''}.out"), "w").write("\n".join(L) + "\n")
