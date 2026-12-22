#!/usr/bin/env python3
"""PKW5 row SPARC (G10a): thin discs with counted halos under J0, J1, J2.   nice -n 10 python3 -W ignore -B pkw5_sparc.py [part n of N: "0/3"] | grade | MUTATE -> cache/sp_*.npz (not committed), pkw5_sparc.out, .json
The disc in the windows as in ../quick_look/peak.py (rings smoothed exactly, own grid: only where c > 0 can anything act); halo as counted at each mass-to-light ratio, answering with the cold part's own pull; per point a factor on the hand rule max(law(b), b + c), put on SPARC's own b as in BLW6; grader nwt33_lib. UGC02953's gas: exponential disc of the measured mass. Controls: PKW without cold part against the coordinator's quick look. MUTATE: e times 2/3 on every 12th galaxy: the control must fail, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pkw5_lib import *
import json, io, contextlib, time
_a = list(sys.argv); sys.argv = sys.argv[:1]; _q = os.path.join(HERE, "..", "quick_look"); sys.path.insert(0, _q)
import winlib as W; from peak import k2, nz
Q8 = W.Q8; NODES = np.array([.3, .42, .6, .85, 1.2]); TMP = os.path.join(HERE, "cache"); MBF = os.path.join(TMP, "mb_nodes.npz")
sys.path.insert(0, os.path.join(NWT, "NWT33_wanted_share"))
def setup():
    with contextlib.redirect_stdout(io.StringIO()): import nwt33_lib as N
    return N
_gz, _gw = np.polynomial.legendre.leggauss(12)
class Disc:
    """the windows of one galaxy: discs (r, m, h), bulge shells; pulls at x0 in the plane"""
    def __init__(s, comps, x0, dl=.15, step=.35, eps=.02):
        s.x0, s.eps = x0, eps; pts = np.concatenate([x0 * (1 - eps), x0 * (1 + eps)]); Rout = max(c[1].max() for c in comps); s.W = []; s.dl = dl; h = max([c[3] for c in comps if c[0] == "disc"] + [0])
        for rs in np.exp(np.arange(math.log(max(.0844, .06 * x0[0])) + dl / 2, math.log(min(60 * x0[-1], 2e4)), dl)):
            ss = rs * rs; st = step * rs; rho = (np.arange(int(min(pts.max() + 6 * rs, Rout + 2 * rs) / st) + 1) + .5) * st; rho = rho[np.abs(rho[:, None] - pts[None]).min(1) < 6 * rs]; zm = min(1.9 * math.sqrt(ss + h * h), 6 * rs); z = zm * (_gz + 1) / 2; wz = zm * _gw / 2; C = []
            for c in comps:
                if c[0] == "disc": K, KL = k2(rho, c[1], ss); Sg, Sl = K @ c[2] / (2 * math.pi), KL @ c[2] / (2 * math.pi); n, n2 = nz(z, ss + c[3] ** 2); C.append((Sg[:, None] * n, Sl[:, None] * n + Sg[:, None] * n2))
                else: q = np.hypot(rho[:, None], z[None]); C.append(tuple(v.reshape(q.shape) for v in smooth(q.ravel(), (c[1], c[2]), rs)))
            K, KL = k2(pts, rho, ss); n, n2 = nz(z, ss); s.W.append((rs, np.hypot(rho[:, None], z[None]), C, K * rho * st, KL * rho * st, 2 * n * wz, 2 * n2 * wz))
    def halo(s, sh):
        """cold part smoothed on every window's grid"""
        o = []
        for rs, q, *_ in s.W: g = np.linspace(q.min() * .999, q.max() * 1.001, 60); k, qk = smooth(g, sh, rs); o.append((np.interp(q, g, k), np.interp(q, g, qk)))
        return o
    def pulls(s, w, H, F, m, foot, mean=True, cut=None):
        """(on ordinary matter and light, on cold), inward, added to Newton's"""
        n = len(s.x0); o = np.zeros((2, n)); cut = CUT[foot] if cut is None else cut
        for i, (rs, q, C, K, KL, N, N2) in enumerate(s.W):
            g = min(max(math.log(rs / cut) / s.dl + .5, 0), 1)
            if g == 0: continue
            b = sum(a * c[0] for a, c in zip(w, C)) + mean * RHOB0; qb = sum(a * c[1] for a, c in zip(w, C)); on = qb < 0
            if not on.any(): continue
            k, qk = (H[i][0][on] + mean * X5 * RHOB0, H[i][1][on]) if H else (0 * b[on],) * 2; V = vari(F, m, foot, b[on], qb[on], k, qk, rs); fac = -2 * math.pi * GK * 2 * rs * rs * s.dl * g
            for j, (x, y) in enumerate((V[:2], V[2:])):
                if j and F == "J0": continue
                X = np.zeros(b.shape); Y = np.zeros(b.shape); X[on] = x; Y[on] = y; p = fac * (K @ (X @ N) + KL @ (Y @ N) + K @ (Y @ N2)); o[j] += (p[n:] - p[:n]) / (2 * s.eps * s.x0)
        return o
def galaxy(i):
    q = Q8.load_sparc()[i]; g = Q8.grid_for(q, Q8.GRID); d = Q8.Dep(g); C = Q8.components(q, g, d); R0 = np.asarray(q["R"], float); HI = 1.33e9 * q["meta"]["MHI"]; r = np.exp(g.xc); t = .5 * (g.tf[1:] + g.tf[:-1]); X = r[:, None] * np.sin(t)[None]; ed = np.exp(np.arange(math.log(r[0] * .5), math.log(r[-1] * 1.1), .07)); bad = 2 * C["Mg"].sum() > 5 * HI
    if bad: vol = X * (r[:, None] * (g.tf[1:] - g.tf[:-1])[None]) * r[:, None] * (r[1] / r[0] - 1); w = np.exp(-X / (R0[-1] / 4)) * vol * (np.abs(t[None] - math.pi / 2) < .1); C["Mg"] = w * HI / 2 / w.sum(); C["v2"]["gas"] = np.sign(q["Vgas"]) * np.asarray(q["Vgas"]) ** 2
    comps, sel = [], []
    for k, h in (("Mg", Q8.ZG), ("Md", C["zd"])):
        M = 2 * C[k]; a = np.histogram(X.ravel(), ed, weights=M.ravel())[0]; rr = np.histogram(X.ravel(), ed, weights=(M * X).ravel())[0]; ok = a > 1e-7 * max(a.sum(), 1e-30)
        if ok.any(): comps.append(("disc", rr[ok] / a[ok], a[ok], float(h))); sel.append(k)
    mb = 2 * C["Mb"].sum(1); ok = mb > 1e-7 * max(mb.sum(), 1e-30)
    if mb.sum() > 0: comps.append(("ball", r[ok], mb[ok])); sel.append("Mb")
    return q, R0, C["v2"], comps, sel, bad
wt = lambda sel, U: [{"Mg": 1., "Md": U, "Mb": 1.4 * U}[k] for k in sel]
def one(i, mut=False):
    out = os.path.join(TMP, f"sp_{i:03d}.npz")
    if os.path.exists(out) and not mut: return
    q, R0, v2, comps, sel, bad = galaxy(i); D = Disc(comps, R0); nr = len(R0); gb = [np.maximum(v2["gas"] + U * v2["disk"] + 1.4 * U * v2["bul"], 0) / R0 * 1e6 / KPC for U in NODES]; ctl = {}
    for f in FEET:
        for m in MS: ctl[f"{f}_ctl{m}"] = np.array([(gb[a] + D.pulls(wt(sel, U), None, "J0", m, f, False, .06 * R0[0])[0]) / np.maximum(law(gb[a], A0[f]), 1e-300) for a, U in enumerate(NODES) if not mut or a == 2])
    if mut: return ctl["canonical_ctl3"][0], gb[2]
    z = np.load(MBF); fac = {f + k: np.zeros((len(CANDS), len(NODES), nr)) for f in FEET for k in ("_r", "_f")}
    for a, U in enumerate(NODES):
        Mb = float(np.interp(U, z["U"], z["M"][i])); sh = shells(float(m200(Mb)), 0., 70); c0 = GK * coldin(float(m200(Mb)), R0, 0.) / R0 ** 2; w = wt(sel, U); H0 = D.halo(sh); memo = {}
        for f in FEET:
            for n, (F, m) in enumerate(CANDS):
                fa = answer(gb[a] + c0 + (D.pulls(w, H0, F, m, f)[1] if F != "J0" else 0), c0); fac[f + "_f"][n, a] = fa
                if F == "J0": ex = D.pulls(w, None, F, m, f)[0]
                else: ex = D.pulls(w, D.halo(answered(sh, R0, fa)), F, m, f)[0]
                fac[f + "_r"][n, a] = (gb[a] + c0 * fa + ex) / np.maximum(law(gb[a], A0[f]), gb[a] + c0 * fa)
    np.savez(out, R=R0, name=q["name"], bad=bad, **fac, **ctl)
if __name__ == "__main__":
    OUT, BAD = [], []; os.makedirs(TMP, exist_ok=True); n = 175
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    if not os.path.exists(MBF): N = setup(); np.savez(MBF, U=np.asarray(N.T10.N["UPS"], float), M=np.array([N.T10.N["Mb_nodes"](q) for q in N.GALS]))
    ar = [x for x in _a[1:] if "/" in x]; t0 = time.time()
    if ar:
        a, b = map(int, ar[0].split("/"))
        for c, i in enumerate(range(a, n, b)):
            one(i)
            if c % 5 == 4: print(c + 1, round(time.time() - t0), flush=True)
        sys.exit()
    ref = lambda i, f, m: np.load(os.path.join(_q, "peak_parts", f"{i:03d}.npz"))[f"{f}_{m}"]
    if MUT:
        o = [];
        for i in range(0, n, 25): x, gb = one(i, True); o.append(np.log10(np.maximum(x[gb > 0], 1e-3)))
        v = np.concatenate(o); ok = abs(np.median(v)) < .05; P(f"PKW5 SPARC MUTATE (e times 2/3): without a cold part the discs' pull over the law's, median {np.median(v):+.3f} dex over {len(v)} points: {'PASS' if ok else 'FAIL'}"); open(os.path.join(HERE, "pkw5_sparc_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
    N = setup(); Z = [np.load(os.path.join(TMP, f"sp_{i:03d}.npz")) for i in range(n)]; UPS = np.asarray(N.T10.N["UPS"], float); assert all(np.allclose(z["R"], g["R"]) for z, g in zip(Z, N.GALS)); RES = {}; S = N.S_; iu = [i for i in range(n) if str(Z[i]["name"]) == "UGC02953"][0]
    P("PKW5 row SPARC (G10a): thin discs, counted halos answering to the galaxy. Line: rms <= 0.0660. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); good = lambda r: np.where((r > .02) & (r < 50), r, 1.)
    def fine(a): x = np.log(UPS); l = np.log(NODES); i = np.clip(np.searchsorted(l, x) - 1, 0, 3); g = (x - l[i]) / (l[i + 1] - l[i]); return (a[i] * (1 - g)[:, None] + a[i + 1] * g[:, None]).T
    def grade(tot):
        r = np.where(S["W"] > 0, S["GO"][:, None] - np.log10(np.maximum(tot, 1e-300)), 0); a2 = np.add.reduceat(S["W"] * r * r, S["i0"], 0); j = np.argmin(a2 / np.maximum(S["A0"], 1e-300), 1); q = np.arange(n); s = q != iu; v = lambda k: math.sqrt(a2[q, j][k].sum() / S["A0"][q, j][k].sum()); return v(q >= 0), v(s), float(np.median(UPS[j]))
    P(f"hand rule stands in where the ring model has no inward pull, points at mass-to-light 0.6: " + "; ".join(f"[{f}] " + ", ".join(f"{NAME(k)} {sum(int((good(z[f + '_r'][c][2]) != z[f + '_r'][c][2]).sum()) for z in Z)}" for c, k in enumerate(CANDS)) for f in FEET) + f"; gas replaced in {[str(z['name']) for z in Z if z['bad']]}")
    b = S["GB"]
    for f in FEET:
        for m in MS: v = grade(law(b, A0[f]) * np.concatenate([fine(good(z[f"{f}_ctl{m}"])) for z in Z])); RES[f"{f}|PKW m {m}"] = v; want = {"canonical": {3: .0611, 4: .0576}, "alt": {3: .0615, 4: .0580}}[f][m]; ok = abs(v[0] - want) < .004; P(f"{'PASS' if ok else 'FAIL'} control [{f}] PKW m {m} without cold part or cut: rms {v[0]:.4f} (the coordinator's {want}, other grader); without UGC02953 {v[1]:.4f}; mass-to-light {v[2]:.2f}"); BAD += [] if ok else [f"pkw{m}{f}"]
        for c, k in enumerate(CANDS + [None]):
            if k: fa, ra = (np.concatenate([fine(good(z[f + x][c]) if x == "_r" else z[f + x][c]) for z in Z]) for x in ("_f", "_r")); tot = np.maximum(law(b, A0[f]), b + N.GC1 * fa) * ra
            else: tot = b + N.GC1 * answer(b + N.GC1, N.GC1)
            v = grade(tot); RES[f"{f}|{NAME(k)}"] = v; P(f"[{f}] {NAME(k):20s} rms {v[0]:.4f}{' ok' if v[0] <= .066 else ' FAILS'}; without UGC02953 {v[1]:.4f}; median mass-to-light {v[2]:.2f}")
    P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, "pkw5_sparc.json"), "w"), indent=0); open(os.path.join(HERE, "pkw5_sparc.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
