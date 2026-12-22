"""RGS1: the four lanes' second programs (other authors) run again, unedited but for the disc size, the window and the folder they write to. python3 -B rgs1_second.py <syn14|syn16|clf1|clf2> <foot> <old|new> [case] -> $RGS1_SCRATCH/second_*.txt ; join -> rgs1_second.out
old: k 0.941, their own numbers must come back. Their bends of a disc without a halo were tabulated through the old window: here times (right window / old window) of SYN15's rings at the same strength and height. SYN14: its forecasts use its own pulls, halo, rings, window and fit."""
from rgs1_lib import *
import numpy as np, io, contextlib, types
if sys.argv[1] == "join":
    out = []; bad = 0; fact = {x: float(re.search(r"FACTOR ([0-9.]+)", open(p).read()).group(1)) for x, p in (("14", HERE + "/rgs1_scatter.out"), ("15", SDA + "/sda1_scatter2.out"))}; RK = ["SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT"]
    def wd(A, E, T): return "SEEN" if A / E >= 5 and T <= A <= 1.8 else "NO POWER" if T / E < 3 else "RULED OUT" if (T - A) / E >= 5 else "STRAINED" if (T - A) / E >= 3 else "NOT DECIDED"
    rows = {}
    for f in sorted(os.listdir(SC)):
        if not (f.startswith("second_") and f.endswith(".txt")): continue
        for l in open(SC + "/" + f):
            p = l.rstrip("\n").split("|")
            if p[0] == "R": rows.setdefault(tuple(p[1:5]), []).append((float(p[5]), float(p[6]), float(p[7])))
            if p[0] == "K": bad += p[1] != "PASS"; out.append(f"{p[1]} old size gives the old numbers: {p[2]}")
    for (ln, foot, ag, c), r in sorted(rows.items()):
        if ag != "new": continue
        T2 = 0.55 * (fact["14"] if ln == "syn14" else min(fact.values())); a = min(r, key=lambda t: (0.55 - t[0]) / t[1]); b = min(r, key=lambda t: (T2 - t[0]) / t[1]); out.append(f"{ln} {foot} {c}: A {a[0]:+.3f} +- {a[1]:.3f} (height {a[2]}), 0.55/err {.55/a[1]:.1f}, (0.55-A)/err {(.55-a[0])/a[1]:.1f}: {wd(a[0], a[1], .55)}; with chance errors ({T2:.2f}) {(T2-b[0])/b[1]:.1f}: {wd(b[0], b[1], T2)}")
    out.append("ALL PASS" if not bad else f"{bad} FAIL"); print("\n".join(out)); open(HERE + "/rgs1_second.out", "w").write("\n".join(out) + "\n"); sys.exit(bool(bad))
ln, foot, age = sys.argv[1:4]; case = sys.argv[4] if len(sys.argv) > 4 else "-"; O = open(f"{SC}/second_{ln}_{foot}_{age}_{case}.txt", "w"); num = r"A ([+-][0-9.]+) \+- ([0-9.]+)"
def R(c, A, S, h): print("R", ln, foot, age, c, f"{A:.5f}", f"{S:.5f}", h, sep="|", file=O, flush=True)
def K(ok, t): print("K", "PASS" if ok else "FAIL", t, sep="|", file=O, flush=True)
if ln == "syn14":
    os.environ["SYN14R_OUT"] = SC + "/old"; sys.path.insert(0, S14 + "/repeat"); sys.argv = ["x", foot]; import live as L2; import fit as F; from live import own, rows, m, FB, Mcold, GM, M200, R200, rs, s; Q = dict(np.load(SC + "/old/stiff.npz")); D = [np.load(f"{SC}/old/dA_{foot}_{p}.npz") for p in (0, 1)]; H = np.zeros((len(own),) + D[0]["h"].shape[1:])
    for d in D: H[d["idx"]] = d["h"]
    psf = np.clip(m["S2_mf_fid"] / m["S2_mf_nopsf"], 0, 1.5)[rows]; dA, dS = H[:, :, 1].mean(1), H[:, :, 1].std(1); rr = np.geomspace(1e-5, 3, 3000); mu1 = lambda x: np.log1p(x) - x / (1 + x); hold = {.5: np.array([(GM * Mcold(i, rr) / rr ** 2).max() for i in range(len(own))]), 1.: np.array([(GM * M200[i] * mu1(rr / rs[i]) / mu1(R200[i] / rs[i]) / rr ** 2).max() for i in range(len(own))])}; w, e = m["w1_mf_r"][rows], m["w1_mf_err_r"][rows]; th = m["th50"][rows]; b4 = np.digitize(th, np.percentile(th, [25, 50, 75])); rng = np.random.default_rng(77); R0 = L2.Rd * KOLD
    for h, k in ([(0.2, KOLD)] if age == "old" else [(h, KAP[h]) for h in HS]):
        L2.Rd[:] = R0 / k; P = L2.project(1.0, L=3 * k)[0]
        for g in (.5, 1.):
            a = np.array([L2.bends(i, g, foot, Q, P, False) for i in range(len(own))])
            for j, md in enumerate(("rigid", "live")):
                ok = (np.abs(dA) * (1 - FB) < hold[g]) & np.isfinite(a[:, j])
                if md == "live": ok &= np.abs((a[:, 4] - a[:, 6]) / (1 - a[:, 6]) - 1) < .01
                C = a[:, j] * psf; x, se, sf = F.run(w[ok], e[ok], (C * dA)[ok], (np.abs(C) * dS)[ok], b4[ok], 400, rng); S = np.nanmax([se, sf]); R(f"slope {g} {md}", x[0], S, h)
                if age == "old" and not (g == .5 and md == "rigid"): t = re.search(rf"live_05|", ""); nm = {(.5, "live"): "live_05", (1., "rigid"): "rigid_1", (1., "live"): "live_1"}[g, md]; v = [float(re.search(r"A (-?[0-9.]+)", l).group(1)) for l in open(f"{S14}/repeat/live_real_{foot}.out") if l.startswith("REAL n8 " + nm + " ") and " all " in l][0]; K(abs(v - x[0]) < 0.002, f"SYN14 {foot} {nm}: {x[0]:+.4f} here, {v:+.4f} there")
    sys.exit(0)
base = types.SimpleNamespace(np=np)
def ratio():
    """per height: (q grid, right window over old window)"""
    Z = np.load(S15 + "/ring.npz"); sys.path.insert(0, S15); from syn15_ring import sd; NB = sd.NB; self = types.SimpleNamespace(np=np, sd=sd); o = {}
    for h in HS:
        W0, W1 = Lane.wv(self, KOLD), Lane.wv(self, KAP[h]); v = []
        for r in Z[f"{h}"]: m, E, S = r[2:2 + NB], r[2 + NB:2 + 2 * NB], r[2 + 2 * NB:].reshape(NB, NB); S = .5 * (S + S.T); S = S - np.diag(S.sum(1)); x = np.linalg.pinv(S, rcond=1e-9) @ (E - m); v.append((W1 @ x) / (W0 @ x))
        o[h] = (np.log(Z["QG"]), np.array(v))
    return o
RT = ratio() if age == "new" else None; a14, a15 = S14 + "/repeat", S15 + "/repeat"
path, env, argv = {"syn16": (S16 + "/repeat/fitA.py", None, [a14, a15, foot]), "clf1": (C1 + "/second/fitA.py", "CLF1_SCRATCH", [a14, a15, foot, case, "3"]), "clf2": (C2 + "/second/fit2.py", "CLF2_SCRATCH", [a14, a15, foot, case, "3"])}[ln]
if env: os.environ[env] = SC + "/old"
src = open(path).read()
def rep(a, b): global src; assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
rep("*dD/0.941;", "*dD/K_;"); rep("for h in (.1,.2,.3):", "for h in (H_,):"); rep("def Bq(h): k=sorted(x[1] for x in B if x[0]==h); return -np.exp(", "def Bq(h): k=sorted(x[1] for x in B if x[0]==h); return -RATIO(h,q)*np.exp(")
if ln == "syn16": rep('here+"/cov_%s_%d.npz"', '"' + SC + '/old16/cov_%s_%d.npz"'); rep('np.savez(here+"/part_%s.npz"%foot', 'np.savez("' + SC + '/old16/part_%s.npz"%foot'); rep("if h==.1:", "if False:")
for h in HS:
    k = KOLD if age == "old" else KAP[h]; sys.argv = [path] + argv; b = io.StringIO(); fn = (lambda h, q: 1.0) if age == "old" else (lambda h, q: np.interp(np.log(q), *RT[h]))
    with contextlib.redirect_stdout(b): exec(compile(src, path, "exec"), {"__name__": "s", "__file__": path, "K_": k, "H_": h, "RATIO": fn})
    t = b.getvalue(); cur = "-"
    for l in t.split("\n"):
        if l.startswith("-- "): cur = l[3:].split(":")[0]
        x = re.search(r"(cut \(ii?\))? ?h [0-9.]+ " + num, l)
        if x:
            c = x[1] or cur; A, S = float(x[2]), float(x[3]); R(f"{case} {c}".replace("- ", ""), A, S, h)
            if age == "old":
                f = {"syn16": f"{S16}/repeat/fit_{foot}.out", "clf1": f"{C1}/second/fit_{foot}_k{case}.out", "clf2": f"{C2}/second/fit2_{foot}_mu{case}.out"}[ln]; v = None; cu = "-"
                for y in open(f):
                    if y.startswith("-- "): cu = y[3:].split(":")[0]
                    z = re.search(rf"(cut \(ii?\))? ?h {h} " + num, y)
                    if z and (z[1] or cu) == c: v = float(z[2])
                K(v is not None and abs(v - A) < 0.002, f"{ln} {foot} {case} {c} height {h}: {A:+.3f} here, {v} there")
