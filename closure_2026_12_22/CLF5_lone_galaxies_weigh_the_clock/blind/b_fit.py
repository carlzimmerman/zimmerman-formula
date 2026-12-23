"""Fit. b_fit.py made : made-up data only. b_fit.py control : random points, cross shear, counts round the real lenses (no tangential signal is printed). b_fit.py real : the signal, once."""
from b_common import *
import glob, json
from scipy.interpolate import CubicSpline
GRID = (0, .5, .95, 1.5, 2, 2.3, 2.6, 3, 3.5, 5, 6.3, 10); ASK = (0, 2.3, 3, 3.5); NPT = 120
LN = np.linspace(np.log10(.7), np.log10(3), 60); AG = np.arange(-1, 3.0001, .02)
ROWS = ("main", "A 1 +- 0.3", "rings beyond 84 kpc", "rings within 400 kpc", "lone 0.6 dex", "sources 0.3 behind", "scatter 0.25 dex")
Z = np.load(os.path.join(W, "lens.npz")); PAT = np.load(os.path.join(W, "patch.npz"))["pat"]; CO = np.load(os.path.join(W, "company.npz"))
def sums(tag):
    L = np.load(os.path.join(EXT, "lvm1", "light.npz")); cal = np.interp(Z["z"], L["GR"], L["cal3" if tag == "3" else "cal"]); O = np.load(os.path.join(W, f"sum_l{tag}.npy")); fs = sorted(glob.glob(os.path.join(W, f"sum_r{tag}_*.npy"))); assert len(fs) == 10; R = [np.load(f) for f in fs]
    for x in [O] + R: x[:, :2] *= cal[:, None, None]
    return O, R
def signal(O, R, sel, col=0, half=None):
    """per bin: signal less random signal, and its covariance from 120 sky patches left out in turn, Hartlap factor in the inverse"""
    R = sum(R) if half is None else half; Y, C, D = [], [], []
    for a, b in zip(BINS[:-1], BINS[1:]):
        k = np.flatnonzero(sel & (Z["lm"] >= a) & (Z["lm"] < b)); f = lambda X, c: np.array([np.bincount(PAT[k], X[k, c, j], NPT) for j in range(12)]).T; n, d, rn, rd = f(O, col), f(O, 2), f(R, col), f(R, 2); y = n.sum(0) / d.sum(0) - rn.sum(0) / rd.sum(0); J = (n.sum(0) - n) / (d.sum(0) - d) - (rn.sum(0) - rn) / (rd.sum(0) - rd); J = J - J.mean(0); u = d.sum(1) > 0; Y.append(y); C.append(J.T @ J * (NPT - 1) / NPT); D.append(J)
    return np.array(Y), np.array(C), np.array(D)
def table(kind, foot=None, mu=None): return np.load(os.path.join(W, "tab_ORD.npz" if kind == "ORD" else f"tab_{kind}_{foot}_{mu:g}.npz"))
_cache = {}
def models(kind, foot, mu, sel, scat, wl):
    """[bin, N, X, ring]: mean over the bin's star masses (weighted by lensing weight) and a scatter in star mass"""
    key = (kind, foot, mu, scat, wl[0])
    if key in _cache: return _cache[key]
    t = table(kind, foot, mu); T, LM, XG = t["T"], t["LM"], t["XG"]; sp = CubicSpline(LM, T / 10 ** LM[:, None, None]); XF = XG if len(XG) == 1 else np.exp(np.linspace(np.log(XG[0]), np.log(XG[-1]), 120)); out = []
    for b in range(4):
        g = np.arange(BINS[b] - .01 - 4 * scat, BINS[b + 1] + 4 * scat, .02); c = np.arange(BINS[b] + .01, BINS[b + 1], .02); k = sel & (Z["lm"] >= BINS[b]) & (Z["lm"] < BINS[b + 1]); h = np.histogram(Z["lm"][k], np.r_[c - .01, c[-1] + .01], weights=wl[1][k])[0]; p = np.exp(-.5 * ((g[:, None] - c) / scat) ** 2) @ h; p /= p.sum(); M = np.zeros((len(LN), T.shape[1], 12))
        for i, l in enumerate(LN): q = np.clip(g + l, LM[0], LM[-1]); M[i] = np.tensordot(p, sp(q) * (10 ** q)[:, None, None], 1)
        if len(XG) > 1: M = CubicSpline(np.log(XG), M, axis=1)(np.log(XF))
        out.append(M)
    _cache[key] = (np.array(out), XF); return _cache[key]
def fit(Y, C, M, XF, com, use, sA=.15, bins=range(4), Nlim=None, ipr=True):
    """least chi-square over N and X in each bin and one A"""
    tot = ((AG - 1) / sA) ** 2 * ipr; best = []; nr = len(use); hf = (NPT - nr - 2) / (NPT - 1); ln = LN if Nlim is None else LN[(LN >= np.log10(Nlim[0]) - 1e-6) & (LN <= np.log10(Nlim[1]) + 1e-6)]; i0 = 0 if Nlim is None else int(np.flatnonzero(LN == ln[0])[0])
    for b in bins:
        V = np.linalg.inv(C[b][np.ix_(use, use)]) * hf; r = Y[b][use] - M[b][i0:i0 + len(ln)][..., use]; c = com[b][use]; rr = np.einsum("nxi,ij,nxj->nx", r, V, r); rc = r @ (V @ c); cc = c @ V @ c; q = rr[..., None] - 2 * AG * rc[..., None] + AG ** 2 * cc; f = q.reshape(-1, len(AG)); j = f.argmin(0); best.append((j, f[j, np.arange(len(AG))])); tot = tot + best[-1][1]
    a = int(tot.argmin()); o = [np.unravel_index(j[a], (len(ln), len(XF))) for j, _ in best]; return dict(chi=float(tot[a]), A=float(AG[a]), N=[float(10 ** ln[i]) for i, _ in o], X=[float(XF[x]) for _, x in o], each=[float(v[a]) for _, v in best])
ALL = np.ones(len(Z["lm"]), bool)
def row(nm, S2, S3):
    """data, covariance, selection, scatter, company, rings, prior of one voting row"""
    sel = Z["l6"] if nm == "lone 0.6 dex" else ALL; O, R = S3 if nm == "sources 0.3 behind" else S2; use = np.arange(11)
    if nm == "rings beyond 84 kpc": use = np.arange(2, 11)
    if nm == "rings within 400 kpc": use = np.arange(10)
    return dict(O=O, R=R, sel=sel, scat=.25 if nm.startswith("scatter") else .15, com=CO["lone06" if nm == "lone 0.6 dex" else "main"], use=use, sA=.3 if nm.startswith("A 1") else .15)
def grade(Y, C, r, tagw, foot, grid=GRID, terms=(6.3, 10, 16), **kw):
    f = {}; wl = (tagw, r["O"][:, 2].sum(1)); g = lambda k, m: fit(Y, C, *models(k, foot if k != "ORD" else None, m, r["sel"], r["scat"], wl), r["com"], r["use"], r["sA"], **kw)
    f["ORD"] = g("ORD", None)
    for m in grid: f[f"ONE {m:g}"] = g("ONE", m)
    for m in terms: f[f"TERM {m:g}"] = g("TERM", m)
    lo = min([v["chi"] for k, v in f.items() if k[:3] in ("ONE", "ORD")]); lt = min([v["chi"] for k, v in f.items() if k[:3] in ("TER", "ORD")])
    for k, v in f.items(): v["S"] = float(np.sqrt(max(v["chi"] - (lt if k[:4] == "TERM" else lo), 0)))
    return f
SP = {"canonical": ((0, .5, .95, 2, 3.5), (6.2, 6.2, 5.95, 5.2, 4.4)), "alt": ((0, .5, .95, 2, 3.5), (6.6, 6.5, 6.1, 5.4, 4.5))}
def pairs(foot, mu, s0=2.0): x, y = SP[foot]; return float(np.sqrt(np.interp(mu, x, y) ** 2 - s0 ** 2))
word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"
v_ = lambda a, n=1: " ".join(f"{x:.{n}f}" for x in a)
if __name__ == "__main__":
    mode = sys.argv[1]; S2, S3 = sums("2"), sums("3"); rng = np.random.default_rng(5)
    if mode == "made":
        r = row("main", S2, S3); _, C, _ = signal(r["O"], r["R"], ALL, 1); wl = ("2m", r["O"][:, 2].sum(1))          # noise from the cross shear only
        print("planted curve through the real source counts, against its ring average by area:", v_((r["O"][:, 5].sum(0) / r["O"][:, 2].sum(0)) / np.array([20 * 200 ** .9 / 1.1 * 2 * (b ** 1.1 - a ** 1.1) / (b * b - a * a) for a, b in zip(ED[:-1], ED[1:])]), 4))
        gr = (0, 2.3, 3, 3.5)
        for foot in A0:
            for nm, kind, mu, N, X in (("law halo, N 1.5, X 40", "ONE", 0, 1.5, 40), ("one stiffness 3.5, N 1.5, X 40", "ONE", 3.5, 1.5, 40), ("ordinary halo, N 1.5, X 25", "ORD", None, 1.5, 25), ("term 6.3, N 1.5", "TERM", 6.3, 1.5, 1)):
                M, XF = models(kind, foot, mu, ALL, .15, wl); i, x = np.argmin(abs(LN - np.log10(N))), np.argmin(abs(XF - X)); Y = M[:, i, x] + r["com"]; f = grade(Y, C, r, "2m", foot, gr, (6.3,)); print(f"{foot}, made: {nm}: chi-square " + ", ".join(f"{k} {v['chi']:.2f} (N {v_(v['N'], 2)}; X {v_(v['X'], 0)}; A {v['A']:.2f})" for k, v in f.items()), flush=True)
                if foot == "canonical" and kind != "TERM":
                    ch = np.array([np.linalg.cholesky(c[:12, :12]) for c in C]); q = []
                    for _ in range(12): f = grade(Y + np.einsum("bij,bj->bi", ch, rng.normal(size=(4, 12))), C, r, "2m", foot, gr, (6.3,)); q.append([f[k]["chi"] for k in ("ORD", "ONE 0", "ONE 3", "ONE 3.5", "TERM 6.3")])
                    print("      twelve noisy copies, mean chi-square of ORDINARY, ONE 0, 3, 3.5, TERM 6.3:", v_(np.mean(q, 0)), "; scatter", v_(np.std(q, 0)), flush=True)
    if mode == "control":
        for tag, S in (("0.2", S2), ("0.3", S3)):
            O, R = S; h1, h2 = sum(R[:5]), sum(R[5:]); print("sources", tag, "behind")
            for nm, args in (("cross shear, lenses less random", dict(O=O, R=R, col=1)), ("first 20 random points less the other 20", dict(O=h1, R=None, half=h2)), ("random points, cross, halves", dict(O=h1, R=None, half=h2, col=1))):
                Y, C, _ = signal(args["O"], args["R"], ALL, args.get("col", 0), args.get("half")); hf = (NPT - 13) / (NPT - 1)
                for b in range(4): y = Y[b][:11]; c = y @ np.linalg.inv(C[b][:11, :11]) @ y * hf; print(f"   {nm}, bin {b}: chi-square {c:.1f} for 11; {v_(y / np.sqrt(np.diag(C[b])[:11]))}")
            Rs = sum(R)
            for b in range(4):
                k = (Z["lm"] >= BINS[b]) & (Z["lm"] < BINS[b + 1]); w = np.array([np.bincount(PAT[k], O[k, 2, j], NPT) for j in range(12)]).T; q = np.array([np.bincount(PAT[k], Rs[k, 2, j], NPT) for j in range(12)]).T / 40; bo = w.sum(0) / q.sum(0); J = (w.sum(0) - w) / (q.sum(0) - q); e = np.sqrt(((J - J.mean(0)) ** 2).sum(0) * 119 / 120); print(f"   sources round lenses over round random points, bin {b}: {v_(bo, 3)}  errors {v_(e, 3)}")
            Y, C, J = signal(O, R, ALL, 1); F = J[:, :, :11].transpose(0, 2, 1).reshape(44, -1); cc = np.corrcoef(F); m = np.array([[np.mean(np.diag(cc[a * 11:a * 11 + 11, b * 11:b * 11 + 11])) for b in range(4)] for a in range(4)]); print("   mean correlation of like rings between bins:", v_(m[np.triu_indices(4, 1)], 2)); print("   random points themselves, tangential, over their own errors, all bins:", v_((Rs[:, 0].sum(0) / Rs[:, 2].sum(0)), 2), "Msun/pc^2")
    if mode == "real":
        res = {}
        for nm in ROWS:
            r = row(nm, S2, S3); Y, C, _ = signal(r["O"], r["R"], r["sel"]); tw = nm if nm in ("lone 0.6 dex", "sources 0.3 behind") else "2m"
            if nm in ("main", "lone 0.6 dex", "sources 0.3 behind"):
                print(f"signal, {nm}, Msun/pc^2")
                for b in range(4): print(f"   bin {b}: {v_(Y[b])}\n      +- {v_(np.sqrt(np.diag(C[b])))}")
            for foot in A0:
                f = grade(Y, C, r, tw, foot); res[f"{nm}|{foot}"] = f
                print(f"{nm}, {foot}: " + "; ".join(f"{k}: {v['chi']:.1f} S {v['S']:.2f}" for k, v in f.items()), flush=True)
                if nm == "main":
                    for k, v in f.items(): print(f"      {k}: chi-square {v['chi']:.1f} (bins {v_(v['each'])}), N {v_(v['N'], 2)}, X {v_(v['X'])}, A {v['A']:.2f}")
        for foot in A0:
            for k in [f"ONE {m:g}" for m in GRID] + ["TERM 6.3", "TERM 10", "TERM 16"]:
                s = [res[f"{nm}|{foot}"][k]["S"] for nm in ROWS]; w = min(s); mu = float(k.split()[1]); t = f"{foot} {k}: S_light by row {v_(s, 2)}; weakest {w:.2f} ({ROWS[int(np.argmin(s))]})"
                if k[:3] == "ONE" and mu <= 3.5: p = pairs(foot, mu); j = np.hypot(w, p); t += f"; S_pairs {p:.2f}; joint {j:.2f} {word(j)}; main row joint {np.hypot(s[0], p):.2f}"
                else: t += f"; light alone {word(w)}"
                print(t)
        json.dump(res, open(os.path.join(HERE, "b_fit_real.json"), "w"), indent=0)
