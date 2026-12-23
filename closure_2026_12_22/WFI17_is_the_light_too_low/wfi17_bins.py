"""WFI17 part 1: is the light read lower with sources close behind the lens than with far ones? Amplitude over WFI7's simulated signal per star-mass class, half of the lens redshifts and source bin; KiDS six bins (sums of the blind program), DECADE four (WFI7's sums, members taken out as in A2). Then one fault at a time: redshifts off by s (M1), a share d of sources at or before the lens (M2), a shape error e at 100 kpc falling as 1/R (M3).
python3 -W ignore -B wfi17_bins.py <checks|real> -> wfi17_bins_<mode>.out. Needs WFI7_STORE, WFI7_CAT."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); W7 = os.path.join(os.path.dirname(HERE), "WFI7_equal_mass_by_light"); sys.path.insert(0, W7); sys.dont_write_bytecode = True
from wfi7_lib import *; import wfi7_grade as G; import wfi7_new as N; from astropy.io import fits; from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__))                              # wfi7_lib brings its own HERE along
BL = os.path.join(EXT, "wfi11_blind"); RG = np.r_[np.geomspace(60, 300, 8), np.geomspace(300, 1000, 5)[1:]]; OUT = []
def P_(s=""): print(s, flush=True); OUT.append(s)
PF = 4 * np.pi * 4.30091e-9 / C ** 2 * 1e12                                    # 1/Sigma_crit in pc^2/Msun = PF * D_l [Mpc] * beta
ZG = np.linspace(.03, .55, 53); SG = np.linspace(-.25, .25, 51)
def betas(zz, n):
    """mean of D_ls/D_s over a redshift distribution moved by s: [s, lens redshift]"""
    o = np.empty((len(SG), len(ZG)))
    for i, s in enumerate(SG): x = np.maximum(zz + s, 1e-4); o[i] = [(n * np.clip(1 - DCX(a) / DCX(x), 0, None)).sum() / n.sum() for a in ZG]
    return o
_zx = np.linspace(0, 7, 40001); _ex = 1 / np.sqrt(.3 * (1 + _zx) ** 3 + .7); _cx = np.r_[0, np.cumsum(.5 * (_ex[1:] + _ex[:-1]) * np.diff(_zx))] * C / 70
def DCX(z): return np.interp(z, _zx, _cx)
class Survey:
    """per cell (class, half of lens redshift, source bin): sums over lenses per ring: [tangential, cross, w B^2, w B, var] and the lens-weighted g(s)"""
    def __init__(s, nm):
        s.nm = nm; s.cells = []; s.T = None; sim = G.Sim(); rr = np.log(RM)
        if nm == "kids":
            H = np.load(os.path.join(BL, "sky_hosts.npz")); L = np.load(os.path.join(BL, "lens.npz")); i = L["i"]; k = H["lone"][i]; z, lm, cl, pt = H["z"][i][k], H["m"][i][k], L["cl"][k], L["patch"][k] // 2; O, R = np.load(os.path.join(BL, "O_lens.npy"), mmap_mode="r"), np.load(os.path.join(BL, "O_rand.npy"), mmap_mode="r"); O, R = np.array(O[:, 0])[k].astype(float), np.array(R[:, 0])[k].astype(float); O, R = [np.moveaxis(x, 1, 0) for x in (O, R)]                                 # [bin, lens, ring, 5]
            d = fits.open(os.path.join(REPO, "..", "_external_data", "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release", "data", "KiDS_Legacy_xipm.fits"))["NZ_SOURCE"].data; zz = np.array(d["Z_MID"], float); NZ = [np.array(d[f"BIN{b}"], float) for b in range(1, 7)]; m = np.array([-.023, -.016, -.011, .020, .030, .045]); low = np.array([.1, .42, .58, .71, .90, 1.14]); use = [low[b] >= z + .199 for b in range(6)]; ed = RG
            raw = lambda X, b: (X[b][..., 0], X[b][..., 1], X[b][..., 2])
        else:
            Z, B = np.load(os.path.join(STORE, "lens_new.npz")), np.load(os.path.join(STORE, "bins_new.npz")); z, lm, cl = Z["z"], Z["lm"], Z["kl"]; pt = np.load(os.path.join(STORE, "sums_new.npz"))["pt"]; O, R = B["O"].astype(float), B["R"].astype(float); Hd = N.hidden(O, R, z, cl); O, _ = N.repair(O, R, z, cl * 2 + Z["red"], Hd); R = R.sum(0); zz, NN = N.nz(); NZ = [NN[b, 0] for b in range(4)]; m = np.zeros(4); use = [N.ZM[b] > z + .2 for b in range(4)]; ed = ED
            i0 = [PF * DCX(z) / (1 + z) * np.maximum(1 - DCX(z) / DCX(N.ZM[b]), 1e-9) for b in range(4)]; raw = lambda X, b: (X[b][:, 0] / i0[b][:, None], X[b][:, 1] / i0[b][:, None], X[b][:, 2] / i0[b][:, None] ** 2)   # back to sums of w e and w
        s.zm = [float((zz * n).sum() / n.sum()) for n in NZ]; s.pt, s.n, s.z, s.lm, s.cl = pt, len(z), z, lm, cl; D = PF * DCX(z) / (1 + z); s.S = []; s.mid = np.sqrt((ed[1:] ** 2 + ed[:-1] ** 2) / 2)
        for c in range(NC):
            q = cl == c; T = sim.halo(c, sim.weights(c, lm[q], np.ones(q.sum()))); s.S.append(np.exp(np.interp(np.log(s.mid), np.log(np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)), np.log(T))))
        for b in range(len(NZ)):
            bt = betas(zz, NZ[b]); b0 = np.interp(z, ZG, bt[25]); Bc = D * b0; o, r = raw(O, b), raw(R, b); gs = np.array([np.interp(z, ZG, x) for x in bt]) / np.maximum(b0, 1e-9)
            for c in range(NC):
                zh = np.median(z[cl == c])
                for h in (0, 1):
                    k = np.flatnonzero((cl == c) & use[b] & ((z >= zh) == bool(h)))
                    if len(k) < 300: continue
                    q = Bc[k][:, None]; ce = dict(c=c, h=h, b=b, k=k, num=o[0][k] * q, crs=o[1][k] * q, den=o[2][k] * q * q * (1 + m[b]), wB=o[2][k] * q, rn=r[0][k] * q, rd=r[2][k] * q * q * (1 + m[b])); w = ce["den"][:, :IN].sum(1); ce.update(beta=np.average(b0[k], weights=w), zl=np.average(z[k], weights=w), g=(gs[:, k] * w).sum(1) / w.sum()); s.cells.append(ce)
    def amps(s, rings=slice(0, IN), wt=None, plant=None):
        """amplitude, its noise, the pull of a unit shape error, per cell. plant: function(cell, rings' simulated signal) -> tangential sums in place of the sky's"""
        o = []
        for ce in s.cells:
            w = np.ones(len(ce["k"])) if wt is None else wt[ce["k"]]; S = s.S[ce["c"]]; den = w @ ce["den"]; Y = (w @ ce["num"]) / den - (w @ ce["rn"]) / (w @ ce["rd"]) if plant is None else plant(s, ce, S); v = ((w[:, None] * ce["crs"]) ** 2).sum(0) / den ** 2; u = np.zeros(NR); u[rings] = 1 / v[rings]; nn = (u * S * S).sum(); e = (w @ ce["wB"]) / den * (100 / s.mid); o.append(((u * S * Y).sum() / nn, nn ** -.5, (u * S * e).sum() / nn))
        return np.array(o)
def pull(s, ce, m, x):
    """what a fault does to the amplitude of a cell of true amplitude 1 (factor), M3 apart"""
    return np.interp(x, SG, ce["g"]) if m == 1 else 1 - x * .5 / s.zm[ce["b"]] if m == 2 else 1.
PRI = {1: {"kids": .01, "new": .015}, 2: {"kids": .03, "new": .03}, 3: {"kids": .0005, "new": .0005}}
def fit(sv, A, m, prior=True, pri=None):
    """pri: {survey: (value, error)} of the fault as measured elsewhere (amendments A1, A2) in place of PRI. three amplitudes (one set for all surveys given) and one fault per survey; A: their amps(). -> f per class, faults, errors, chi-square"""
    def res(p):
        r = []
        for i, (s, a) in enumerate(zip(sv, A)):
            x = p[3 + i] if m else 0.
            for ce, (y, e, t) in zip(s.cells, a): r.append((y - p[ce["c"]] * pull(s, ce, m, x) - (-x * t if m == 3 else 0.)) / e)
            if m and pri: r.append((x - pri[s.nm][0]) / pri[s.nm][1])
            elif m and prior: r.append(x / PRI[m][s.nm])
        return np.array(r)
    sc = np.array([1.] * 3 + ([{1: .05, 2: .1, 3: .001}[m]] * len(sv) if m else [])); o = least_squares(res, np.r_[[.65] * 3, [1e-6] * (len(sv) if m else 0)], x_scale=sc, bounds=(np.r_[[-5] * 3, [-.24 if m == 1 else -5] * (len(sv) if m else 0)], np.r_[[9] * 3, [.24 if m == 1 else 1.2 if m == 2 else 5] * (len(sv) if m else 0)])); cv = np.linalg.inv(o.jac.T @ o.jac); g = np.zeros(len(o.x)); g[:3] = 1 / 3; return dict(f=o.x[:3], f0=o.x[:3].mean(), e=float(np.sqrt(g @ cv @ g)), x=o.x[3:], ex=np.sqrt(np.diag(cv))[3:], ef=np.sqrt(np.diag(cv))[:3], chi=2 * o.cost, n=sum(len(a) for a in A) - 3)
NM = {0: "M0 no fault", 1: "M1 redshifts off by s", 2: "M2 share d at or before the lens (at mean z 0.5)", 3: "M3 shape error e at 100 kpc"}
if __name__ == "__main__":
    mode = sys.argv[1]; S = [Survey("kids"), Survey("new")]; fm = lambda x, d=3: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); rng = np.random.default_rng(17)
    for s in S: P_(f"{s.nm}: {s.n:,} lone lenses, {len(s.cells)} cells; mean source redshift per bin {fm(s.zm, 2)}")
    if mode == "checks":
        bad = 0; TR = np.array([.7, .65, .6])
        for m, x in ((0, 0.), (1, -.05), (2, .15), (3, .002)):
            pl = lambda s, ce, Si: TR[ce["c"]] * pull(s, ce, m, x) * Si - (x * ce["wB"].sum(0) / ce["den"].sum(0) * (100 / s.mid) if m == 3 else 0.); A = [s.amps(plant=pl) for s in S]; r0 = fit(S, A, 0); r = fit(S, A, m, prior=False) if m else r0; ok = abs(r["f0"] - TR.mean()) < .02 * TR.mean() and (not m or np.abs(r["x"] / x - 1).max() < .05); bad += not ok
            zz = []
            for t in range(40): B = [a + np.c_[rng.normal(0, a[:, 1]), np.zeros((len(a), 2))] for a in A]; q = fit(S, B, m, prior=False); zz.append((q["f0"] - TR.mean()) / q["e"])
            ok2 = abs(np.mean(zz)) < 1.5 / np.sqrt(40) * 2 and .6 < np.std(zz) < 1.5; bad += not ok2; P_(f"{'PASS' if ok and ok2 else 'FAIL'} planted {NM[m]}, {x}: read without the fault {r0['f0']:.3f} of {TR.mean():.3f}; fitted {r['f0']:.3f}, fault {fm(r['x'], 4) if m else '-'}; with noise, 40 times: {np.mean(zz):+.2f} +- {np.std(zz):.2f} errors off, error of f {q['e']:.3f}")
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "real":
        assert "ALL PASS" in open(os.path.join(HERE, "wfi17_bins_checks.out")).read(); J = {}; A = [s.amps() for s in S]
        for s, a in zip(S, A):
            P_(f"== {s.nm}: amplitude over WFI7's simulated signal by source bin (all three classes, each cell over the class's mean)"); f = fit([s], [a], 0)
            for b in range(len(s.zm)):
                k = [i for i, ce in enumerate(s.cells) if ce["b"] == b]; w = 1 / a[k, 1] ** 2
                if k: P_(f"  bin {b + 1} (mean z {s.zm[b]:.2f}, efficiency {np.average([s.cells[i]['beta'] for i in k], weights=w):.2f}): by class " + " ".join((lambda q: f"{(a[q, 0] / a[q, 1] ** 2).sum() / (1 / a[q, 1] ** 2).sum():.2f}+-{(1 / a[q, 1] ** 2).sum() ** -.5:.2f}" if q else "   -    ")([i for i in k if s.cells[i]["c"] == c]) for c in range(3)) + f"; all, over the class means of M0 {sum(a[i, 0] * f['f'][s.cells[i]['c']] / a[i, 1] ** 2 for i in k) / sum(f['f'][s.cells[i]['c']] ** 2 / a[i, 1] ** 2 for i in k):.2f} +- {sum(f['f'][s.cells[i]['c']] ** 2 / a[i, 1] ** 2 for i in k) ** -.5:.2f}")
        for lab, sv, aa in (("kids", S[:1], A[:1]), ("DECADE", S[1:], A[1:]), ("both, one f per class", S, A)):
            P_(f"== {lab}")
            for m in range(4):
                for pr in ((True,) if m == 0 else (True, False)): r = fit(sv, aa, m, pr); J[f"{lab}|{m}|{pr}"] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()}; P_(f"  {NM[m]:52s} {'      ' if m == 0 else 'prior ' if pr else 'free  '} f {r['f0']:.3f} +- {r['e']:.3f} (by class {fm(r['f'], 2)}); fault " + (", ".join(f"{x:+.4f} +- {e:.4f}" for x, e in zip(r["x"], r["ex"])) if m else "-") + f"; chi-square {r['chi']:.1f} for {r['n'] - (0 if m == 0 or pr else len(sv))}")
        json.dump(J, open(os.path.join(HERE, "wfi17_bins_real.json"), "w"), indent=0)
    open(os.path.join(HERE, f"wfi17_bins_{mode}.out"), "w").write("\n".join(OUT) + "\n")
