"""PRH1 blind second program, part 2. python3 -B blind_read.py box | sky
box: zero point S0 on both simulated universes, planted 0.7, noise trials. Uses the sky's weights and pair counts, never its light signal or speeds.
sky: the one reading. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import sys, json, time; from blind_core import *
T0 = time.time(); P = lambda *a: print(*a, flush=True); BOX = dict(um="box_um_0.12_1.6.npz", tng="box_tng_0.12_1.6.npz"); KW = dict(rms=True)
class Sky:
    def __init__(s, near=False, signal=False):
        h = np.load(os.path.join(W, "hosts_sky.npz")); s.z, s.lm, s.kids, hid = h["z"], h["lm"], h["kids"], h["hid"]; n = len(s.z); s.c = cls(s.lm); s.q = np.clip(np.digitize(s.z, SH) - 1, 0, 4); s.ok = ~hid & (s.lm < EB[-1]); I, R, V, lc = h["I"], h["R"], h["V"], h["lc"]
        k = s.ok[I] & (lc < s.lm[I] - GAP) & (R < 1.45 * RC[s.c[I]]) & (lc > LIM[s.q[I]]); s.I, s.R, s.V = I[k], R[k], V[k]; s.n = host_n(s.I, s.R, s.V, s.c, n)
        s.O2 = np.zeros((n, 11)); s.X = np.zeros((n, 11)); s.r2 = np.zeros((n, 11)); s.rx = np.zeros((n, 11)); s.p = np.zeros(n, int); s.w = np.zeros(n); s.T = np.zeros((n, 11)); s.rt = np.zeros((n, 11)); A = np.pi * (RED[1:] ** 2 - RED[:-1] ** 2); s.k = {}; s.boost = {}
        for a, nm in enumerate(("kids", "decade")):
            d = np.load(os.path.join(W, f"shear_{nm}{'near' if near else ''}.npz")); i = d["idx"]; O, Or = d["O"], d["Or"]; kk = (O[:, 1] ** 2).sum() / O[:, 2].sum(); s.k[nm] = kk; s.O2[i] = O[:, 2] / kk; s.X[i] = O[:, 1] / kk; s.r2[i] = Or[:, 2] / kk; s.rx[i] = Or[:, 1] / kk; s.p[i] = d["pt"] + 20 * a; s.rt[i] = Or[:, 0] / kk
            if signal: s.T[i] = O[:, 0] / kk
            y = (O[:, 2, 1:9] / kk).sum(1) / A[1:9].sum(); b = np.clip(((s.z[i] - .05) / .01).astype(int), 0, 26); s.w[i] = (np.bincount(b, y, 27) / np.maximum(np.bincount(b, minlength=27), 1))[b]
    def stack(s, sel=None, rv=1., fixed=None):
        g = s.ok if sel is None else s.ok & sel; n = s.n * g; S = Stack(40); x = s.p * 5 + s.c; B = lambda y: np.bincount(x, y, 200).reshape(40, 5)
        for m, y in enumerate((s.T, s.O2, None, s.rt, s.r2, s.X, s.rx)):
            for r in range(11): S.L[:, :, m, r] = B(n * n * s.O2[:, r] if m == 2 else n * y[:, r])
        k = g[s.I]; fill(S, s.p, s.c, s.I[k], s.R[k], s.V[k], s.w, True, rv)
        for m, y in enumerate((n * s.w, n * s.w * 10 ** s.lm, n * s.w * s.z, g * 1.)): S.H[:, :, m] = B(y)
        T = np.bincount(cell(s.lm, s.q), n * s.w, NCELL); return S, T
def errors(t): return np.sqrt(t["L"][:, 2] * 1.04) / t["L"][:, 1]
def jack(S, npatch, er, o, **kw):
    """class values of ln S and their jackknife copies"""
    t = S.tot(); full = [one(t, c, er[c], o, full=True, **kw) for c in range(5)]; J = np.array([[one(S.tot(p), c, er[c], o, **kw) for c in range(5)] for p in range(npatch)]); v = np.array([f["lnS"] for f in full]); return full, v, np.sqrt(((J - J.mean(0)) ** 2).sum(0) * (npatch - 1) / npatch), J
def row(n, f, e=None): P(f"  {n:7s} S {np.exp(f['lnS']):.3f}" + (f" +- {np.exp(f['lnS']) * e:.3f}" if e is not None else "") + f" | log M200 {np.log10(f['M']):.2f}, conc {f['c']:.1f}, log stars {np.log10(f['Ms']):.2f}, z {f['z']:.2f}, light chi2 {f['x2']:.1f} of {f['nk']} rings | profile slope {f['g']:.2f}, scale {f['a']:.0f} kpc, chi2 {f['xp']:.1f} | width {f['tau']:.2f}, light asks {np.round(f['sj']).astype(int)} km/s, floors {np.round(f['f'], 2)}")
if __name__ == "__main__" and sys.argv[1] == "box":
    s = Sky(); S, T = s.stack(); t = S.tot(); er = errors(t); P(f"k (scatter of the cross signal) {s.k}; hosts used {s.ok.sum():,}"); P("companions less chance ones per class", [int(s.n[s.ok & (s.c == c)].sum()) for c in range(5)], "of hosts", [int((s.ok & (s.c == c)).sum()) for c in range(5)])
    P("share of weight by shell, per class:"); TT = T.reshape(-1, 5); [P("  ", EB[c], (TT[(SUB[:-1] >= EB[c] - .01) & (SUB[:-1] < EB[c + 1] - .01)].sum(0) / TT[(SUB[:-1] >= EB[c] - .01) & (SUB[:-1] < EB[c + 1] - .01)].sum()).round(2)) for c in range(5)]; P("light's errors by ring, Msun/pc2"); P(er.round(2)); o = OPT; res = {}
    for nm in BOX:
        b = Box(BOX[nm]); Sb = b.stack(T); f, v, e, J = jack(Sb, 48, er, o, z=.2, **KW) if len(sys.argv) < 3 else ([one(Sb.tot(), c, er[c], o, z=.2, full=True, **KW) for c in range(5)], None, None, None); P(f"{nm}, {time.time() - T0:.0f} s"); [row(f"{EB[c]}", f[c], None if e is None else e[c] * 3 ** .5) for c in range(5)]; tb = Sb.tot(); pl = [np.exp(one(tb, c, er[c], o, z=.2, boost=1 / .7, **KW) - f[c]["lnS"]) for c in range(5)]; P("   planted 0.7 comes back as", np.round(pl, 3)); res[nm] = f; rng = np.random.default_rng(7)
        if len(sys.argv) < 3:
            for pn, bo in (("noise only", 1.), ("planted 0.7 with noise", 1 / .7)): x = np.array([[one(tb, c, er[c], o, z=.2, boost=bo, noise=er[c] * rng.normal(size=11), **KW) - f[c]["lnS"] for c in range(5)] for _ in range(40)]); P(f"   {pn}, 40 trials: mean S ratio {np.exp(x.mean(0)).round(3)}, scatter in ln S {x.std(0).round(3)}")
    P("half difference in ln S", np.round([.5 * (res["um"][c]["lnS"] - res["tng"][c]["lnS"]) for c in range(5)], 3), f"{time.time() - T0:.0f} s")
# ---------------------------------------------------------------- the one reading of the sky
from scipy.stats import chi2 as CHI
def lift(s, sel):
    """surplus of sources round hosts over random points, by class and ring, set to 1 in the two outer rings, never below 1"""
    g = s.ok if sel is None else s.ok & sel; n = s.n * g; a, b = (np.array([[(n * y[:, r])[s.c == c].sum() for r in range(11)] for c in range(5)]) for y in (s.O2, s.r2)); q = a / b; q /= (a[:, 9:].sum(1) / b[:, 9:].sum(1))[:, None]; return np.maximum(q, 1.)
def measure(s, bx, sel=None, o=OPT, up=False):
    S, T = s.stack(sel, o["rv"]); er = errors(S.tot()); er = np.where(np.isfinite(er) & (er > 0), er, 1e9); npt = np.flatnonzero(S.H[:, :, 3].sum(1) > 0); bo = lift(s, sel) if up else np.ones((5, 11)); t = S.tot(); full = [one(t, c, er[c], o, boost=bo[c], full=True, **KW) for c in range(5)]
    J = np.array([[one(S.tot(p), c, er[c], o, boost=bo[c], **KW) for c in range(5)] for p in npt]); m = len(npt); r = dict(full=full, sky=np.array([f["lnS"] for f in full]), J=J, es=np.sqrt(((J - J.mean(0)) ** 2).sum(0) * (m - 1) / m), S=S, er=er)
    for nm in bx:
        Sb = bx[nm].stack(T, o["rv"]); tb = Sb.tot(); r[nm] = np.array([one(tb, c, er[c], o, z=.2, **KW) for c in range(5)]); j = np.array([[one(Sb.tot(p), c, er[c], o, z=.2, **KW) for c in range(5)] for p in range(48)]); r["e" + nm] = np.sqrt(((j - j.mean(0)) ** 2).sum(0) * 47 / 48 * 3)
    return r
def joint(r, zero=("um", "tng"), keep=(0, 1, 2, 3, 4), show=None):
    k = list(keep); x = (r["sky"] - np.mean([r[n] for n in zero], 0))[k]; eb = np.sqrt(sum(r["e" + n] ** 2 for n in zero))[k] / len(zero); e = np.hypot(r["es"][k], eb); w = 1 / e ** 2; w /= w.sum(); y = (w * x).sum(); ch = np.sqrt((w ** 2 * e ** 2).sum()); hd = .5 * (r["um"] - r["tng"])[k]; h = (w * np.abs(hd)).sum(); hs = abs((w * hd).sum()); co = np.sqrt(h ** 2 + .05 ** 2 + .05 ** 2); tot = np.hypot(ch, co); Sp = np.exp(y)
    ww = 2 / 3 * (Sp - 1) / (2 - Sp); E = 2 / 3 * Sp * tot / (2 - Sp) ** 2; a = abs(ww) / E; m = len(r["J"]); jj = (w * r["J"][:, k]).sum(1); ej = np.sqrt(((jj - jj.mean()) ** 2).sum() * (m - 1) / m); word = "PRESSURE SEEN (if both skies agree in sign)" if a >= 3 else "HINT OF PRESSURE" if a >= 2 else "NO PRESSURE SEEN" if E <= .10 else "CANNOT TELL"
    P(f"  {show or '':44s} ln S' {y:+.3f} +- {ch:.3f} chance (sky only, joint jackknife {ej:.3f}) +- {co:.3f} common (boxes {h:.3f}, with signs {hs:.3f}); S' {Sp:.3f}; w {ww:+.3f}, E {E:.3f}, {ww / E:+.1f} E: {word}"); return dict(y=y, ch=ch, co=co, w=ww, E=E, word=word, x=x, e=e, wt=w, ej=ej, eb=eb)
if __name__ == "__main__" and sys.argv[1] == "sky":
    s = Sky(signal=True); bx = {n: Box(BOX[n]) for n in BOX}; r = measure(s, bx); t = r["S"].tot(); L = t["L"]; P(f"MAIN, {time.time() - T0:.0f} s"); [row(f"{EB[c]}", r["full"][c], r["es"][c]) for c in range(5)]
    P("light, Msun/pc2, by class (random points off)"); [P("  ", EB[c], dsigma(L[c]).round(2), "\n    err", r["er"][c].round(2)) for c in range(5)]
    P("S0 um ", np.exp(r["um"]).round(3), "+-", (np.exp(r["um"]) * r["eum"]).round(3)); P("S0 tng", np.exp(r["tng"]).round(3), "+-", (np.exp(r["tng"]) * r["etng"]).round(3)); s0 = np.exp(.5 * (r["um"] + r["tng"])); P("S0    ", s0.round(3)); P("S sky ", np.exp(r["sky"]).round(3), "+-", (np.exp(r["sky"]) * r["es"]).round(3)); P("S'    ", (np.exp(r["sky"]) / s0).round(3)); M = joint(r, show="JOINT"); P("   errors of ln S' by class", M["e"].round(3), "weights", M["wt"].round(2))
    cr = L[:, 5] / L[:, 1] - L[:, 6] / L[:, 4]; x = (cr / r["er"])[:, 1:9]; P(f"check 1 cross signal: chi2 {(x ** 2).sum():.1f} of 40, p {CHI.sf((x ** 2).sum(), 40):.3f}"); u = np.array([use(c, OPT) for c in range(5)]); x = (L[:, 3] / L[:, 4] / r["er"]); P(f"check 2 random points: rms {np.sqrt((x[u] ** 2).mean()):.3f} of the light's error (line 0.333), largest {np.abs(x[u]).max():.2f}"); P("check 3 light fits, p by class", [round(float(CHI.sf(f["x2"], max(f["nk"] - 1, 1))), 3) for f in r["full"]])
    sk = {}
    for nm, g in (("KiDS alone", s.kids), ("DECADE alone", ~s.kids)): q = measure(s, bx, g); P(f"   {nm}: S sky {np.exp(q['sky']).round(3)} +- {(np.exp(q['sky']) * q['es']).round(3)}; S0 um {np.exp(q['um']).round(3)}, tng {np.exp(q['tng']).round(3)}"); sk[nm] = joint(q, show=nm)
    a, b = sk.values(); P(f"check 4 the two skies: difference {a['y'] - b['y']:+.3f}, {(a['y'] - b['y']) / np.hypot(a['ej'], b['ej']):+.1f} errors (line 2.5)")
    sl = np.log10([f["M"] for f in r["full"]]); hd = .5 * (r["um"] - r["tng"]); e = np.hypot(M["e"], hd.std(ddof=1)); w = 1 / e ** 2; xm = (w * sl).sum() / w.sum(); D = (w * (sl - xm) ** 2).sum(); B_ = (w * (sl - xm) * M["x"]).sum() / D; P(f"slope of ln S' on log mass {B_:+.3f} +- {D ** -.5:.3f} per decade: {'TREND' if abs(B_) * D ** .5 >= 3 else 'NO TREND'}")
    P("variants, done alike on sky and boxes"); O = lambda **k: {**OPT, **k}
    for nm, o in (("light from 100 kpc", O(rlo=100.)), ("light only out to RC", O(rhi=1.)), ("concentration free by 0.30 dex", O(sc=.30)), ("speeds only inside 0.7 RC", O(rv=.7))): joint(measure(s, bx, o=o), show=nm)
    joint(measure(s, bx, up=True), show="light corrected for surplus of sources"); joint(r, zero=("um",), show="UniverseMachine alone as zero point"); joint(r, zero=("tng",), show="TNG300 alone as zero point"); joint(r, keep=(0, 1, 3, 4), show="class 11.2 to 11.5 left out")
    for nm, g in (("redshift below 0.15", s.z < .15), ("redshift above 0.15", s.z >= .15)): joint(measure(s, bx, g), show=nm)
    del s; s = Sky(near=True, signal=True); joint(measure(s, bx), show="sources 0.2 behind the host"); P(f"{time.time() - T0:.0f} s")
