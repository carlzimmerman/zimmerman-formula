"""WFI10 step 2: light, speeds and numbers against one halo mass per star-mass class and one share of orphans. python3 -W ignore -B wfi10_fit.py checks | fit [new]  (WFI10_STORE, WFI7_STORE, WFI7_CAT: folders and file outside git)
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI7_equal_mass_by_light"))
from wfi7_grade import *; from scipy.optimize import minimize; HERE = os.path.dirname(os.path.abspath(__file__))      # the import sets its own
ST = os.environ["WFI10_STORE"]; K = np.round(np.arange(-1., 3.01, .4), 1); K = np.sort(np.r_[K, 0.]); Q = np.linspace(0, 1, 5); QF = np.linspace(0, 1, 21); NL = np.array((1.15, 2., 3., 5., 7., 10., 15.)); CUTS = ("all", "slow", "inner", "outer")
N5 = np.array([-.03, -.04, -.40, .06, -.04, -.42, .11, -.09, -.37]); E5 = np.array([.04, .04, .04, .03, .02, .03, .04, .02, .03])          # WFI5, all hosts (amendment A1)
jv = lambda j: (len(j) - 1) / len(j) * ((j - np.nanmean(j, 0)) ** 2).sum(0)
def tiltx(D):
    """WFI7's lone hosts: x and log halo mass, by the rule of wfi10_box.py (amendment A2)"""
    j, y, x = D["b"], np.log10(D["M"]), np.zeros(len(D["b"]))
    for i in range(40):
        u = np.flatnonzero((j == i) & (D["sat"] == 0))
        if len(u) > 5: a, m, b = np.quantile(y[u], (.16, .5, .84)); x[u] = np.clip((y[u] - m) / max((b - a) / 2, .05), -2.5, 2.5)
    return x, y
def light(sky, sim, kern="B", kap=1., rings=slice(0, IN)):
    """amplitudes with own errors, and for each k: shift of mean log halo mass and the halo's light over the untouched one's, seen with the same weights"""
    r = Run(sky, sim, kern=kern, kap=kap, rings=rings); a = np.array([r.c[i, "all"]["A"][0] for i in range(NC)]); s = np.array([r.c[i, "all"]["sig"] for i in range(NC)]); G, D, E = (np.zeros((len(K), NC)) for _ in range(3))
    for i in range(NC):
        x, y = tiltx(sim.C[i]); c = r.c[i, "all"]; v0 = c["sv"]
        for q, k in enumerate(K): v = sim.weights(i, sky.lm[c["k"]], c["W"], np.exp(-k * x)); T = sim.halo(i, v, kern, kap); G[q, i] = (c["w"] * c["T"] * T).sum() / (c["w"] * c["T"] ** 2).sum(); ce = sim.C[i]["sat"] == 0; D[q, i] = np.average(y[ce], weights=v[ce]) - np.average(y[ce], weights=v0[ce]); m = sim.C[i]["mult"] * ce; f = np.exp(-k * x); E[q, i] = (m * f).sum() ** 2 / (m * f * f).sum() / m.sum()
    return dict(a=a, s=s, G=G, D=D, ess=E)
def boxes(nm, noise=0., draws=(1, 2)):
    z = [np.load(os.path.join(ST, f"box_{nm}_{noise}_{d}.npz")) for d in draws]; return {k: np.mean([q[k] for q in z], 0) for k in z[0].files}
def speeds(nm, B, cut="all", sky=None, B0=None):
    """per class, mean over the shells: ln pull and ln number, sky less box, as tables over k and q; own errors; D on the k grid. sky: another box taken as the sky"""
    S = np.load(os.path.join(ST, f"sky_{nm}.npz")); c = CUTS.index(cut); v = jv(S[f"j_{cut}"]) + jv(B["j"]); ys = S[f"y_{cut}"] if sky is None else sky["y"]; w = 1 / v; w = w.reshape(3, 3); w /= w.sum(0); P = 2 * (ys - B["Y"][c]).reshape(len(K), len(Q), 3, 3); P = (P * w).sum(2); ep = 2 * np.sqrt((w ** 2 * v.reshape(3, 3)).sum(0))
    k0 = list(K).index(0.)
    if sky is not None: n = np.log(sky["n"]); ne = np.sqrt(jv(np.log(np.maximum(S["net"].sum(0) - S["net"], 1e-3) / (S["hosts"].sum(0) - S["hosts"])))); M = n - np.log(B["N"])
    elif nm == "desi": M = N5 - np.log(B["N"] / B["N"][k0, -1]); ne = E5
    else: M = np.log(S["net"].sum(0) / S["hosts"].sum(0)) - np.log(B["N"]); ne = np.sqrt(jv(np.log((S["net"].sum(0) - S["net"]) / (S["hosts"].sum(0) - S["hosts"]))))
    wn = 1 / ne.reshape(3, 3) ** 2; wn /= wn.sum(0); M = (M.reshape(len(K), len(Q), 3, 3) * wn).sum(2); en = np.sqrt((wn ** 2 * ne.reshape(3, 3) ** 2).sum(0)); return dict(P=P, ep=ep, M=M, en=en, D=B["D"].reshape(len(K), 3, 3).mean(1), ess=B["ess"].reshape(len(K), 3, 3).min(1))
class Joint:
    def __init__(s, l, v, half=1., use=("light", "speed", "number")):
        s.l, s.v, s.use = l, v, use; ok = (l["ess"] >= .05) & (v["ess"] >= .05); s.lo = np.array([max(l["D"][ok[:, i], i].min(), v["D"][ok[:, i], i].min()) for i in range(3)]); s.hi = np.array([min(l["D"][ok[:, i], i].max(), v["D"][ok[:, i], i].max()) for i in range(3)])
        cv = lambda own, each, com: np.linalg.inv(np.diag(np.asarray(own) ** 2 + each ** 2) + (half * com) ** 2); s.C = dict(light=cv(l["s"], .05, .04), speed=cv(v["ep"], 0., .06), number=cv(v["en"], .05, .10))
    def at(s, tab, D, own): return np.array([np.interp(D[i], own["D"][::-1, i], tab[::-1, i]) for i in range(3)])
    def res(s, D, q, m=1.):
        t = q * (len(Q) - 1); j = min(int(t), len(Q) - 2); f = t - j; mix = lambda A: (1 - f) * A[:, j] + f * A[:, j + 1]
        return dict(light=s.l["a"] - m * s.at(s.l["G"], D, s.l), speed=s.at(mix(s.v["P"]), D, s.v), number=s.at(mix(s.v["M"]), D, s.v))
    def chi(s, D, q, m=1., parts=False):
        r = s.res(D, q, m); c = {k: float(r[k] @ s.C[k] @ r[k]) for k in s.use}; return c if parts else sum(c.values())
    def best(s, free=False, qs=QF):
        o = None
        for q in qs:
            for d0 in ((.0, .3) if o is None else (None,)):
                x0 = np.clip(np.full(3, -d0) if d0 is not None else o[1], s.lo + 1e-3, s.hi - 1e-3); b = list(zip(s.lo, s.hi)); f = (lambda x: s.chi(x[:3], q, x[3])) if free else (lambda x: s.chi(x, q)); r = minimize(f, np.r_[x0, .9] if free else x0, bounds=b + ([(.2, 3.)] if free else []), method="L-BFGS-B"); r = minimize(f, r.x, bounds=b + ([(.2, 3.)] if free else []), method="Powell", options=dict(xtol=1e-4, ftol=1e-6))
                if o is None or r.fun < o[0]: o = (float(r.fun), r.x[:3], q, float(r.x[3]) if free else 1.)
        return o
    def slip(s):
        """light over what the same halo gives matter: best factor, its error, errors from 1; light and speeds only"""
        u = s.use; s.use = ("light", "speed"); a, b = s.best(), s.best(True); lo = hi = b[3]
        for sg in (-1, 1):
            m = b[3]
            for _ in range(60):
                m += .02 * sg; c = min(minimize(lambda x: s.chi(x, q, m), b[1], bounds=list(zip(s.lo, s.hi)), method="L-BFGS-B").fun for q in (0., .25, .5, .75, 1.))
                if c - b[0] > 1: break
            lo, hi = (m, hi) if sg < 0 else (lo, m)
        s.use = u; n = math.sqrt(max(a[0] - b[0], 0)); return b[3], (hi - lo) / 2, n, a, b
def word(c, n): p = chi2.sf(c, n); return ("ONE HALO FITS ALL THREE" if p >= .05 else "NO ONE HALO FITS" if p < .01 else "CANNOT TELL"), p
def sword(m, n): return "LIGHT AND SPEEDS AGREE" if n < 2 else ("LIGHT SEES LESS" if m < 1 else "LIGHT SEES MORE") if n > 3 else "CANNOT TELL"
def pull(J, D, q=1.):
    """the box's pull at D (own orphans or q) over the untouched box's, from its speeds; and from its light"""
    t = lambda A, j: np.array([np.interp(D[i], J.v["D"][::-1, i], A[::-1, j, i]) for i in range(3)]); k0 = list(K).index(0.); return np.exp(J.v["P"][k0, -1] - t(J.v["P"], -1)), J.at(J.l["G"], D, J.l)
if __name__ == "__main__":
    np.seterr(all="ignore"); OUT = []; f = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); mode = sys.argv[1]; new = len(sys.argv) > 2; tag = mode + ("_new" if new else "")
    def P_(s): print(s, flush=True); OUT.append(s)
    sim = Sim(); sky = Sky("new" if new else "kids"); l = light(sky, sim)
    if mode == "checks":
        B = boxes("desi"); S = np.load(os.path.join(ST, "sky_desi.npz")); k0 = list(K).index(0.); d = 2 * (S["y_all"] - B["Y"][0, k0, -1]); ref = np.array([1.08, .98, .70, 1.14, .98, .77, 1.27, 1.09, .79]); e = np.abs(np.exp(d) - ref).max(); P_(f"{'PASS' if e < .02 else 'FAIL'} (a) nine DESI pulls {f(np.exp(d))}, largest difference from WFI4's {e:.3f}"); e = np.abs(l["a"] - np.array([.62, .74, .60])).max(); P_(f"{'PASS' if e < .01 else 'FAIL'} (a) light {f(l['a'], 3)}; at k = 0 the box's light over itself {f(l['G'][k0], 4)}")
        P_("forecast, change of mean log halo mass by class for k = " + f(K, 1)); [P_(f"   {'light middle heavy'.split()[i]}: D light lenses {f(l['D'][:, i])} | light over untouched {f(l['G'][:, i])}") for i in range(3)]; v = speeds("desi", B)
        for i in range(3): P_(f"   {'light middle heavy'.split()[i]}: D speed hosts {f(v['D'][:, i])} | pull over untouched, all orphans {f(np.exp(v['P'][k0, -1, i] - v['P'][:, -1, i]))}, none {f(np.exp(v['P'][k0, -1, i] - v['P'][:, 0, i]))} | numbers, all {f(np.exp(v['M'][k0, -1, i] - v['M'][:, -1, i]))}, none {f(np.exp(v['M'][k0, -1, i] - v['M'][:, 0, i]))}")
        P_("   share of net companions that are orphans, by shell and class " + f(B["orph"]))
        Z = np.load(os.path.join(ST, "box_desi_0.0_3.npz")); D0 = np.full(3, -.2); at = lambda A: np.array([np.interp(-.2, Z["D"][::-1, c], A[::-1, c]) for c in range(9)]); mk = dict(y=at(Z["Y"][0][:, 2]), n=at(Z["N"][:, 2])); lp = dict(l, a=np.array([np.interp(-.2, l["D"][::-1, i], l["G"][::-1, i]) for i in range(3)])); vp = speeds("desi", B, sky=mk)
        J = Joint(lp, vp); b = J.best(); w, p = word(b[0], 5); ok = np.abs(b[1] + .2).max() < .05 and abs(b[2] - .5) < .15 and w.startswith("ONE"); P_(f"{'PASS' if ok else 'FAIL'} (b) planted D -0.20, q 0.50: found D {f(b[1])}, q {b[2]:.2f}, chi-square {b[0]:.2f}, {w}"); J = Joint(dict(lp, a=.7 * lp["a"]), vp); m, e, n, *_ = J.slip(); P_(f"{'PASS' if sword(m, n) == 'LIGHT SEES LESS' else 'FAIL'} (c) light planted at 0.70 of what matter feels: found {m:.2f} +- {e:.2f}, {n:.1f} errors, {sword(m, n)}")
    else:
        R = {}
        for nm in ("desi", "fresh"):
            B = boxes(nm); rows = {"as graded": (l, speeds(nm, B), {}), "light without 60 to 95 kpc": (light(sky, sim, rings=slice(2, IN)), speeds(nm, B), {}), "speeds within 1000 km/s": (l, speeds(nm, B, "slow"), {}), "speeds inside 150 kpc": (l, speeds(nm, B, "inner"), {}), "speeds beyond 150 kpc": (l, speeds(nm, B, "outer"), {}), "other recipe for the halo": (light(sky, sim, "N", 9.), speeds(nm, B), {}), "common errors halved": (l, speeds(nm, B), dict(half=.5)), "no numbers": (l, speeds(nm, B), dict(use=("light", "speed")))}
            if os.path.exists(os.path.join(STORE, "sim_2720_0.1.npz")): rows["0.1 dex more scatter in the box"] = (light(sky, Sim("2720_0.1")), speeds(nm, boxes(nm, .1, (1, 2) if nm == "desi" else (1,))), {})
            for r, (a, v, kw) in rows.items():
                J = Joint(a, v, **kw); b = J.best(); dof = 5 if "use" not in kw else 2; w, p = word(b[0], dof); m, e, n, *_ = J.slip(); R[nm, r] = (w, sword(m, n)); c = J.chi(b[1], b[2], parts=True); P_(f"[{nm}] {r}: chi-square {b[0]:.1f} for {dof} (chance {p:.2g}) {w}; D {f(b[1])}, orphans kept {b[2]:.2f}; parts " + " ".join(f"{k} {x:.1f}" for k, x in c.items()) + f"; light over what matter feels {m:.2f} +- {e:.2f}, {n:.1f} errors: {sword(m, n)}")
                if r == "as graded":
                    g = J.res(b[1], b[2]); P_(f"     range of D allowed {f(J.lo)} to {f(J.hi)}; left over: light {f(g['light'])} (own {f(a['s'])}), ln pull {f(g['speed'])} (own {f(v['ep'])}), ln numbers {f(g['number'])} (own {f(v['en'])})"); pu = pull(J, b[1]); P_(f"     this halo's pull over the simulation's own: from speeds {f(pu[0])}, mean {pu[0].mean():.2f}; from light {f(pu[1])}, mean {pu[1].mean():.2f}")
                    for u in ("light", "speed", "number"): J.use = (u,); P_(f"     {u} alone asks for D " + " | ".join(f"q {q:g}: {f(J.best(qs=[q])[1])}" for q in ((1.,) if u == "light" else (0., .5, 1.)))); J.use = ("light", "speed", "number")
                    lw = B["law"]; S = np.load(os.path.join(ST, f"sky_{nm}.npz")); vv = 1 / (jv(S["j_all"]) + jv(B["j"])).reshape(3, 3); vv /= vv.sum(0)
                    for fi, ft in enumerate(FT):
                        t = 2 * (S["y_all"] - lw[fi]).reshape(len(NL), len(Q), 3, 3); t = (t * vv).sum(2); P_(f"     law on {ft}: star masses needed from speeds " + " | ".join(f"orphans kept {q:g}: " + " ".join(f"{np.exp(np.interp(0, -t[:, list(Q).index(q), i], np.log(NL))):.1f}" for i in range(3)) for q in (0., .5, 1.)))
        for nm in ("desi", "fresh"):
            for t in (0, 1): ch = [r for (n_, r), w in R.items() if n_ == nm and w[t] != R[nm, "as graded"][t]]; P_(f"[{nm}] rows that change '{R[nm, 'as graded'][t]}': {len(ch)} of {sum(n_ == nm for n_, _ in R) - 1}{': ' + ', '.join(ch) if ch else ''}")
    open(os.path.join(HERE, f"wfi10_{tag}.out"), "w").write("\n".join(OUT) + "\n")
