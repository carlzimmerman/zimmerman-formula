"""WFI15 step 3: does the misfit of light, speeds and numbers survive the freedoms real simulations differ by? python3 -W ignore -B wfi15_fit.py scatter | checks | fit | orphans
Rules and ranges: FROZEN_CRITERIA.md. Errors and sky numbers are WFI10's. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import itertools, math, json, pickle
from wfi15_box import *
from scipy.optimize import minimize; from scipy.stats import chi2
ST = os.environ["WFI10_STORE"]; AL, SG, QO = (0., .5, 1.), (.05, .15, .25, .35, .5), (0., .5, 1.); fn = lambda a, s, q: f"a{a:g}_s{s:g}_q{q:g}"; CN = list(CUT); NAMES = ("light", "middle", "heavy")
N5 = np.array([-.03, -.04, -.40, .06, -.04, -.42, .11, -.09, -.37]); E5 = np.array([.04, .04, .04, .03, .02, .03, .04, .02, .03])          # WFI5, all hosts
jv = lambda j: (len(j) - 1) / len(j) * ((j - np.nanmean(j, 0)) ** 2).sum(0); f_ = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
LOG = []
def P_(s=""): print(s, flush=True); LOG.append(s)
LT = pickle.load(open(os.path.join(OUT, "light.pkl"), "rb")) if os.path.exists(os.path.join(OUT, "light.pkl")) else None
def load(v, draws=(1, 2)): z = [np.load(os.path.join(OUT, f"v_{v}_{d}.npz")) for d in draws]; return {k: np.mean([a[k] for a in z], 0) for k in z[0].files if k[:2] not in ("h0", "h1", "h2", "x0", "x1", "x2", "l0", "l1", "l2")}
def lt(v, key, draws=(1, 2)): return np.mean([LT[f"{v}_{d}"][key] for d in draws], 0)
def scatter():
    """true scatter in log star mass on DESI's scale at fixed order variable, by class; also UM's own, against each alpha"""
    B, g0 = catalogue("um", 1); V = (B["BOX"] / .7) ** 3; o = {}
    def one(x, a):
        p = (1 - a) / 3 * np.log10(g0["mp"]) + a * np.log10(np.maximum(g0["vmp"], 1.)); lm = remap7(x, scales(np.sort(x)[::-1], V)[0]); k = (lm > 9) & ~g0["orph"]; b = np.floor(p / .02).astype(int); b = np.where(k, b - b[k].min(), -1); n = np.bincount(b[k]); m = np.bincount(b[k], lm[k]) / np.maximum(n, 1); v = np.sqrt(np.bincount(b[k], lm[k] ** 2) / np.maximum(n, 1) - m ** 2); return [float(np.average(v[(m > lo) & (m < hi)], weights=n[(m > lo) & (m < hi)])) if ((m > lo) & (m < hi) & (n > 20)).any() else np.nan for lo, hi in zip(MC[:-1], MC[1:])]
    for a in AL: o[f"um against alpha {a:g}"] = one(g0["x"], a); P_(f"UM's own recipe, order variable alpha {a:g}: scatter by class {f_(o[f'um against alpha {a:g}'], 3)}")
    for a in AL:
        for s in SG: x = shamorder(dict(np.load(os.path.join(OUT, "um.npz"))), a, s, 1., np.random.default_rng(101)); o[fn(a, s, 1.)] = one(x, a); P_(f"alpha {a:g} nominal {s:g}: true scatter by class {f_(o[fn(a, s, 1.)], 3)}")
    json.dump(o, open(os.path.join(OUT, "scatter.json"), "w"))
class Model:
    """forecasts for one speed sample and one light sky: ln light (over UM), ln pull and ln number by class (over UM), as functions of alpha, sigma, q, gas, sigma_8, concentration"""
    def __init__(s, nm, n, cut="all"):
        s.nm, s.n, c = nm, n, CN.index(cut); S = np.load(os.path.join(ST, f"sky_{nm}.npz")); u = load("um"); Yu = u[f"{nm}_Y"][c]; v = jv(S[f"j_{cut}"]) + jv(u[f"{nm}_JK"][c]); w = (1 / v).reshape(3, 3); w /= w.sum(0); s.wp = w; s.ep = 2 * np.sqrt((w ** 2 * v.reshape(3, 3)).sum(0)); red = lambda y: (y.reshape(3, 3) * w).sum(0)
        s.P0 = 2 * red(S[f"y_{cut}"] - Yu); ns = np.log(S["net"].sum(0) / S["hosts"].sum(0)); en = E5 if nm == "desi" else np.sqrt(jv(np.log((S["net"].sum(0) - S["net"]) / (S["hosts"].sum(0) - S["hosts"])))); wn = (1 / en.reshape(3, 3) ** 2); wn /= wn.sum(0); rn = lambda y: (y.reshape(3, 3) * wn).sum(0); s.en = np.sqrt((wn ** 2 * en.reshape(3, 3) ** 2).sum(0)); lu = np.log(u[f"{nm}_N"]); s.N0 = rn(N5) if nm == "desi" else rn(ns - lu); s.N0w4 = rn(ns - lu)
        s.S = (3, len(SG), 3); s.dP, s.dN, s.dL, s.HM = (np.zeros(s.S + (3,)) for _ in range(4)); s.RP = np.zeros(s.S + (len(MF), 3)); s.LM = np.zeros(s.S + (3,)); s.LC = np.zeros(s.S + (3,)); s.own = np.zeros(s.S + (3,)); l0 = lt("um", n + "0")
        for ia, isg, iq in itertools.product(range(3), range(len(SG)), range(3)):
            t = fn(AL[ia], SG[isg], QO[iq]); z = load(t); j = (ia, isg, iq); s.dP[j] = 2 * red(z[f"{nm}_Y"][c] - Yu); s.dN[j] = rn(np.log(z[f"{nm}_N"]) - lu); s.RP[j] = 2 * np.array([red(r - z[f"{nm}_Y"][0]) for r in z[f"{nm}_R"]]); l = [lt(t, f"{n}{k}") for k in range(3)]; s.dL[j] = np.log(l[0][:, 0] / l0[:, 0]); s.LM[j], s.LC[j] = (np.log(l[k][:, 0] / l[0][:, 0]) / math.log(1.1) for k in (1, 2)); s.HM[j] = l[0][:, 1] - l0[:, 1]; s.own[j] = l[0][:, 5] / l[0][:, 0]
        s.umR = 2 * np.array([red(r - u[f"{nm}_Y"][0]) for r in u[f"{nm}_R"]]); l = [lt("um", f"{n}{k}") for k in range(3)]; s.umL = [np.log(l[k][:, 0] / l[0][:, 0]) / math.log(1.1) for k in (1, 2)]; s.umown = l[0][:, 5] / l[0][:, 0]; s.M0 = l0[:, 1]
        J = json.load(open(os.path.join(LN, "WFI7_equal_mass_by_light", f"wfi7_{n}_real.json"))); s.a = np.array([J["all"]["a"][i][0] for i in range(3)]) / l0[:, 0]; s.ea = np.array([J["all"]["a"][i][1] for i in range(3)])
        G = np.load(os.path.join(OUT, "gas.npy")); C_ = json.load(open(os.path.join(OUT, "cosmo.json"))); x = np.array([11.5, 12, 12.3, 12.7, 13.3, 14]); sb = np.interp(s.M0, x, np.log(C_["Simba's box, 0.82, matter 0.30, h 0.68"])); s.gL = np.log(np.array([np.interp(m, G[:, 0], G[:, 8]) for m in s.M0])) - .75 * sb; s.gP = np.log(np.array([np.interp(m, G[:, 0], G[:, 10:14].mean(1)) for m in s.M0])) - .75 * sb; s.cM = np.interp(s.M0, x, np.log(C_["sigma_8 0.77"])) / (.77 - .823); s.cm = np.log(C_["sigma_8 0.77"][0]) / (.77 - .823)
        mu = lambda y: np.log(1 + y) - y / (1 + y); M = 10 ** s.M0; R = (3 * M / (4 * np.pi * 105 * 136 * .823)) ** (1 / 3); c = 8.5 * (M / 1e13) ** -.09; q = 175 * c / R; s.IC = (np.log(mu(q * 1.1) / mu(c * 1.1)) - np.log(mu(q) / mu(c))) / math.log(1.1); q2 = q * 1.1 ** (-1 / 3); s.IM = 1 + (np.log(mu(q2)) - np.log(mu(q))) / math.log(1.1)           # mass inside 175 kpc per unit of ln c, ln M
        s.sig = json.load(open(os.path.join(OUT, "scatter.json"))) if os.path.exists(os.path.join(OUT, "scatter.json")) else None; s.st = np.array([[np.nanmean(s.sig[fn(a, b, 1.)]) for b in SG] for a in AL]); s.base = None; s.half = 1.; s.fast = 0.; s.use = ("light", "speed", "number"); s.pen = PEN; s.fix = {}; s.cov()
    def cov(s): cv = lambda own, each, com: np.linalg.inv(np.diag(np.asarray(own) ** 2 + each ** 2) + (s.half * com) ** 2); s.C = dict(light=cv(s.ea, .05, .04), speed=cv(s.ep, 0., .06), number=cv(s.en, .05, .10))
    def tri(s, T, a, g, q):
        o = 0
        for (i, u), (j, v), (k, w) in itertools.product(*[((int(x), 1 - x + int(x)), (min(int(x) + 1, n - 1), x - int(x))) for x, n in ((a, 3), (g, len(SG)), (q, 3))]): o = o + (u * v * w) * T[i, j, k] if u * v * w else o
        return o
    def fc(s, x):
        """x: alpha 0..1, scatter as grid position 0..4, q, g, sigma_8, concentration factor -> ln light, ln pull, ln number over UM's; true scatter"""
        a, g, q = min(max(x[0], 0), 1) * 2, min(max(x[1], 0), len(SG) - 1), min(max(x[2], 0), 1) * 2; T = lambda t: s.tri(t, a, g, q); L_, P, N = T(s.dL), T(s.dP), T(s.dN); RP, LM, LC_, ow = T(s.RP), T(s.LM), T(s.LC), T(s.own); i = int(a); st = sum(w * np.interp(g, range(len(SG)), s.st[k]) for k, w in ((i, 1 - a + i), (min(i + 1, 2), a - i)))
        if s.base is not None: L_, P, N = L_ - s.base[0], P - s.base[1], N - s.base[2]
        ds = x[4] - .823; dM = s.cM * ds; dc = np.log(x[4] / .823) + np.log(x[5]); L_ = L_ + np.log(1 + ow * (np.exp(x[3] * s.gL) - 1)) + LM * dM + LC_ * dc; lm = x[3] * s.gP + s.IM * dM + s.IC * dc; xs = np.log(np.r_[.65, .8, 1., 1.1, 1.25]); R = np.vstack([RP[3], RP[2], np.zeros(3), RP[0], RP[1]])
        P = P + np.array([np.interp(v, xs, R[:, c]) if xs[0] < v < xs[-1] else (R[0, c] * v / xs[0] if v < 0 else R[-1, c] * v / xs[-1]) for c, v in enumerate(lm)]); N = N + .8 * (dM - s.cm * ds); return L_, P + s.fast * min(max(x[2], 0), 1) * FAST, N, st
    def res(s, x, slip=1.): L_, P, N, st = s.fc(x); return dict(light=s.a - slip * np.exp(L_), speed=s.P0 - P, number=s.N0 - N), st
    def chi(s, x, parts=False, slip=1.):
        r, st = s.res(x, slip); c = {k: float(r[k] @ s.C[k] @ r[k]) for k in s.use}; c["ranges"] = sum(((v - m) / e) ** 2 for v, (m, e) in zip((x[0], st, x[2], x[3], x[4], x[5]), s.pen) if e); return c if parts else sum(c.values())
    def best(s, free=(0, 1, 2, 3, 4, 5), start=None):
        o = None; mid = np.array([.57, 1.2, .5, .5, .811, 1.]) if start is None else np.array(start, float); fx = {**s.fix}
        for k, v in fx.items(): mid[k] = v
        free = [k for k in free if k not in fx]; bd = [BD[k] for k in free]; sc = np.array([.25, 1., .4, .3, .02, .08])[free]
        for d in itertools.product((-1, 1), repeat=min(3, len(free))):
            x0 = np.clip(mid[free] + sc * np.r_[np.array(d) * .8, np.zeros(len(free) - len(d))], [b[0] for b in bd], [b[1] for b in bd])
            def F_(y): z = mid.copy(); z[free] = y; return s.chi(z)
            r = minimize(F_, x0, bounds=bd, method="Powell", options=dict(xtol=1e-3, ftol=1e-5, maxiter=30)); z = mid.copy(); z[free] = r.x
            if o is None or r.fun < o[0]: o = (float(r.fun), z)
        return o
PEN = ((.57, .25), (.17, .05), (0, 0), (.5, .35), (.811, .02), (1., .10)); NOP = ((0, 0),) * 6; BD = ((0., 1.), (0., 4.), (0., 1.), (0., 1.5), (.75, .87), (.7, 1.4)); UM0 = np.array([.5, 2., 1., 0., .823, 1.])
FAST = np.log(np.array([1.09, 1.15, 1.26]))          # wfi15_orphans.out: pull if orphans moved as other satellites at their distance (amendment A1, extra row)
KN = ("alpha", "scatter", "orphans kept", "gas", "sigma_8", "conc")
def x0(M): r = dict(light=M.a - 1, speed=M.P0, number=M.N0); return sum(float(r[k] @ M.C[k] @ r[k]) for k in M.use)
def show(M, x): L_, P, N, st = M.fc(x); return f"alpha {x[0]:.2f}, scatter {st:.2f}, orphans {x[2]:.2f}, gas {x[3]:.2f}, sigma_8 {x[4]:.3f}, conc {x[5]:.2f} | light {f_(np.exp(L_))} pull {f_(np.exp(P))} numbers {f_(np.exp(N))} of UM's"
def word(P, share, rest, power): return "THE SIMULATION EXPLAINS IT" if P >= .05 and min(rest) >= .01 and power else "CANNOT TELL (no power)" if P >= .05 and min(rest) >= .01 else "A PART" if share >= .3 else "DOES NOT" if P < .01 else "CANNOT TELL"
def main_fit(cut="all", fix=None, pen=None, half=1., use=None, base=False, fast=0., skies=(("kids", "desi"), ("kids", "fresh"), ("new", "desi"), ("new", "fresh")), say=None):
    o = []
    for n, nm in skies:
        M = Model(nm, n, cut); M.half = half; M.fast = fast; M.cov(); M.fix = fix or {}; M.pen = pen or PEN; M.use = use or M.use
        if base: a = .57 * 2; g = np.interp(.17, np.mean([M.st[1], M.st[1]], 0), range(len(SG))); M.base = [M.tri(t, a, g, 2) for t in (M.dL, M.dP, M.dN)]
        nn = 3 * len(M.use); X0 = x0(M); b = M.best(); sh = min(max((X0 - b[0]) / (X0 - nn), 0), 1) if X0 > nn else np.nan; p = chi2.sf(b[0], nn); o.append((n, nm, X0, b[0], p, sh, b[1], M))
        if say: P_(f"  light {n}, galaxies {nm}: UM as it comes {X0:.1f}, with the freedoms {b[0]:.1f} for {nn} (chance {p:.2g}), share explained {sh:.2f}; parts " + " ".join(f"{k} {v:.1f}" for k, v in M.chi(b[1], parts=True).items())); P_("      " + show(M, b[1])); r, _ = M.res(b[1]); P_("      left over: light over forecast " + f_(M.a / (M.a - r["light"])) + "; pull " + f_(np.exp(r["speed"])) + "; numbers " + f_(np.exp(r["number"])))
    return o
def power(M, x, plant=.70):
    """a mock sky exactly as the model says at x, light times plant: best chi-square with and without"""
    keep = M.a, M.P0, M.N0; L_, P, N, _ = M.fc(x); M.P0, M.N0 = P, N; o = []
    for m in (1., plant): M.a = m * np.exp(L_); o.append(M.best());
    M.a, M.P0, M.N0 = keep; return o
def candidates():
    """by what factor each cause moves light, pull and numbers, class by class, each alone, from UM; at one error of its range and at its extreme"""
    M = {nm: Model(nm, "kids") for nm in ("desi", "fresh")}; J = {}
    P_("candidate, each alone: factor on light | pull (DESI) | numbers (DESI) | pull (fresh) | numbers (fresh); light, middle, heavy galaxies")
    def um(M_, x3=0., s8=.823, c=1.):
        o = M_.own, M_.RP, M_.LM, M_.LC, M_.dL, M_.dP, M_.dN; t = lambda v: np.broadcast_to(v, M_.S + np.shape(v)); M_.own, M_.RP, M_.LM, M_.LC = t(M_.umown), t(M_.umR), t(M_.umL[0]), t(M_.umL[1]); z = t(np.zeros(3)); M_.dL = M_.dP = M_.dN = z; r = M_.fc([.5, 2., 1., x3, s8, c])[:3]; M_.own, M_.RP, M_.LM, M_.LC, M_.dL, M_.dP, M_.dN = o; return r
    def row(lab, f): a, b = f(M["desi"]), f(M["fresh"]); P_(f"{lab:58s} {f_(np.exp(a[0]))} | {f_(np.exp(a[1]))} | {f_(np.exp(a[2]))} | {f_(np.exp(b[1]))} | {f_(np.exp(b[2]))}"); J[lab] = [np.concatenate(a).tolist(), np.concatenate(b).tolist()]
    row("gas, Simba's in full (g = 1)", lambda m: um(m, 1.)); row("gas, middle of the range (g = 0.5)", lambda m: um(m, .5)); row("sigma_8 0.77", lambda m: um(m, 0., .77)); row("sigma_8 0.803 (one error)", lambda m: um(m, 0., .803)); row("concentrations 10 per cent lower", lambda m: um(m, 0., .823, .9)); row("concentrations 20 per cent lower", lambda m: um(m, 0., .823, .8))
    gs = lambda m, a, st: float(np.interp(st, [sum(w * m.st[k][j] for k, w in ((int(2 * a), 1 - 2 * a + int(2 * a)), (min(int(2 * a) + 1, 2), 2 * a - int(2 * a)))) for j in range(len(SG))], range(len(SG)))); at = lambda m, a, st, q: np.array(m.fc([a, gs(m, a, st), q, 0., .823, 1.])[:3])
    row("star masses given anew at the printed middle, orphans kept", lambda m: at(m, .57, .17, 1.)); row("the same, orphans dropped before matching", lambda m: at(m, .57, .17, 0.))
    row("scatter 0.22 for 0.17", lambda m: at(m, .57, .22, 1.) - at(m, .57, .17, 1.)); row("scatter 0.30 for 0.17", lambda m: at(m, .57, .30, 1.) - at(m, .57, .17, 1.)); row("scatter 0.40 for 0.17", lambda m: at(m, .57, .40, 1.) - at(m, .57, .17, 1.)); row("order by peak speed for middle (alpha 1 for 0.57)", lambda m: at(m, 1., .17, 1.) - at(m, .57, .17, 1.)); row("order by peak mass for middle (alpha 0 for 0.57)", lambda m: at(m, 0., .17, 1.) - at(m, .57, .17, 1.)); row("orphans dropped for kept, scatter 0.17", lambda m: at(m, .57, .17, 0.) - at(m, .57, .17, 1.)); row("orphans dropped for kept, scatter 0.30", lambda m: at(m, .57, .30, 0.) - at(m, .57, .30, 1.)); json.dump(J, open(os.path.join(OUT, "moves.json"), "w"), indent=0)
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = sys.argv[1]
    if mode == "scatter": scatter()
    if mode == "checks":
        for nm in ("desi", "fresh"):
            z = [np.load(os.path.join(ST, f"box_{nm}_0.0_{d}.npz")) for d in (1, 2)]; k0 = 3; u = load("um"); d = np.exp(2 * (np.mean([a["Y"][0, k0, -1] for a in z], 0) - u[f"{nm}_Y"][0])); r = u[f"{nm}_N"] / np.mean([a["N"][k0, -1] for a in z], 0); e = np.sqrt(jv(u[f"{nm}_JK"][0])) * 2; P_(f"(a) {nm}: pull of WFI10's box over this one {f_(d, 3)}; numbers this over that {f_(r, 3)}; largest difference {max(abs(d - 1).max(), abs(r - 1).max()):.3f} ({'PASS' if max(abs(d - 1).max(), abs(r - 1).max()) < .02 else 'above 0.02'}); own noise of the box's pull {f_(e, 3)}; by class, as the fit uses it {f_(np.exp(2 * np.log(d).reshape(3, 3).mean(0) / 2), 3)}")
        for n in ("kids", "new"): l = lt("um", n + "0")[:, 0]; P_(f"(a) light of this program's UM hosts over WFI7's, {n}: {f_(l, 3)} {'PASS' if abs(l - 1).max() < .02 else 'FAIL'}")
        M = Model("desi", "kids"); z = load("a0.5_s0.25_q0.5", (3,)); c = 0; u = load("um"); red = lambda y: (y.reshape(3, 3) * M.wp).sum(0); L3 = np.log(lt("a0.5_s0.25_q0.5", "kids0", (3,))[:, 0] / lt("um", "kids0")[:, 0]); x = np.array([.5, 2., .5, .5, .823, 1.]); L_, P, N, st = M.fc(x); L0 = M.fc(np.r_[x[:3], 0., .823, 1.]); keep = M.a, M.P0, M.N0; wn = None
        M.a = np.exp(L3 + L_ - L0[0]); M.P0 = 2 * red(z["desi_Y"][0] - u["desi_Y"][0]) + P - L0[1]; M.N0 = np.log(z["desi_N"] / u["desi_N"]).reshape(3, 3).mean(0); M.pen = ((.5, .25), (st, .05), (0, 0), (.5, .35), (.823, .02), (1., .1)); b = M.best(); h = M.tri(M.HM, b[1][0] * 2, b[1][1], b[1][2] * 2) - M.tri(M.HM, 1., 2., 1.); p = chi2.sf(b[0], 9); ok = p > .05 and abs(h).max() < .05 and abs(b[1][2] - .5) < .25; P_(f"(b) mock sky (alpha 0.5, nominal scatter 0.25, q 0.5, g 0.5, third draw): {'PASS' if ok else 'FAIL'}; chi-square {b[0]:.2f}, chance {p:.2f}; {show(M, b[1])}; halo mass off by {f_(h, 3)} dex"); M.pen = NOP; M.fix = {3: .5, 4: .823, 5: 1.}; b = M.best(); P_(f"    the same without any penalty, assignment alone free: chi-square {b[0]:.2f}; {show(M, b[1])}")
        M.a, M.P0, M.N0 = keep; M.fix = {}; M.pen = PEN; mid = np.array([.57, 1.2, .5, .5, .811, 1.]); a, b = power(M, mid); P_(f"(c) light planted at 0.70 on the middle mock: chi-square {a[0]:.2f} without, {b[0]:.2f} with: {'PASS, noticed' if b[0] - a[0] >= 4 else 'NOT NOTICED: no power for EXPLAINS'}; the fit then takes {show(M, b[1])}")
        l = np.exp(np.log(lt("umshuf", "kids0", (2,))[:, 0])); C = M.C["light"]; r = M.a - l; P_(f"(d) MUTATE, halo masses shuffled: light over UM's {f_(l)}, against the sky chi-square {r @ C @ r:.0f} for 3 (UM's own {(M.a - 1) @ C @ (M.a - 1):.0f}), pull {f_(np.exp(2 * red(np.load(os.path.join(OUT, 'v_umshuf_2.npz'))['desi_Y'][0] - u['desi_Y'][0])))}, numbers {f_(np.exp(np.log(np.load(os.path.join(OUT, 'v_umshuf_2.npz'))['desi_N'] / u['desi_N']).reshape(3, 3).mean(0)))}")
    if mode == "moves": candidates()
    if mode == "fit":
        P_("SKY over UM: light KiDS " + f_(Model("desi", "kids").a) + " DECADE " + f_(Model("desi", "new").a) + "; pull DESI " + f_(np.exp(Model("desi", "kids").P0)) + " fresh " + f_(np.exp(Model("fresh", "kids").P0)) + "; numbers DESI " + f_(np.exp(Model("desi", "kids").N0)) + " fresh " + f_(np.exp(Model("fresh", "kids").N0)))
        P_("MAIN READING, ranges as fixed"); R = main_fit(say=True); M = R[0][-1]; a, b = power(M, R[0][6]); pw = b[0] - a[0] >= 4; P_(f"  power: light planted at 0.70 on a mock sky made at this best point: chi-square {a[0]:.1f} to {b[0]:.1f}"); W0 = word(R[0][4], R[0][5], [r[4] for r in R[1:]], pw); P_(f"WORD: {W0}; share {R[0][5]:.2f} (all four {f_([r[5] for r in R])})"); ch = []
        for lab, kw in (("orphans all kept", dict(fix={2: 1.})), ("no gas", dict(fix={3: 0.})), ("Simba's gas in full", dict(fix={3: 1.})), ("scatter's range doubled", dict(pen=(PEN[0], (.17, .10)) + PEN[2:])), ("speeds within 1000 km/s", dict(cut="slow")), ("speeds inside 150 kpc", dict(cut="inner")), ("common errors halved", dict(half=.5)), ("no numbers", dict(use=("light", "speed"))), ("UM's own recipe as the middle", dict(base=True))):
            r = main_fit(**kw); M_ = r[0][-1]; a, b = power(M_, r[0][6]); w = word(r[0][4], r[0][5], [q[4] for q in r[1:]], b[0] - a[0] >= 4); ch += [lab] if w != W0 else []; P_(f"  row {lab}: X0 {f_([q[2] for q in r], 1)} | X1 {f_([q[3] for q in r], 1)} | chance {' '.join(f'{q[4]:.2g}' for q in r)} | share {f_([q[5] for q in r])} | planted 0.70: {a[0]:.1f} to {b[0]:.1f} | {w}")
        P_(f"rows that change the word: {len(ch)} of 9{': ' + ', '.join(ch) if ch else ''}")
        P_("extra rows of amendment A1, not counted")
        for lab, kw in (("orphans as fast as other satellites", dict(fast=1.)), ("the same, all kept", dict(fast=1., fix={2: 1.})), ("gas as TNG300 in print (g 0.3 +- 0.15)", dict(pen=PEN[:3] + ((.3, .15),) + PEN[4:])), ("no gas, sigma_8 0.823, concentrations as they are", dict(fix={3: 0., 4: .823, 5: 1.}))):
            r = main_fit(**kw); P_(f"  {lab}: X0 {f_([q[2] for q in r], 1)} | X1 {f_([q[3] for q in r], 1)} | chance {' '.join(f'{q[4]:.2g}' for q in r)} | share {f_([q[5] for q in r])}"); P_("      " + show(r[0][-1], r[0][6]))
        P_("ANY ASSIGNMENT, no penalty")
        for lab, fx, dof in (("alpha, scatter, orphans", {3: 0., 4: .823, 5: 1.}, 6), ("the same with gas and sigma_8 free", {5: 1.}, 4), ("alpha, scatter, orphans, with gas at half Simba's", {3: .5, 4: .823, 5: 1.}, 6), ("alpha, scatter, orphans, with Simba's gas", {3: 1., 4: .823, 5: 1.}, 6)):
            r = main_fit(fix=fx, pen=NOP); P_(f"  {lab}: " + "; ".join(f"{q[0]}+{q[1]} {q[3]:.1f} for {dof} ({chi2.sf(q[3], dof):.2g})" for q in r) + f" -> {(lambda p: 'ONE FITS' if p >= .05 else 'NONE FITS' if p < .01 else 'CANNOT TELL')(chi2.sf(r[0][3], dof))}"); P_("      " + show(r[0][-1], r[0][6]))
    if mode == "simba":
        P_("Simba over UM, by class; and does it fit all three? (chi-square for 9, box noise from 27 rooms added)"); Zl = np.load(os.path.join(OUT, "simba_light.npz"))
        for lab in "NS":
            z = load("simba" + lab)
            for n, nm in (("kids", "desi"), ("kids", "fresh"), ("new", "desi"), ("new", "fresh")):
                M = Model(nm, n); u = load("um"); red = lambda y: (y.reshape(3, 3) * M.wp).sum(0); lj = np.log(Zl[lab + n]); dP = 2 * red(z[f"{nm}_Y"][0] - u[f"{nm}_Y"][0]); jP = np.array([2 * red(j - u[f"{nm}_Y"][0]) for j in z[f"{nm}_JK"][0]]); dN = np.log(z[f"{nm}_N"] / u[f"{nm}_N"]).reshape(3, 3).mean(0); jN = np.log(np.maximum(z[f"{nm}_NJ"], 1e-3) / u[f"{nm}_N"]).reshape(27, 3, 3).mean(1); J = np.c_[lj[1:], jP, jN]; D = J - J.mean(0); Cb = 26 / 27 * D.T @ D; e = np.sqrt(np.diag(Cb)); L0 = np.exp(lj[0]); r = np.r_[(M.a - L0) / L0, M.P0 - dP, M.N0 - dN]; C = np.zeros((9, 9)); Ci = [np.linalg.inv(M.C[k]) for k in ("light", "speed", "number")]; C[:3, :3] = Ci[0] / np.outer(L0, L0); C[3:6, 3:6], C[6:, 6:] = Ci[1], Ci[2]; x = float(r @ np.linalg.solve(C + Cb, r)); x_ = float(r @ np.linalg.solve(C + np.diag(np.diag(Cb)), r)); p = chi2.sf(x, 9); ng = sum((e[:3] < .15) & (e[3:6] < .25) & (e[6:] < .25))
                P_(f"reading {lab}, {n}+{nm}: light {f_(L0)} (+- {f_(e[:3])}), pull {f_(np.exp(dP))} (+- {f_(e[3:6])}), numbers {f_(np.exp(dN))} (+- {f_(e[6:])}) | sky over Simba: light {f_(M.a / L0)}, pull {f_(np.exp(M.P0 - dP))}, numbers {f_(np.exp(M.N0 - dN))} | chi-square {x:.1f} for 9, chance {p:.2g} (box noise taken apart {x_:.1f}; UM {x0(M):.1f}): {'NO POWER' if ng < 2 else 'SIMBA FITS ALL THREE' if p >= .05 else 'DOES NOT' if p < .01 else 'CANNOT TELL'}")
    if mode in ("checks", "fit", "moves", "simba", "scatter"): open(os.path.join(HERE, f"wfi15_{mode}.out"), "w").write("\n".join(LOG) + "\n")
