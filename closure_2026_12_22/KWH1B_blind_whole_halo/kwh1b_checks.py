"""KWH1B known answers of the halos and of the rings (PLAN.md section 3: a, b, d, e, f, and choice 1). No data. python3 -B kwh1b_checks.py -> kwh1b_checks.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *; from scipy.integrate import quad; from scipy.optimize import brentq
sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")); import clf5_lib as L5
L = []; BAD = 0
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
R3 = lambda M: 52.7 * (M / 1e10) ** (1 / 3)
P("KWH1B known answers; mu per Mpc, theta 0.8 unless said")
ck(max(abs(C_.thcheck(D_(u)) / C_.thseries(D_(u)) - 1) for u in (1e-2, .02, .1, 1, 30)) < 1e-10, "eta(0, S) integrated piece by piece against its closed form")
# (a) theta 0, the halo ends at R_3
use(0)
def extra(M, ft, mu):
    r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; C, i, e, n, _, _, _ = curve(m, True); k = n > 0; lx = e[k, 0, 0] - .5 * math.log(m); x3 = R3(M) / r; X = np.exp(np.interp(math.log(x3), lx, np.log(e[k, 0, 1]))); return (1 + X) / ell0(x3) - 1
for ft in FT:
    for M in (1e10, 1e11): w = {("canonical", 1e10): 3.52, ("alt", 1e10): 3.35, ("canonical", 1e11): 1.98, ("alt", 1e11): 1.89}[ft, M]; mu = brentq(lambda t: extra(M, ft, t) - .1, w * .8, w * 1.2, xtol=1e-3); ck(abs(mu / w - 1) < .02, f"(a) theta 0, {ft} {M:.0e}: ten per cent extra pull at R_3 for mu {mu:.3f}; CLF2 {w}")
# (b)
use(TH)
for M, ft, mu, w in ((1e10, "canonical", 6.3, 53.1), (1e11, "canonical", 6.3, 80.5), (1e11, "canonical", 10, 60.0), (1e12, "canonical", 16, 62.4), (1e11, "alt", 6.3, 77.8), (1e12, "alt", 10, 85.9)): r = float(rM(M, ft)); xs, _ = largest_core((mu / 1e3 * r) ** 2); ck(abs(xs * r / w - 1) < .02, f"(b) core alone, {M:.0e} {ft} mu {mu:g}: edge {xs*r:.2f} kpc, CLF3 {w}; share {ell0(xs)-1:.2f}")
# (d) finite differences on finished halos, every region; and (f) the end against a direct integration of the outside
hu = np.vectorize(lambda u, S: C_.hu(D_(u), D_(S))); et = np.vectorize(lambda u, S: C_.etaS(D_(u), D_(S)))
def dcheck(TH, SETS):
    use(TH); worst = dict(core=0, gap=0, shell=0, depth=0, sharp=0); least = 9; end = corner = seen = 0; stp = 0
    for M in (3e9, 3e10, 1e11, 3e11, 2e12):
        for ft, mu in SETS:
            r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; S, inf = solve(m, [8., 25., 60., 140.])
            for s in S:
                if s[1] is None: continue
                C_.seth(D_(.25)); _a, b_, _b = scan(m, s[0], s[4], False, XTOP); p, _ = profile(m, s[0], s[4], False, XTOP); C_.seth(D_(1.)); stp = max(stp, abs(b_[0, 0, 1] / s[3] - 1), abs(math.exp(b_[0, 0, 0] - s[2][0]) - 1))
                p = p[p[:, 0] < b_[0, 0, 0]]; least = min(least, np.diff(p[p[:, 5] != 1, 3]).min())
                for k, nm in enumerate(("core", "gap", "shell")):
                    q = p[p[:, 5] == k]
                    if len(q) < 30: continue
                    q = q[np.r_[True, np.diff(q[:, 0]) > 0]]
                    x = np.exp(q[:, 0]); h = hu(q[:, 2], q[:, 1]); e = et(q[:, 2], q[:, 1]); F = x * x * (h if k != 1 else q[:, 2] - h); src = (1 if k != 1 else -1) * x ** 3 * e; j = 2; t = q[2 * j:, 0] - q[:-2 * j, 0]; d = (F[2 * j:] - F[:-2 * j]) / t; av = lambda y: (y[:-4] + 4 * y[1:-3] + 2 * y[2:-2] + 4 * y[3:-1] + y[4:]) / 12; c = av(src); scale = np.abs(F[j:-j]) * 1e-2 + np.abs(c)
                    a = np.array([C_.u1of(D_(v)) for v in q[:, 1]]); side = (q[:, 2] > a) * 2 + (q[:, 2] > a * a / (1 + a)); one = (side[2 * j:] == side[:-2 * j]) & (np.abs(t - np.median(t)) < 1e-6); corner += int((~one).sum()); seen += len(one)      # the term has corners at u1 and ux: a difference across one means nothing
                    dev = np.abs(d - c) / scale; worst[nm] = max(worst[nm], float(dev[one].max())); worst["sharp"] = max(worst["sharp"], float(dev.max())); dS = (q[2 * j:, 1] - q[:-2 * j, 1]) / t; worst["depth"] = max(worst["depth"], float(np.abs(dS / av(-x * q[:, 2]) - 1)[one].max()))
                if s[3] in (S[0][3], S[2][3]):
                    x3, S3, u3 = math.exp(s[2][0]), s[2][4], s[2][5]; g = np.zeros((1, 1)); lo, hi = LA0, LA1
                    def far(a):
                        n = 6000; o = np.zeros((2, 2)); v = o.copy(); nx = ct.c_int(); C_.outside(D_(TH), D_(math.log(30 / x3) / n), n, D_(x3 * .99999), 2, D_(a), D_(a + 1e-9), ct.byref(nx), ptr(o), ptr(v)); return o[0, 0], v[0, 0]
                    f = lambda a: (lambda t: 50. if not np.isfinite(t[0]) else t[0] - math.log(S3))(far(a)); a = brentq(f, LA0, 13.8, xtol=1e-10); end = max(end, abs(math.exp(far(a)[1]) / u3 - 1))
    P(f"     (d) theta {TH:g}, largest over all points but the {corner} of {seen:,} whose difference spans a corner of the term; core, gap, shell, and S' = -u: {worst['core']:.1e} {worst['gap']:.1e} {worst['shell']:.1e} {worst['depth']:.1e}; with those points {worst['sharp']:.1e}")
    ck(max(worst["core"], worst["gap"], worst["shell"], worst["depth"]) < .01, f"(d) theta {TH:g}, the static equation by finite differences: within 1 per cent"); ck(stp < 2e-4, f"(d) theta {TH:g}, steps a quarter as long: share and end of the shell move by {stp:.1e} at most"); ck(least >= -1e-9, f"(d) theta {TH:g}, no negative charge in core or shell: least growth of the mass from step to step {least:.1e}")
    ck(end < 1e-3, f"(f) theta {TH:g}, pull at the end of the shell against a direct integration of the outside from x = 30: {end:.1e}"); C_.setth(D_(TH)); use(TH)
dcheck(TH, (("canonical", 6.3), ("alt", 10.))); dcheck(.5, (("canonical", 3.5), ("alt", 6.3))); use(TH)
# (e)
G = lambda q: 1 - (math.sqrt(1 - q * q) + q * q / 2 / math.sqrt(1 - q * q) if q < 1 else 0); d = 0
for a, b in ((.2, .5), (.8, .999), (.9, 1.1), (.97, 1.4), (1.2, 2)): f = lambda l: G(math.exp(l)); v = quad(f, math.log(a), min(0., math.log(b)), limit=400)[0] if a < 1 else 0; v += max(0., math.log(b)) - max(0., math.log(a)); d = max(d, abs((C_.Ksphere(D_(b)) - C_.Ksphere(D_(a))) - v))
ck(d < 1e-6, f"(e) ring mean of one thin sphere against numerical integration: {d:.1e} of its mass")
M, ft, mu = 1e11, "canonical", 6.3; r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; ed = L5.ED; xs, _ = largest_core(m); X = float(ell0(xs) - 1); o, q, _ = light(M, ft, mu, [X], ed)
fine = lambda f: np.array([np.mean([f(math.sqrt(a * a + (b * b - a * a) * (i + .5) / 400)) for i in range(400)]) for a, b in zip(ed[:-1], ed[1:])]); R = xs * r; g = fine(lambda p: (float(L5.project(L5.T, L5.ell0(L5.XI), xs, np.array([p / R]))[0]) if p < R else 1 + X) * M / math.pi / p ** 2 / 1e6); ck(np.abs(o[0] / g - 1).max() < 2e-3, f"(e) core alone, ring means against CLF5's projector at 400 radii per ring: largest difference {np.abs(o[0]/g-1).max():.1e}")
# a halo with a shell: a second way, density on a fine line of sight, 300 radii per ring
S, _ = solve(m, [40.]); a, dm, pt, xe = cells(m, S[0]); a = a * r; o = ringmean(a, dm, pt, ed); p, _i = profile(m, S[0][0], S[0][4], False, XTOP); p = p[p[:, 0] < S[0][2][0]]; rr = np.exp(p[:, 0]) / math.sqrt(m) * r; keep = np.r_[True, np.diff(rr) > 0]; rr, Ml = rr[keep], p[keep, 3]; dens = np.gradient(Ml, rr) / 4 / math.pi / rr ** 2; Rend = math.exp(S[0][2][0]) / math.sqrt(m) * r; x2 = S[0][1][1] * r; xc = S[0][1][0] * r
rho = lambda s: np.where((s > xc) & (s < x2) | (s > Rend), 0, np.interp(s, rr, dens)); z = np.linspace(0, 1, 3001)
def sig(pp):
    zz = np.concatenate([np.sort(np.unique(np.concatenate([np.linspace(0, math.sqrt(max(b * b - pp * pp, 0)), 1200) for b in (xc, x2, Rend) if b > pp] or [np.array([0., 1.])])))]); mid = .5 * (zz[1:] + zz[:-1]); return 2 * float((rho(np.sqrt(mid ** 2 + pp * pp)) * np.diff(zz)).sum())
pg = np.unique(np.r_[np.geomspace(.02, 60, 900), np.linspace(60, Rend * 1.001, 2600)]); sg = np.array([sig(v) for v in pg]); M2 = np.r_[0, np.cumsum(math.pi * (pg[1:] ** 2 - pg[:-1] ** 2) * .5 * (sg[1:] + sg[:-1]))] + 1 + (ell0(.02 / r) - 1); DS = M2 / math.pi / pg ** 2 - sg; b = fine(lambda v: np.interp(v, pg, DS) if v < pg[-1] else M2[-1] / math.pi / v ** 2); dd = np.abs(o / b - 1); P("     (e) halo with a shell, 1e11, share 40: ring means over a direct line-of-sight integration " + " ".join(f"{v:.4f}" for v in o / b)); ck(np.abs(o - b).max() / np.abs(b).max() < 3e-3 and np.median(dd) < 1e-3, f"(e) halo with a shell: largest difference {np.abs(o-b).max()/np.abs(b).max():.1e} of the largest ring")
# choice 1: does a core that ends before the soft part's edge ever give a larger core at the same share?
top = -9; both = 0
for t_, M, mu in ((TH, 1e10, 6.3), (TH, 1e11, 6.3), (TH, 1e11, 10.), (TH, 5e11, 10.), (TH, 3e12, 10.), (.5, 1e10, 3.5), (.5, 1e11, 6.3), (.5, 1e12, 5.)):
    use(t_)
    r = float(rM(M, "canonical")); m = (mu / 1e3 * r) ** 2; C, i, e, n, fr_, xs, Cs = curve(m); k = n > 0; x0, c0 = e[k, 0, 1], i[k, 0]; s = []; w = np.flatnonzero((i[:, 2] > 0) & (fr_ == 1) & k); both += int((scan(m, C[w], GAP, False, XTOP)[2] > 0).sum()) if len(w) else 0
    for fr in (.98, .9, .7, .5, .3):
        j, f_, nn = scan(m, C, fr, False, XTOP); q = nn > 0; sh = f_[q, 0, 1]; use_ = (sh > x0[0] * 1.05) & (sh < 150); v = (j[q, 0][use_] / np.interp(sh[use_], x0, c0)).max() if use_.any() else -1; s.append(f"{fr}: {v:.3f}" if v > 0 else f"{fr}: none"); top = max(top, v)
    P(f"     choice 1, theta {t_:g}, {M:.0e} canonical mu {mu:g}: largest core that ends early, over the core to the soft edge, same share; by the fraction of the soft part: " + ", ".join(s))
ck(both == 0, f"D2: constants for which both kinds of halo exist, charge at once and a gap: {both}"); ck(top < 1, f"choice 1: the core to the soft part's edge is always the larger one (largest ratio {top:.3f})")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); P(END); open(os.path.join(HERE, "kwh1b_checks.out"), "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
