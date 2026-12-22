"""BLW3 member S: Gaussian windows exp(-s^2/2R^2). H solved again so that one point mass gives the law; then the Sun, a neighbour, the outer clusters. python3 -B blw3_smooth.py -> blw3_smooth.out
W_M = G M/(pi^2 R^5) H(u), u = G M/(a0 R^2), M = Int rho w. Newton: Int dR R^-2 exp(-d^2/4R^2) = sqrt(pi)/d fixes the constant."""
from blw3_lib import *
import json, io, contextlib
from scipy.special import ive, spherical_in
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); O = open(HERE + "/blw3_smooth.out", "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
def br(r, s):
    """Int over the directions of a window's centre (distance s, both in units of R) of exp(-|r - z|^2/2)(r - z_r), over 2 pi"""
    a = r * s; e = np.exp(-.5 * (r - s) ** 2); q = -np.expm1(-2 * a); sh = np.where(a > 1e-3, q / np.maximum(a, 1e-300) / 2, np.exp(-a) * (1 + a * a / 6)); dc = np.where(a > 1e-2, ((1 + np.exp(-2 * a)) / 2 - sh) / np.maximum(a, 1e-300), np.exp(-a) * a / 3); return e * 2 * (r * sh - s * dc)
ld = np.linspace(math.log(1e-4), math.log(1e4), 700); dd = np.exp(ld)[:, None]; tz, wz = np.polynomial.legendre.leggauss(160); ze = 5.5 * (tz + 1); wze = 5.5 * wz
def resp(f, y):                                                 # pull over Newton's at y for a chosen H = f(u)
    s = ze[None] + 0 * dd; return np.trapz((dd[:, 0] ** 2) * (2 / np.pi * s * s * np.exp(-.5 * s * s) * f(np.maximum(y * dd ** 2 * np.exp(-.5 * s * s), 1e-300)) * br(dd, s) * wze).sum(1), ld)
one = resp(lambda u: np.ones_like(u), 1.); ck(abs(one - 1) < 2e-3, f"H = 1 gives Newton: {one:.5f}")
ly = np.linspace(-9, 9, 145); base = lambda u: 1 / np.sqrt(1 + u); R0 = np.array([resp(base, 10. ** v) for v in np.linspace(-16, 16, 257)]); gy = np.linspace(-16, 16, 257)
sj = np.linspace(-6, 4, 21); A_ = np.stack([np.interp(ly - s, gy, R0) for s in sj], 1); nu = law(10 ** ly) / 10 ** ly; w = 1 / nu; tgt = nu - 1; lam = 1e-5; c, *_ = np.linalg.lstsq(np.vstack([A_ * w[:, None], lam * np.eye(len(sj))]), np.append(tgt * w, np.zeros(len(sj))), rcond=None)
Hs = lambda u: 1 + (c / np.sqrt(1 + np.maximum(u, 1e-300)[..., None] / 10 ** sj)).sum(-1)
# deep limit is carried by a separate power: basis saturates below u = 1e-6, so keep the fit in range
sj2 = np.linspace(-14, 4, 37); A2 = np.stack([np.interp(ly - s, gy, R0) for s in sj2], 1) * 10 ** (-sj2 / 2); c2, *_ = np.linalg.lstsq(np.vstack([A2 * w[:, None], lam * np.eye(len(sj2))]), np.append(tgt * w, np.zeros(len(sj2))), rcond=None); Hs = lambda u: 1 + (c2 * 10 ** (-sj2 / 2) / np.sqrt(1 + np.asarray(u)[..., None] / 10 ** sj2)).sum(-1)
lu = np.linspace(-13, 13, 1200); HT = Hs(10 ** lu); Hf = lambda u: np.interp(np.log10(np.maximum(u, 1e-13)), lu, HT); err = max(abs(resp(Hf, v) / (law(v) / v) - 1) for v in (1e-7, 1e-5, 1e-3, .1, 1, 10, 1e3)); ck(err < .01, f"one point mass gives the law: worst {err:.1e}; deep H sqrt(u) = {np.interp(-6, lu, HT)*1e-3:.4f}; d(uH)/du > 0 everywhere: {bool((np.diff(10**lu*HT) > 0).all())}")
for f, a0 in FOOT.items():
    P(f"\n==== {f} ====")
    # Sun
    L, d, GM = 24 * PC, 1.523679 * AU, G * MS; lr = np.linspace(math.log(L), math.log(1e5 * L), 600); R = np.exp(lr)[:, None]; I = GM / np.pi ** 2 * R[:, 0] ** -3 * (2 * np.pi * ze ** 2 * np.exp(-.5 * ze ** 2) * (Hf(GM / (a0 * R ** 2) * np.exp(-.5 * ze ** 2)) - 1) * np.exp(-.5 * ze ** 2) * 2 * d / R * (1 - ze ** 2 / 3) * wze).sum(1); v = np.trapz(I * R[:, 0], lr); P(f"   SUN alone, windows of width above 24 pc only: extra pull at Mars {v:.1e} m/s^2 against 3.72e-14; sharp balls left {.75*math.sqrt(GM*a0)/L:.1e}. PASSES by {3.72e-14/abs(v):.0e}")
    # neighbour
    tc, wc = np.polynomial.legendre.leggauss(6); D = 1.
    def loose(dn, y1, mu):
        """own mass y1 = G m/(a0 D^2), neighbour mu m at D on the axis: change of the mean own pull over the pull alone"""
        tot = 0.; al = 0.; lR = np.linspace(math.log(dn / 8), math.log(300), 80); h = lR[1] - lR[0]
        for l in lR:
            R = math.exp(l); r1 = np.linspace(-6.5, 6.5, 71)                    # windows centred within 6.5 R of the system
            zz = r1 * R; pp = (np.arange(36) + .5) / 36 * 6.5 * R; Z, Pp = np.meshgrid(zz, pp, indexing="ij"); dV = (r1[1] - r1[0]) * R * 6.5 * R / 36 * 2 * np.pi * Pp; w1 = np.exp(-(Z ** 2 + Pp ** 2) / 2 / R ** 2); w2 = mu * np.exp(-((Z - D) ** 2 + Pp ** 2) / 2 / R ** 2); F = lambda M: M * (Hf(y1 * M / R ** 2) - 1); X = F(w1 + w2) - F(w1) - F(w2); Y = F(w1)
            for c, wt in zip(tc, wc):
                x, p = dn * c, dn * math.sqrt(1 - c * c); b = p * Pp / R ** 2; e = np.exp(-((x - Z) ** 2 + (p - Pp) ** 2) / 2 / R ** 2); rad = c * (x - Z) * ive(0, b) + (p / dn) * (p * ive(0, b) - Pp * ive(1, b)); k = y1 / np.pi ** 2 * R ** -7 * e * rad * dV * R * h * wt / 2; tot += (k * X).sum(); al += (k * Y).sum()
        return tot / (al + y1 / dn ** 2), al
    y1 = G * 1e9 * MS / (200 * KPC) ** 2 / a0; chk = (loose(.1, y1, 1.)[1] + y1 / .01) / law(y1 / .01); ck(abs(chk - 1) < .03, f"the same grid gives the law for the system alone: {chk:.4f}")
    v = [loose(x, y1, 100.)[0] for x in (.0125, .025, .05, .1, .2)]; P("   NEIGHBOUR of 100 times the mass (as in blw3_a.out), d/D 0.0125, 0.025, 0.05, 0.1, 0.2: " + " ".join(f"{q:+.5f}" for q in v) + f"; slope {math.log(abs(v[3]/v[1]))/math.log(4):.2f}"); v2 = [loose(.05, y1, m)[0] for m in (.1, 1, 10, 1e3)]; P("      at d/D 0.05 for 0.1, 1, 10, 1000 times the mass: " + " ".join(f"{q:+.5f}" for q in v2))
    # disc: neighbour's push at the rim over the centre (the disc's own mass as a point: fine for windows of the neighbour's distance)
    def push(ro, D, y, mu):
        t = 0.; lR = np.linspace(math.log(D / 8), math.log(300 * D), 90); h = lR[1] - lR[0]
        for l in lR:
            R = math.exp(l); r1 = np.linspace(-6.5, 6.5, 71) + D / 2 / R; pp = (np.arange(36) + .5) / 36 * 6.5; Z, Pp = np.meshgrid(r1 * R, pp * R, indexing="ij"); dV = (r1[1] - r1[0]) * R * 6.5 * R / 36 * 2 * np.pi * Pp; w1 = np.exp(-(Z ** 2 + Pp ** 2) / 2 / R ** 2); w2 = mu * np.exp(-((Z - D) ** 2 + Pp ** 2) / 2 / R ** 2); F = lambda M: M * Hf(y * M / R ** 2); t += (y / np.pi ** 2 * R ** -7 * np.exp(-(Z ** 2 + (ro - Pp) ** 2) / 2 / R ** 2) * Z * ive(0, ro * Pp / R ** 2) * dV * R * h * (F(w1 + w2) - F(w1))).sum()
        return t
    P("   DISC with a neighbour of its own mass, q 1: push at 4 R_d over the centre, neighbour at 20, 60, 300 R_d: " + " ".join(f"{push(4., D_, 1., 1.)/push(1e-3, D_, 1., 1.):.4f}" for D_ in (20., 60., 300.)) + " (sharp balls: 1.16 to 1.19 in blw3_disc.out)")
# clusters
DD = REPO + "/doors_push_2026_10_22/D10_native_Lstar"; sys.path.insert(0, DD); src = open(DD + "/d10_native_lstar.py").read(); sys.argv = ["x"]; a, b, cc, d_ = (src.index(s) for s in ("# ------------------------------------------------------------------ K1 sympy", "# ------------------------------------------------------------------ production", "def prior_of(pk, name):", 'if not MUT:\n    P("\\n--- L*_95')); GG = {"__file__": DD + "/d10_native_lstar.py", "__name__": "d10"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:a], "head", "exec"), GG)
S, GC = GG["S"], GG["GC"]; UPSG = np.geomspace(.1, 8., 15); LG = np.geomspace(2., 500., 24); OLD = json.load(open(DD + "/d10_native_lstar_results.json")); GG.update(UPSG=UPSG, LG=LG, SIGI=np.array(OLD["sigma_int_grid"]), LIK={(k.split("|")[0], float(k.split("|")[1])): np.array(v) for k, v in OLD["lik_tables"].items()}); exec(compile(src[cc:d_], "lik", "exec"), GG); N = [g["name"] for g in GC]
RF = np.geomspace(1e-2, 40, 40); lR = np.linspace(math.log(.02), math.log(2e3), 150); R = np.exp(lR); s = np.concatenate([[0.], np.geomspace(1e-3, 1.2e4, 260)]); rq = np.geomspace(1e-3, 300, 500); rm = 3 * (1 + rq * rq) ** -2.5 * rq ** 3 * math.log(rq[1] / rq[0]); rm /= rm.sum(); MW = np.array([(rm * np.where(rq * s[:, None] / Q ** 2 > 1e-6, (np.exp(-.5 * ((s[:, None] - rq) / Q) ** 2) - np.exp(-.5 * ((s[:, None] + rq) / Q) ** 2)) * Q * Q / np.maximum(2 * rq * s[:, None], 1e-300), np.exp(-.5 * (rq ** 2 + s[:, None] ** 2) / Q ** 2))).sum(1) for Q in R]); ws = np.gradient(s); KK = np.array([[2 / np.pi * s ** 2 * ws * br(r / Q, s / Q) * Q ** -5 for Q in R] for r in RF])      # [r, R, s]; pull = y Int dlnR R ... W_M part
def splum(y, cuts):
    X = MW * (Hf(y * MW / R[:, None] ** 2) - 1); I = y * np.einsum("aRs,Rs->aR", KK, X); h = lR[1] - lR[0]; T = np.concatenate([np.cumsum((.5 * (I[:, 1:] + I[:, :-1]) * h)[:, ::-1], 1)[:, ::-1], np.zeros((len(RF), 1))], 1); gN = y * RF / (1 + RF ** 2) ** 1.5; return np.array([[gN[i] + (T[i, 0] if L <= R[0] else np.interp(math.log(L), lR, T[i])) for L in cuts] for i in range(len(RF))])
N_ = np.einsum("aRs,Rs->a", KK, MW) * (lR[1] - lR[0]) / (RF / (1 + RF ** 2) ** 1.5); k = (RF > .3) & (RF < 10); ck(np.abs(N_[k] - 1).max() < .04, f"Newton for a Plummer sphere through the windows, 0.3 to 10 a: {N_[k].min():.3f} to {N_[k].max():.3f}")
P("\nCLUSTERS with Gaussian windows, extra part from widths above L only (width = the Gaussian's sigma): least L"); 
for f, a0 in FOOT.items():
    T = {}
    for g in GC:
        r = g["rhl"] * PC; tab = np.full((3, 15, 26), np.nan)
        for iu, U in enumerate(UPSG):
            y = G * U * g["LV"] * MS / (r * r * a0); F = splum(y, [0.] + [L * PC / r for L in LG]); F = np.column_stack([F, y * RF / (1 + RF ** 2) ** 1.5])
            for il in range(26): s2, v, wo = S.jeans(RF, F[:, il], [g["Rbin"]]); tab[:, iu, il] = [s2[0], v, wo]
        T[f, "E_mid", g["name"]] = np.sqrt(tab) * math.sqrt(a0 * r) / 1e3
    GG["SIGT"] = T; L_ = lambda pk, names: GG["L95"](GG["chi2_curve"](f, "E_mid", pk, .3, 0, names)); l, dd_ = L_("P1", GG["PRIMARY"]); pr = [L_(p, GG["PRIMARY"])[0] for p in ("P1", "P2", "P3")]
    P(f"   {f:9s}: least L {l:.2f} pc; priors {min(pr):.1f} to {max(pr):.1f}; without Pal 14 {L_('P1', ['Pal 4', 'NGC 2419'])[0]:.2f}; chi2 at 24 pc {np.interp(math.log(24), np.log(LG), dd_[1:-1]):.2f}; spread at M/L {UPSG[9]:.2f}, no cut / 24 pc / Newton: " + "; ".join(f"{n} " + " / ".join(f"{v:.2f}" for v in (T[f, 'E_mid', n][0, 9, 0], np.interp(math.log(24), np.log(LG), T[f, 'E_mid', n][0, 9, 1:-1]), T[f, 'E_mid', n][0, 9, 25])) for n in N)); P(f"   WORD {f}: {'NO CHANGE' if l <= 24 else 'L* MUST MOVE' if l <= 90 else 'G6 LOST'}")
# dwarfs: the medium in the windows
import csv
X1 = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))); CO = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/S1_v3_hosted_small/s1_coma_per_galaxy.csv"))); r12 = 4 / 3; K1 = np.array([2 / np.pi * s ** 2 * ws * br(r12 / Q, s / Q) * Q ** -5 for Q in R]); h_ = lR[1] - lR[0]; gas = {"MW": lambda D: .0135 * D ** -1.5, "M31": lambda D: .0135 * D ** -1.5, "Coma": lambda D: 3.4e-3 * (1 + (D / 276) ** 2) ** -1.065}
def one_r(y, Mu, L):
    X = MW + Mu[:, None]; Q0 = Mu[:, None] * (Hf(y * Mu[:, None] / R[:, None] ** 2) - 1); I = y * (K1 * (X * (Hf(y * X / R[:, None] ** 2) - 1) - Q0)).sum(1); return y * r12 / (1 + r12 ** 2) ** 1.5 + np.trapz(I * (R >= L), lR)
P("\nDWARFS with Gaussian windows: median change of the forecast pull (log10; plus = lower forecast): alone, no cut | what the gas around adds | alone with widths above 24 pc")
for f, a0 in FOOT.items():
    B = {}
    for r in [r for r in X1 if r["footing"] == f and r["host"] in gas] + [dict(r, cls="Coma UDGs", host="Coma", rh_pc=1e3 * float(r["Re_kpc"]), d_host_kpc=r["d_mean_kpc"]) for r in CO if r["footing"] == f]:
        y, a_ = float(r["y_plummer"]), float(r["rh_pc"]) * PC; Mu = (2 * np.pi) ** 1.5 * R ** 3 * gas[r["host"]](float(r["d_host_kpc"])) * 1e6 * 1.17 * 1.67262e-27 * a_ ** 3 / (y * a0 * a_ ** 2 / G); gl = float(law(y * r12 / (1 + r12 ** 2) ** 1.5)); v = [math.log10(gl / one_r(y, m_, l_)) for m_, l_ in ((0 * Mu, 0), (Mu, 0), (0 * Mu, 24 * PC / a_))]; B.setdefault(r["cls"], []).append((v[0], v[1] - v[0], v[2]))
    P(f"   {f}: " + "; ".join(f"{c_} " + " | ".join(f"{q:+.3f}" for q in np.median(np.array(v), 0)) for c_, v in B.items() if c_ in ("MW ultra-faint", "bright M31", "MW classical", "Coma UDGs")))
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
