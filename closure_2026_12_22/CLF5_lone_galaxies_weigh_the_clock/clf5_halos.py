"""CLF5 step 2: the halo tables and control 1 (section 7). No data. python3 -B clf5_halos.py -> halos.npz (outside git), clf5_halos.out"""
from clf5_lib import *; from multiprocessing import Pool
sys.path.insert(0, os.path.join(UP, "CLF2_how_stiff_is_the_clock")); import clf2_ceiling as C2; from scipy.optimize import brentq
L = []; BAD = 0
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def term(m):
    """edge (units 1/mu) and charge over ordinary matter of CLF3's largest halo"""
    h = C3.halo(m, TH, FAM); return (h[0], 1 / h[1]) if h[0] > 0 else (0., 0.)
def big(j):
    global FAM
    if j[0] == "T": return table(j[1])
    FAM = C3.family(TH); return [term(m) for m in j[1]]
def pullat(ft, M, R):
    """pull over the law's at R when the edge is at R, as a function of mu: from the table"""
    r = rM(M, ft); z = R / r; g = []
    for k, m in enumerate(MG): lr = np.log(Rt[k]); X = np.exp(np.interp(math.log(z), lr, np.log(XG))); g.append((1 + X) / z ** 2 / law(1 / z ** 2) - 1)
    return lambda mu: np.interp(math.log(mu / 1e3 * r), np.log(MG), g)
if __name__ == "__main__":
    MT = np.geomspace(1e-4, 20, 160); R0, G0, _ = table(0)
    with Pool(4) as p: Z = p.map(big, [("T", m) for m in MG] + [("E", MT)], chunksize=1)
    Rt = np.array([z[0] for z in Z[:-1]]); Gt = np.array([z[1] for z in Z[:-1]]); dX = max(np.abs(z[2]).max() for z in Z[:-1]); Te = np.array(Z[-1]); np.savez(OUTD + "/halos.npz", R=Rt, G=Gt, R0=R0, G0=G0, MT=MT, TR=Te[:, 0], TX=Te[:, 1]); P(f"table: {len(MG)} values of m from {MG[0]:g} to {MG[-1]:g}, {len(XG)} shares from {XG[0]:g} to {XG[-1]:g}; exactly one halo everywhere; share met to {dX:.1e}")
    # control 1
    x = np.geomspace(.3, 100, 40); g = np.array([law(1 / v ** 2) for v in x]); ck(np.abs(ell0(x) / x ** 2 / g - 1).max() < 1e-3, f"ONE(0): pull against the law, largest difference {np.abs(ell0(x)/x**2/g-1).max():.1e}")
    H, E = inside(1e-6, np.geomspace(3, 30, 20), True); q = np.abs(E[:, 400:1200] / ell0(XI[400:1200]) - 1).max(); ck(q < 1e-3, f"the integrator at m = 1e-6 against the law: {q:.1e}")
    for ft in FT:
        for M in (1e10, 1e11): f = pullat(ft, M, C2.R3(M)); mu = brentq(lambda t: f(t) - .1, .2, 12); w = {("canonical", 1e10): 3.52, ("alt", 1e10): 3.35, ("canonical", 1e11): 1.98, ("alt", 1e11): 1.89}[ft, M]; ck(abs(mu / w - 1) < .02, f"{ft} {M:.0e}: pull at R_3 ten per cent above the law at mu {mu:.3f}; CLF2 {w}")
    for M, ft, mu, R in ((1e11, "canonical", 2.6, 300.), (3e11, "alt", 6.3, 200.), (1e11, "canonical", 10., 150.)):
        GM = C2.GMS * M / C2.A0[ft] / C2.KPC ** 2; g = C2.halo(GM, R, mu / 1e3); X = g * R * R / GM - 1; m = mu / 1e3 * rM(M, ft); k = np.log(m / MG[0]) / np.log(MG[1] / MG[0]); i = int(k); e = [np.exp(np.interp(np.log(X), np.log(XG), np.log(Rt[t]))) for t in (i, i + 1)]; e = rM(M, ft) * e[0] ** (1 - k + i) * e[1] ** (k - i); ck(abs(e / R - 1) < .01, f"CLF2's own program, {M:.0e} {ft} mu {mu}: edge {R:.0f} kpc holds share {X:.2f}; the table puts that share at {e:.1f} kpc")
    FAM = C3.family(TH); f = lambda a, b: np.interp(np.log(b), np.log(MT), a)
    for M, ft, mu, w in ((1e10, "canonical", 6.3, 53.1), (1e11, "canonical", 6.3, 80.5), (1e11, "canonical", 10, 60.0), (1e12, "canonical", 16, 62.4), (1e11, "alt", 6.3, 77.8), (1e12, "alt", 10, 85.9)): m = mu / 1e3 * rM(M, ft); e = f(Te[:, 0], m ** 2) / mu * 1e3; X = f(Te[:, 1], m ** 2); x_ = e / rM(M, ft); ck(abs(e / w - 1) < .02 and abs(ell0(x_) - 1 - X) / X < .02, f"TERM {M:.0e} {ft} mu {mu}: edge {e:.1f} kpc (CLF3 {w}), charge {X:.2f}, the law's at that edge {ell0(x_)-1:.2f}")
    q = np.array([.01, .1, .5, .9, .999]); ck(np.abs(project(T, np.ones(len(T)), 10., q) - 1).max() < .01, "projection of a point mass: 1 to " + f"{np.abs(project(T, np.ones(len(T)), 10., q)-1).max():.0e}")
    # an NFW ball through the same projector against the closed form (cut far out), and the closed form against WGH1's grid
    y = np.geomspace(.02, 8, 12); l = np.log(np.geomspace(1e-5, 3e4, 6000)); G = project(l, 1 + nf(np.exp(l)), 2.9e4, y / 2.9e4) - 1; d = np.abs(G / gN(y) - 1).max(); ck(d < .01, f"projection of an NFW halo against the closed form: {d:.1e}"); d = np.abs(gball(y, 2e3) / gN(y) - 1).max(); ck(d < .01, f"ball projector against the closed form: {d:.1e}")
    d = max(abs(project(T, ell0(XI), R0[i], np.array([a]))[0] / b - 1) for i, a, b in [(i, q_, None) for i in ()] or [(20, .5, np.interp(.5, QG, G0[20])), (50, .93, np.interp(.93, QG, G0[50]))]); ck(d < .01, f"table read between its nodes: {d:.1e}")
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "GAP1_flip_in_the_speed_gap")); import gap1_lib as GL; O = One(); rr = np.array([80., 200., 500.]); X = ell0(1000 / rM(1e11, "canonical")) - 1; a = GL.dsig_law(1e11, rr, A0["canonical"]); o, _ = O.get(1e11, "canonical", 0, rr); b = np.array([np.interp(X, XG, o[0, :, k]) for k in range(3)]); ck(np.abs(b / a - 1).max() < .01, f"ONE(0) with the edge at 1000 kpc against GAP1's projection of the law: {np.round(b/a-1, 4).tolist()}")
    sys.path.insert(0, os.path.join(REPO, "fable52_push", "MK1_one_dust_constant")); import mk1_lib as MK
    for m in (1e-3, 1e-2, .1): a = MK.capped_branch([m], 59.49, n_out=500)[0]["xc"]; k = np.log(m / MG[0]) / np.log(MG[1] / MG[0]); i = min(int(k + 1e-9), len(MG) - 2); e = np.exp([np.interp(np.log(59.49), np.log(XG), np.log(Rt[t])) for t in (i, i + 1)]); P(f"     no line: m {m:g}, share 59.49: edge {e[0] ** (1 - k + i) * e[1] ** (k - i):.1f} r_M; MK1, whose outside is Newton's potential, {a:.1f}")
    for ft in FT:
        for mu in (0, 2.3, 3.5, 10.): o = O.get([3e10, 1e11, 3e11], ft, mu, rr)[1]; P(f"edge in kpc, {ft} mu {mu:g}, M_b 3e10, 1e11, 3e11: " + "; ".join(f"X {x:g}: " + ", ".join(f"{np.interp(x, XG, e):.0f}" for e in o) for x in (15, 30, 59.5)))
        P(f"TERM edge in kpc and share, {ft}, M_b 3e10, 1e11, 3e11: " + "; ".join(f"mu {mu:g}: " + ", ".join(f"{f(Te[:, 0], (mu / 1e3 * rM(M, ft)) ** 2) / mu * 1e3:.0f} ({f(Te[:, 1], (mu / 1e3 * rM(M, ft)) ** 2):.1f})" for M in (3e10, 1e11, 3e11)) for mu in MUT))
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + "/clf5_halos.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
