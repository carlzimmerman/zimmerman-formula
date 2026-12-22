"""SYN15 step 2: (a) full nonlinear field with a finite outside pull against the linear answer (criteria, control 4); (b) the QUMOND form with SYN12's operators and an outside field as strong as the discs' own. python3 -B syn15_check.py -> check.npz, .out"""
from syn15_ring import *
O = open(os.path.join(HERE, "syn15_check.out"), "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
class Full(Mesh):
    """both halves; every weight halved"""
    def __init__(s, **k):
        Mesh.__init__(s, **k); up = s.t; keep = np.concatenate([up[::-1], (math.pi - up)[1:]]); s.t, s.nt, s.N = keep, len(keep), s.nr * len(keep); i, j = np.meshgrid(np.arange(s.nr - 1), np.arange(s.nt - 1), indexing="ij"); n = lambda a, b: (a * s.nt + b).ravel(); s.T = np.stack([n(i, j), n(i + 1, j), n(i, j + 1), n(i + 1, j + 1)])
        ds = np.diff(s.s)[i].ravel(); dt = np.diff(s.t)[j].ravel(); g = 0.5 - 0.5 / math.sqrt(3); s.Q = []
        for u in (g, 1 - g):
            for v in (g, 1 - g): S, th = s.s[i].ravel() + u * ds, s.t[j].ravel() + v * dt; r = np.exp(S); e = np.ones_like(ds); s.Q.append(dict(sh=np.array([(1 - u) * (1 - v), u * (1 - v), (1 - u) * v, u * v]), gr=np.array([-(1 - v) * e, (1 - v) * e, -v * e, v * e]) / ds / r, gt=np.array([-(1 - u) * e, -u * e, (1 - u) * e, u * e]) / dt / r, w=2 * math.pi * r ** 3 * np.sin(th) * ds * dt / 4, R=r * np.sin(th), z=r * np.cos(th), r=r, c=np.cos(th), s=np.sin(th)))
        nid = np.arange(s.N).reshape(s.nr, s.nt); s.outer, s.plane = nid[-1], np.array([], int); s.rn = np.exp(s.s)[:, None] * np.ones(s.nt); s.zn = s.rn * np.cos(s.t); s.Rn = s.rn * np.sin(s.t)
def nonlinear(M, q, h, ge):
    rho, dz = disc(h); b = -4 * math.pi * q * M.load(lambda p: rho(p["R"], p["z"])); mu, L = ge / (1 + ge), 1 / (1 + ge); re = math.sqrt(q) / ge
    far = -ge * M.zn - q / (mu * M.rn * np.sqrt(1 + L * np.sin(M.t) ** 2)); near = -ge * M.zn + math.sqrt(q) * np.log(np.minimum(M.rn / re, 1)); v = near.ravel().copy(); v[M.outer] = far[-1]
    en = lambda f: sum((p["w"] * (lambda g: g * g / 2 - g + np.log1p(g))(np.sqrt(sum(c * c for c in M.grad(f, p))))).sum() for p in M.Q) - b @ f; e0 = en(v)
    for it in range(80):
        K = M.mat(coeff(M, v, True, False)); d = solve(M.mat(coeff(M, v, True, True)), b - K @ v, M.outer, 0.0); t = 1.0
        while (e1 := en(v + t * d)) > e0 + 1e-13 * abs(e0) and t > 1e-5: t /= 2
        v = v + t * d; e0 = e1
        if np.abs(d).max() * t < 1e-9 * np.ptp(v): break
    E = np.array([M.load(lambda p, j=j: basis(p["R"])[j] * dz(p["R"], p["z"])) @ v for j in range(NB)]); mt = sum((p["w"] * rho(p["R"], p["z"])).sum() for p in M.Q); return E / mt, it
if __name__ == "__main__":
    MF, MH = Full(nr=260, nt=150, r1=2e4), Mesh()
    for q, ge in ((3.0, 0.02), (0.5, 0.02), (0.5, 0.005)):
        d = rings(MH, q); E, it = nonlinear(MF, q, 0.2, ge); tot = E.sum() / ge; sp = np.ptp(d["E"] / d["m"]); df = np.abs((E / E.sum() - d["E"]) / d["m"])[:-1].max(); d2 = dict(d, E=E / E.sum()); (ck if ge * 1 == 0.02 and q == 3.0 else lambda ok, m: P("     " + m))(df < 0.05 * sp and abs(tot - 1) < 0.03, f"q {q}, outside pull {ge} a0, all orders ({it} steps): mean push over the outside pull {tot:.4f}; ring push against the linear one, largest difference {df:.4f}, that is {100*df/sp:.1f} per cent of its spread {sp:.3f}; B {B_of(d2):+.5f} against {B_of(d):+.5f}")
    # QUMOND form
    QQ, EE = np.geomspace(0.05, 40, 7), np.array([1e-6, 1e-5, 1e-4, 1e-3]); W = lambda y: math.sqrt(0.25 + 1 / y) - 0.5; BQ = np.zeros((7, 4)); m0 = {q: np.array([(sd.fields(0 * sd.R, q, 0.0, False)[0] * b * sd.dV).sum() for b in sd.BR]) for q in QQ}
    for i, q in enumerate(QQ):
        S = None
        for k, e in enumerate(EE):
            if S is None: SN, SL, E = sd.system(q, e); S = SN + SL
            else: E = (sd.pushes(0 * sd.R, q, e)[1] - sd.pushes(0 * sd.R, q, -e)[1]) / 2
            BQ[i, k] = B_of(dict(S=S, E=E / E.sum(), m=m0[q] / m0[q].sum()))
        P(f"QUMOND form, q {q:7.3f}: B per outside pull [a0] at Newton's outside field 1e-6, 1e-5, 1e-4, 1e-3 a0 (law's pull {[round(W(e)*e,5) for e in EE]}): {BQ[i].round(5)}")
    np.savez(os.path.join(HERE, "check.npz"), QQ=QQ, EE=EE, BQ=BQ, GE=np.array([W(e) * e for e in EE])); P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)
