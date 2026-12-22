"""SYN15 step 1: rings of a bare exponential disc in the AQUAL-type law, div[mu(|g|) grad phi] = 4 pi q rho, mu = x/(1+x). python3 -B syn15_ring.py -> ring.npz, syn15_ring.out. Reads no measured warp.
Units R_d, a0; q = G M_b/(a0 R_d^2). Upper half space, bilinear elements on (ln r, theta), theta crowded at the plane. Full field of the flat disc by Newton steps; small outside pull and lifted rings are linear answers about it.
Forces: ring i feels -Int rho b_i d_z phi; lifting ring j moves rho by -b_j d_z rho. Every ring must fall like the whole disc: S z = (E - m) g_out, E = push on the rings (sum 1: the mean push is the outside pull), m = ring masses. w1 = WV . z with SYN14's projection and filter."""
import os, sys, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as ss
from scipy.sparse.linalg import splu
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path[:0] = [os.path.join(UP, "SYN14_real_discs"), os.path.join(UP, "SYN12_unequal_fall_warps")]
import syn12_disc as sd
NB, basis, NOD = sd.NB, sd.basis, sd.NOD
LX = 3 * 0.941; xx = np.linspace(-LX, LX, 201); yy = np.linspace(-14, 14, 1401); RXY = np.sqrt(xx[:, None] ** 2 + yy ** 2); wl = np.exp(-RXY); Ix = wl.sum(1); wl /= Ix[:, None]
w_ = np.sqrt(Ix / Ix.max()); X_ = np.stack([np.ones_like(xx), xx, np.sqrt(np.abs(xx))], 1) * w_[:, None]; WV = 0.5 * LX ** -0.5 / 3.75 * ((np.linalg.pinv(X_)[2] * w_) @ np.einsum("jxy,xy->xj", sd.basis(RXY), wl))        # as syn14_bend.py
class Mesh:
    def __init__(s, nr=260, nt=150, r0=0.01, r1=3e3, t0=6e-4):
        s.s = np.linspace(math.log(r0), math.log(r1), nr); lo, hi = 1e-3, 20.0
        for _ in range(80): a = 0.5 * (lo + hi); lo, hi = (a, hi) if math.pi / 2 * math.sinh(a / (nt - 1)) / math.sinh(a) > t0 else (lo, a)              # first step off the plane = t0
        s.t = math.pi / 2 - math.pi / 2 * np.sinh(a * np.linspace(0, 1, nt)) / math.sinh(a); s.nr, s.nt, s.N = nr, nt, nr * nt                                                  # t[0] = plane, t[-1] = axis
        i, j = np.meshgrid(np.arange(nr - 1), np.arange(nt - 1), indexing="ij"); n = lambda a, b: (a * nt + b).ravel(); s.T = np.stack([n(i, j), n(i + 1, j), n(i, j + 1), n(i + 1, j + 1)])
        ds = np.diff(s.s)[i].ravel(); dt = np.diff(s.t)[j].ravel(); g = 0.5 - 0.5 / math.sqrt(3); s.Q = []
        for u in (g, 1 - g):
            for v in (g, 1 - g):
                S, th = s.s[i].ravel() + u * ds, s.t[j].ravel() + v * dt; r = np.exp(S); sh = np.array([(1 - u) * (1 - v), u * (1 - v), (1 - u) * v, u * v]); e = np.ones_like(ds)
                gr = np.array([-(1 - v) * e, (1 - v) * e, -v * e, v * e]) / ds / r; gt = np.array([-(1 - u) * e, -u * e, (1 - u) * e, u * e]) / dt / r
                s.Q.append(dict(sh=sh, gr=gr, gt=gt, w=2 * 2 * math.pi * r ** 3 * np.sin(th) * ds * np.abs(dt) / 4, R=r * np.sin(th), z=r * np.cos(th), r=r, c=np.cos(th), s=np.sin(th)))                                              # factor 2: both halves
        nid = np.arange(s.N).reshape(nr, nt); s.outer, s.plane = nid[-1], nid[:, 0]; s.rn = np.exp(s.s)[:, None] * np.ones(nt); s.zn = s.rn * np.cos(s.t); s.Rn = s.rn * np.sin(s.t)
    def grad(s, f, q): F = f[s.T]; return (q["gr"] * F).sum(0), (q["gt"] * F).sum(0)
    def mat(s, A):
        """A(q) -> (Arr, Art, Att) at a Gauss point"""
        I, J, V = [], [], []
        for q in s.Q:
            a, b, c = A(q)
            for m in range(4):
                for n in range(4): I.append(s.T[m]); J.append(s.T[n]); V.append(q["w"] * (a * q["gr"][m] * q["gr"][n] + b * (q["gr"][m] * q["gt"][n] + q["gt"][m] * q["gr"][n]) + c * q["gt"][m] * q["gt"][n]))
        return ss.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(s.N, s.N))
    def load(s, f):
        o = np.zeros(s.N)
        for q in s.Q:
            v = q["w"] * f(q)
            for m in range(4): np.add.at(o, s.T[m], v * q["sh"][m])
        return o
def disc(h):
    """unit mass; density and d_z density; height scale h"""
    K = 1 / (2 * math.pi * 2 * h); return (lambda R, z: K * np.exp(-R) / np.cosh(np.clip(z / h, -300, 300)) ** 2), (lambda R, z: -2 / h * np.tanh(z / h) * K * np.exp(-R) / np.cosh(np.clip(z / h, -300, 300)) ** 2)
def ball(): return (lambda R, z: np.exp(-np.sqrt(R * R + z * z)) / (4 * math.pi * np.sqrt(R * R + z * z))), (lambda R, z: (lambda r: -np.exp(-r) * (1 / r + 1 / r ** 2) * z / r / (4 * math.pi))(np.sqrt(R * R + z * z)))           # M(<r) = 1 - (1 + r) exp(-r)
def coeff(M, phi, law, deriv):
    def A(q):
        a, b = M.grad(phi, q); g = np.sqrt(a * a + b * b) + 1e-14
        if not law: o = np.ones_like(g); return o, 0 * g, o
        mu = g / (1 + g)
        if not deriv: return mu, 0 * g, mu
        L = 1 / (1 + g); return mu * (1 + L * a * a / g ** 2), mu * L * a * b / g ** 2, mu * (1 + L * b * b / g ** 2)
    return A
def solve(K, F, fix, val):
    x = np.zeros(K.shape[0]); x[fix] = val; fr = np.ones(len(x), bool); fr[fix] = False; x[fr] = splu(K[fr][:, fr]).solve(F[fr] - K[fr][:, fix] @ x[fix]); return x
def background(M, rho, q, law=True, eout=0.0, tol=1e-10):
    """flat disc alone (eout = 0: even in z, half space). Newton steps with halving"""
    b = -4 * math.pi * q * M.load(lambda p: rho(p["R"], p["z"])); v = math.sqrt(q) * np.log(M.rn / M.rn[-1, 0]).ravel()
    if not law: return solve(M.mat(coeff(M, v, False, False)), b, M.outer, -q / M.rn[-1])
    en = lambda f: sum((p["w"] * (lambda g: g * g / 2 - g + np.log1p(g))(np.sqrt(sum(c * c for c in M.grad(f, p))))).sum() for p in M.Q) - b @ f                          # Int x mu dx = x^2/2 - x + ln(1 + x)
    e0 = en(v)
    for it in range(60):
        K = M.mat(coeff(M, v, True, False)); res = b - K @ v; d = solve(M.mat(coeff(M, v, True, True)), res, M.outer, 0.0); t = 1.0
        while (e1 := en(v + t * d)) > e0 + 1e-12 * abs(e0) and t > 1e-4: t /= 2
        v = v + t * d; e0 = e1
        if np.abs(d).max() * t < tol * max(np.ptp(v), 1): break
    return v
def rings(M, q, h=0.2, law=True, shape=None):
    """m, E (sum 1), S; also mean push before scaling over the pull set at the edge"""
    rho, dz = shape or disc(h); v = background(M, rho, q, law); B = [basis(p["R"]) for p in M.Q]; m = np.array([sum((p["w"] * b[j] * rho(p["R"], p["z"])).sum() for p, b in zip(M.Q, B)) for j in range(NB)]); mt = m.sum(); K = M.mat(coeff(M, v, law, True)); fix = np.unique(np.concatenate([M.outer, M.plane])); fr = np.ones(M.N, bool); fr[fix] = False; lu = splu(K[fr][:, fr])
    ld = [M.load(lambda p, j=j: basis(p["R"])[j] * dz(p["R"], p["z"])) / mt for j in range(NB)]; Lm = np.array(ld)                                                                       # Int v b_j d_z rho
    xe = np.zeros(M.N); xe[fix] = -M.zn.ravel()[fix]; F = -K @ xe; xe[fr] += lu.solve(F[fr]); E = Lm @ xe                                                                             # push = -Int rho b d_z phi = Int phi b d_z rho
    P = np.zeros((M.N, NB)); P[fr] = lu.solve(4 * math.pi * q * Lm.T[fr]); C = np.zeros((NB, NB))
    for p, b in zip(M.Q, B): a, c = M.grad(v, p); fz = a * p["c"] - c * p["s"]; C += np.einsum("ik,jk,k->ij", b, b, p["w"] * dz(p["R"], p["z"]) * fz) / mt
    S = -(C + Lm @ P); return dict(m=m / mt, E=E / E.sum(), S=S, raw=E.sum(), mt=mt, phi=v, xe=xe)
def B_of(d, ret=False):
    S = 0.5 * (d["S"] + d["S"].T); S = S - np.diag(S.sum(1)); z = np.linalg.pinv(S, rcond=1e-9) @ (d["E"] - d["m"]); return (float(WV @ z), z) if ret else float(WV @ z)
def prof(M, d, Rs, h):
    """push at single radii: thickness average of -d_z phi over the mean"""
    from scipy.interpolate import RegularGridInterpolator as RG
    f = RG((M.s, np.cos(M.t)), d["xe"].reshape(M.nr, M.nt), bounds_error=False, fill_value=None); o = []
    for R in Rs: z = np.linspace(1e-4, 3 * h, 200); w = 1 / np.cosh(z / h) ** 2; r = np.sqrt(R * R + z * z); p = f(np.stack([np.log(np.maximum(r, 0.011)), z / r], 1)); g = -np.gradient(p, z); o.append((g * w)[2:-2].sum() / w[2:-2].sum() / d["raw"])
    return np.array(o)
def round_1d(q, rs, rmax=3e3):
    g = lambda r: (lambda y: .5 * (y + np.sqrt(y * y + 4 * y)))(q * (1 - (1 + r) * np.exp(-r) if r > 1e-3 else r * r / 2) / r ** 2); mu = lambda r: g(r) / (1 + g(r)); er = lambda r: mu(r) * (1 + 1 / (1 + g(r))); r0 = 1e-4
    f = lambda s, Y: (lambda r: [Y[1] / (r * er(r)), r * 2 * mu(r) * Y[0]])(math.exp(s)); return solve_ivp(f, (math.log(r0), math.log(rmax)), [r0, r0 * r0 * er(r0)], t_eval=np.log(rs), rtol=1e-9, atol=1e-16).y[0]
if __name__ == "__main__":
    O = open(os.path.join(HERE, "syn15_ring.out"), "w"); BAD = 0
    def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
    def ck(ok, m):
        global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
    import time; t0 = time.time(); M = Mesh(); P(f"mesh {M.nr} x {M.nt}, r {math.exp(M.s[0]):.3g} to {math.exp(M.s[-1]):.3g}, first step off the plane {math.pi/2-M.t[1]:.1e} rad")
    # 1 round mass
    d = rings(M, 3.0, shape=ball()); rs = np.array([0.1, 0.3, 1, 3, 10, 30]); F = round_1d(3.0, rs); x = d["xe"].reshape(M.nr, M.nt)[:, -1]; mine = np.interp(np.log(rs), M.s, -x) / rs; one = F / rs; ck(np.abs((mine / mine[2]) / (one / one[2]) - 1).max() < 0.02, f"round mass, q 3: pull on the axis at r 0.1 to 30 over that at 1: {(mine/mine[2]).round(3)}; one-dimensional {(one/one[2]).round(3)}")
    # 2 Newton
    d = rings(M, 3.0, law=False); SN, SL, E12 = sd.system(3.0, 1e-4); u = np.array([(x / 3) ** 2 for x in NOD]); rat = (u @ d["S"] @ u) / (u @ SN @ u); ck(abs(rat - 1) < 0.05 and np.abs(d["E"] - d["m"]).max() / d["m"].max() < 0.01, f"Newton: stiffness of a bowl over SYN12's {rat:.3f}; push minus mass, largest {np.abs(d['E']-d['m']).max()/d['m'].max():.1e} of the largest ring; mass on the grid {d['mt']:.4f}; B {B_of(d):.1e}")
    # table
    QG = np.geomspace(0.05, 40, 13); HS = (0.1, 0.2, 0.3); TB = {}; Rs = (0.01, 1, 2, 3, 5, 8)
    for h in HS:
        for q in QG:
            d = rings(M, q, h); b, z = B_of(d, True); sc = np.abs(d["S"]).max(); sym = np.abs(d["S"] - d["S"].T).max() / sc; rig = np.abs(d["S"].sum(1)).max() / sc; TB[h, q] = np.concatenate([[b, d["raw"]], d["m"], d["E"], d["S"].ravel()]); ok = sym < 0.05 and rig < 0.03; BAD += not ok; z = z - z[0]
            P(f"{'PASS' if ok else 'FAIL'} h {h} q {q:7.3f}: B = w1 per outside pull [a0] {b:+.5f}; push at 0, 1, 2, 3, 5, 8 R_d over the mean {prof(M,d,Rs,h).round(3)}; height at 1, 2, 3, 5 R_d less the centre, R_d per a0: {z[[2,4,6,9]].round(3)}; asymmetry {sym:.0e}, rigid shift {rig:.0e}, mass {d['mt']:.4f} [{time.time()-t0:.0f} s]")
    # 5 finer, farther
    for nm, M2 in (("finer grid", Mesh(390, 225, t0=3e-4)), ("edge ten times farther", Mesh(300, 150, r1=3e4))):
        for q in (0.3, 3.0, 20.0): a, b = B_of(rings(M, q)), B_of(rings(M2, q)); ck(abs(b / a - 1) < 0.05, f"{nm}, q {q}: B {b:+.5f} against {a:+.5f}")
    np.savez(os.path.join(HERE, "ring.npz"), QG=QG, HS=np.array(HS), **{f"{h}": np.array([TB[h, q] for q in QG]) for h in HS}); P(f"[{time.time()-t0:.0f} s]"); P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)
