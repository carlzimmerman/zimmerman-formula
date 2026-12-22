"""CLF1 part D step 1: bend per unit of what an outside pull puts into the field, along the one-number family. python3 -B clf1_ring.py <lam> <h> ; join. Reads no measured warp. Rules FROZEN_CRITERIA.md section 5.
Units R_d, a0; q = G M_b/(a0 R_d^2). Theta = (1 - lam) Phi + lam phi_N, div[m grad Theta] = 4 pi q rho, Phi = phi_N + X with lap X = div[p Y/|Y|], p = g/(1 + g), Y = |grad Theta| = (1 - lam) g + lam g^2/(1 + g).
No division by 1 - lam anywhere: the push is written as the even part plus (1 - lam) eta, div[M grad eta] = div[N z], N = (M - 1)/(1 - lam) in closed form. SYN15's mesh, rings and projection (another lane's file, imported)."""
import os, sys, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); L15 = os.path.join(HERE, *[".."] * 2, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends"); sys.path.insert(0, L15); sys.dont_write_bytecode = True
from syn15_ring import *; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ.get("CLF1_SCRATCH", "."); LAMS = (0.0, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0); QS = np.geomspace(0.05, 40, 7); HSS = (0.1, 0.2, 0.3)
gof = lambda Y, lam: 0.5 * (Y + lam - 1 + np.sqrt((Y + lam - 1) ** 2 + 4 * Y))
def tens(Y, lam):
    """transverse and radial parts of M and of N = (M - 1)/(1 - lam)"""
    g = gof(Y, lam); a, b = 1 / (1 + g), 1 / (1 + g) ** 2; Dt, Dr = 1 - lam * a, 1 - lam * b; return (1 - a) / Dt, (1 - b) / Dr, -a / Dt, -b / Dr
def field(M, f, q): a, b = M.grad(f, q); return a, b, np.sqrt(a * a + b * b) + 1e-12
def tmat(M, f, lam, deriv):
    def A(q):
        a, b, Y = field(M, f, q); mt, mr, _, _ = tens(Y, lam); d = (mr - mt) / Y ** 2 if deriv else 0; return mt + d * a * a, d * a * b, mt + d * b * b
    return M.mat(A)
def vload(M, F):
    """Int grad v . F for F(q) -> (Fr, Ft); trailing axis allowed"""
    q = M.Q[0]; r0 = F(q)[0]; o = np.zeros((M.N,) + r0.shape[1:])
    for q in M.Q:
        a, b = F(q); w = q["w"].reshape((-1,) + (1,) * (a.ndim - 1))
        for m in range(4): np.add.at(o, M.T[m], w * (a * q["gr"][m].reshape(w.shape) + b * q["gt"][m].reshape(w.shape)))
    return o
def newton(M, b, v, lam, fix, nmax=80):
    """div[m grad v] = source; residual-controlled Newton steps"""
    fr = np.ones(M.N, bool); fr[fix] = False; res = lambda u: (b - tmat(M, u, lam, False) @ u)[fr]; r = res(v); n0 = np.linalg.norm(r); nb = np.linalg.norm(b[fr])
    for it in range(nmax):
        d = np.zeros(M.N); K = tmat(M, v, lam, True); d[fr] = splu(K[fr][:, fr]).solve(r); t = 1.0
        while np.linalg.norm(r1 := res(v + t * d)) > n0 * (1 + 1e-12) and n0 > 1e-10 * nb and t > 1e-5: t /= 2
        v = v + t * d; r, n0 = r1, np.linalg.norm(r1)
        if np.abs(d).max() * t < 1e-9 * max(np.ptp(v), 1e-3): break
    return v, it
def start(M, q, lam):
    s = M.s; r = np.exp(s); gN = q * (1 - (1 + r) * np.exp(-r)) / r ** 2; g = gN / 2 + np.sqrt(gN ** 2 / 4 + gN); Y = ((1 - lam) * g + lam * gN) * r; c = np.concatenate([[0], np.cumsum(0.5 * (Y[1:] + Y[:-1]) * np.diff(s))]); return ((c - c[-1])[:, None] * np.ones(M.nt)).ravel()
_L = {}
def poisson(M):
    if "lu" not in _L:
        K = M.mat(lambda q: (np.ones_like(q["r"]), 0 * q["r"], np.ones_like(q["r"]))); fx = np.unique(np.concatenate([M.outer, M.plane])); fo = np.ones(M.N, bool); fo[fx] = False; fe = np.ones(M.N, bool); fe[M.outer] = False; _L.update(lu=splu(K[fo][:, fo]), K=K, fo=fo, fe=fe, le=splu(K[fe][:, fe]))
    return _L
def solve_l(K, lu, fr, F, bc=None):
    x = np.zeros((K.shape[0],) + F.shape[1:]); 
    if bc is not None: x[~fr] = bc[~fr]
    x[fr] = lu.solve((F - K @ x)[fr]); return x
def bend(M, q, lam, h):
    rho, dz = disc(h); Pn = poisson(M); K1, fo, fe = Pn["K"], Pn["fo"], Pn["fe"]; b = -4 * math.pi * q * M.load(lambda p: rho(p["R"], p["z"])); bc = np.full(M.N, -q / M.rn[-1, 0]); pN = solve_l(K1, Pn["le"], fe, b, bc)
    if lam < 1: Th, it = newton(M, b, start(M, q, lam), lam, M.outer)
    else: Th, it = pN, 0
    def F0(p): a, c, Y = field(M, Th, p); g = gof(Y, lam); k = g / (1 + g) / Y; return k * a, k * c
    X = solve_l(K1, Pn["le"], fe, vload(M, F0)); Phi = pN + X
    B = [basis(p["R"]) for p in M.Q]; m = np.array([sum((p["w"] * b_[j] * rho(p["R"], p["z"])).sum() for p, b_ in zip(M.Q, B)) for j in range(NB)]); mt = m.sum(); Lm = np.array([M.load(lambda p, j=j: basis(p["R"])[j] * dz(p["R"], p["z"])) for j in range(NB)]) / mt
    KT = tmat(M, Th, lam, True); lu = splu(KT[fo][:, fo]); T = [(field(M, Th, p), tens(field(M, Th, p)[2], lam)) for p in M.Q]; ix = {id(p): k for k, p in enumerate(M.Q)}
    def Ntimes(p, fr_, ft_): (a, c, Y), (_, _, nt, nr) = T[ix[id(p)]]; e = (-1,) + (1,) * (fr_.ndim - 1); s = ((nr - nt) / Y ** 2).reshape(e) * (a.reshape(e) * fr_ + c.reshape(e) * ft_); return nt.reshape(e) * fr_ + s * a.reshape(e), nt.reshape(e) * ft_ + s * c.reshape(e)
    # outside pull: eta
    r1 = M.rn[-1, 0]; e0 = np.zeros(M.N); 
    if lam == 1: e0[M.outer] = r1 ** 2 * np.cos(M.t) / (8 * math.sqrt(q)); e0[M.plane] = 0
    eta = solve_l(KT, lu, fo, vload(M, lambda p: Ntimes(p, p["c"], -p["s"])), e0); un = np.zeros(M.N); un[M.outer] = -r1 * np.cos(M.t); un[M.plane] = 0; un = solve_l(K1, Pn["lu"], fo, 0 * un, un); Eu = Lm @ un; Ep = Lm @ eta; e = (Ep - Eu / Eu.sum() * Ep.sum()) / (1 + (1 - lam) * Ep.sum())
    # lifted rings
    dN = np.zeros((M.N, NB)); dN[fo] = Pn["lu"].solve(4 * math.pi * q * Lm.T[fo]); G = {id(p): (np.einsum("ne,nej->ej", p["gr"], dN[M.T]), np.einsum("ne,nej->ej", p["gt"], dN[M.T])) for p in M.Q}; ch = solve_l(KT, lu, fo, -vload(M, lambda p: Ntimes(p, *G[id(p)]))); dP = dN + ch; Cc = np.zeros((NB, NB))
    for p, b_ in zip(M.Q, B): a, c = M.grad(Phi, p); fz = a * p["c"] - c * p["s"]; Cc += np.einsum("ik,jk,k->ij", b_, b_, p["w"] * dz(p["R"], p["z"]) * fz) / mt
    S = -(Cc + Lm @ dP); d = dict(S=S, E=e + m / mt, m=m / mt); sc = np.abs(S).max(); return B_of(d), dict(S=S, m=m / mt, e=e, sym=np.abs(S - S.T).max() / sc, rig=np.abs(S.sum(1)).max() / sc, it=it, Phi=Phi, sumE=Ep.sum(), Eu=np.abs(Eu / Eu.sum() - m / mt).max())
MESH = dict(nr=210, nt=150, r1=150.0)
if __name__ == "__main__":
    if sys.argv[1] == "join":
        from scipy.interpolate import CubicSpline
        T = {(l, h): np.load(f"{SC}/ring_{l}_{h}.npz")["b"] for l in LAMS for h in HSS}; L, bad = [], 0; r15, c15 = np.load(L15 + "/ring.npz"), np.load(L15 + "/check.npz")
        for h in HSS: o = np.exp(CubicSpline(np.log(r15["QG"]), np.log(-r15[f"{h}"][:, 0]))(np.log(QS))); d = -T[0.0, h] / o - 1; ok = np.abs(d).max() < 0.02; bad += not ok; L.append(f"{'PASS' if ok else 'FAIL'} lam 0, thickness {h}, against SYN15's table: largest difference {np.abs(d).max():.4f}")
            
        s = np.exp(CubicSpline(np.log(QS), np.log(-T[0.0, 0.2]))(np.log(r15["QG"]))) / -r15["0.2"][:, 0] - 1; L.append(f"     seven values of q in place of SYN15's thirteen: spline error at most {np.abs(s).max():.4f}")
        Wn = lambda y: np.sqrt(0.25 + 1 / y) - 0.5; b1 = c15["BQ"] * Wn(c15["EE"]); d = T[1.0, 0.2][:, None] / b1 - 1; ok = np.abs(d[1:6, 2]).max() < 0.15; bad += not ok; L.append(f"{'PASS' if ok else 'FAIL'} lam 1, thickness 0.2, against SYN15's QUMOND table at Newton's outside field 1e-4 a0, q {c15['QQ'].round(3)}: ratio less one {d[:, 2].round(3)}; at 1e-3 {d[:, 3].round(3)} (line on the five inner q: 0.15)")
        for h in HSS:
            for l in LAMS: L.append(f"h {h} lam {l:4.2f}: b per unit Y [a0] at q {QS.round(3)}: {T[l, h].round(5)}")
        for g in (0.003, 0.01, 0.03, 0.1): L.append(f"what a pull of {g} a0 puts into the field, Y/g, at lam {LAMS}: {[round((1-l)+l*g/(1+g),4) for l in LAMS]}; bend over form B's at q 1.414, h 0.2: {[round(float(T[l,0.2][3]/T[0.0,0.2][3]*((1-l)+l*g/(1+g))),4) for l in LAMS]}")
        np.savez(os.path.join(HERE, "ring.npz"), LAMS=np.array(LAMS), HS=np.array(HSS), QG=QS, b=np.array([[T[l, h] for h in HSS] for l in LAMS])); print("\n".join(L)); open(os.path.join(HERE, "clf1_ring.out"), "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
    lam, h = float(sys.argv[1]), float(sys.argv[2]); t0 = time.time(); M = Mesh(**MESH); b = []; ql = [float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else QS
    for q in ql: B, d = bend(M, q, lam, h); b.append(B); print(f"lam {lam} h {h} q {q:7.3f}: b {B:+.5f}; Newton steps {d['it']}, asymmetry {d['sym']:.1e}, rigid shift {d['rig']:.1e}, even push off by {d['Eu']:.1e}, sum of the correction {d['sumE']:.3g} [{time.time()-t0:.0f} s]", flush=True)
    if len(sys.argv) < 4: np.savez(f"{SC}/ring_{lam}_{h}.npz", b=np.array(b))
