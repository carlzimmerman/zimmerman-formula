"""CLF1 part D, control 2: a finite outside pull solved to all orders along the family, against the small-pull answer. python3 -B clf1_check.py <lam> <q> <g_ext> ; join. Whole space, no symmetry assumed. Reads no measured warp."""
from clf1_ring import *; from scipy.sparse.linalg import splu
src = open(L15 + "/syn15_check.py").read(); a, b_ = src.index("class Full(Mesh):"), src.index("def nonlinear("); exec(compile(src[a:b_], "Full", "exec"))              # SYN15's whole-space mesh, its lines
if sys.argv[1] == "join":
    CASES = [(l, q, 0.02) for l in (0.0, 0.9, 1.0) for q in (0.464, 1.414, 4.309)]; L = []
    for c in CASES: f = "%s/check_%s_%s_%s.txt" % ((SC,) + c); L.append(open(f).read().strip() if os.path.exists(f) else f"FAIL lam {c[0]:g}, q {c[1]:g}, outside pull {c[2]:g} a0: no result")
    L.append("ALL PASS" if all(l.startswith("PASS") for l in L) else f"{sum(l.startswith('FAIL') for l in L)} FAIL"); print("\n".join(L)); open(os.path.join(HERE, "clf1_check.out"), "w").write("\n".join(L) + "\n"); sys.exit(L[-1] != "ALL PASS")
lam, q, ge = (float(x) for x in sys.argv[1:4]); h = 0.2; t0 = time.time(); B0, d0 = bend(Mesh(**MESH), q, lam, h)
M = Full(nr=210, nt=100, r1=3e3); rho, dz = disc(h); b = -4 * math.pi * q * M.load(lambda p: rho(p["R"], p["z"])); gN = ge * ge / (1 + ge); Ye = (1 - lam) * ge + lam * gN; mt_, mr_, _, _ = (float(x) for x in tens(np.array(Ye), lam)); Le = mr_ / mt_ - 1; r1 = M.rn[-1, 0]; th = M.t
one = M.mat(lambda p: (np.ones_like(p["r"]), 0 * p["r"], np.ones_like(p["r"]))); fr = np.ones(M.N, bool); fr[M.outer] = False; lu1 = splu(one[fr][:, fr]); bc = np.zeros(M.N); bc[M.outer] = -gN * M.zn[-1] - q / r1; pN = solve_l(one, lu1, fr, b, bc)
if lam < 1: v = start(M, q, lam) - Ye * M.zn.ravel(); v[M.outer] = -Ye * M.zn[-1] - q / (mt_ * r1 * np.sqrt(1 + Le * np.sin(th) ** 2)); Th, it = newton(M, b, v, lam, M.outer)
else: Th, it = pN, 0
def F0(p): a, c, Y = field(M, Th, p); g = gof(Y, lam); k = g / (1 + g) / Y; return k * a, k * c
bx = np.zeros(M.N); bx[M.outer] = -(ge - gN) * M.zn[-1]; Phi = pN + solve_l(one, lu1, fr, vload(M, F0), bx); mm = sum((p["w"] * rho(p["R"], p["z"])).sum() for p in M.Q); E = np.array([M.load(lambda p, j=j: basis(p["R"])[j] * dz(p["R"], p["z"])) @ Phi for j in range(NB)]) / mm
w_all = B_of(dict(S=d0["S"], E=E, m=d0["m"] * E.sum())); w_lin = B0 * Ye; ok = abs(w_all / w_lin - 1) < 0.10 and abs(E.sum() / ge - 1) < 0.03
s = f"{'PASS' if ok else 'FAIL'} lam {lam:g}, q {q:g}, outside pull {ge:g} a0 ({it} Newton steps): mean push over the outside pull {E.sum()/ge:.4f}; bend to all orders {w_all:+.6f}, small-pull answer {w_lin:+.6f}, ratio {w_all/w_lin:.3f} [{time.time()-t0:.0f} s]"; print(s); open(f"{SC}/check_{lam}_{q}_{ge}.txt", "w").write(s + "\n")
