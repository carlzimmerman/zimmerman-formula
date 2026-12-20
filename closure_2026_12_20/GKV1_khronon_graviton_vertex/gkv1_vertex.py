#!/usr/bin/env python3
"""GKV1 derived vertex: C5's covariant (docstring) action with a general six-component graviton field H_ij.

Charter FROZEN_CRITERIA.md; addendum CHARTER_ADDENDUM_A1.md (section 2). C5 (covariant_push_2026_10_22/C5_health/
c5_health.py) is executed unedited up to its H4 block with outputs to devnull; no record file is edited, and nothing
from GDK1's route C (gdk1_cubic.pkl) is read.

Spatial metric h_ij = delta_ij + eps (2 zeta delta_ij + tau H_ij). Order 2 is kept whole; at order 3 the tau^1 part
(= int H_ij dS2/dh_ij, the stress-tensor vertex with every frame term) and the tau^2 part (two gravitons, one mode)
are kept. Control K0v: on (t, z) with H restricted to TT along z (H_xx = -H_yy = h+, H_xy = hx) the order-2 part equals
C5's Mloc at the flat values. Budget 8 CPU-hours (charter).

  OMP_NUM_THREADS=1 nice -n 10 python3 -B gkv1_vertex.py
"""
import os, sys, time, pickle, resource

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
OUTF = os.path.join(HERE, "gkv1_vertex.out")
PKL = os.path.join(HERE, "gkv1_vertex.pkl")
BUDGET_CPU_S = 8 * 3600

src = open(C5).read()
src = src[:src.index("# ------------------------------------------------------------------ H4")]
src = src.replace('OUT = os.path.join(HERE, f"c5_health{TAG}.out")', 'OUT = os.devnull')
src = src.replace('JSON = os.path.join(HERE, f"c5_health_results{TAG}.json")', 'JSON = os.devnull')
g = {"__name__": "c5lib", "__file__": C5}
os.environ.pop("C5_MUTATE", None)
_saved = sys.stdout; sys.stdout = open(os.devnull, "w")
exec(compile(src, C5, "exec"), g)
sys.stdout = _saved
sp = g["sp"]
Mloc, quad_matrix, C5NAMES = g["Mloc"], g["quad_matrix"], g["NAMES"]
t, x, y, z, eps = g["t"], g["x"], g["y"], g["z"], g["eps"]
beta, eta, gL, gF, muK, gg, P0, W1, W2, xi = (g[n] for n in ("beta", "eta", "gL", "gF", "muK", "g", "P0", "W1", "W2", "xi"))

lines = []
def log(s):
    print(s, flush=True); lines.append(s)
def cpu():
    r = resource.getrusage(resource.RUSAGE_SELF); return r.ru_utime + r.ru_stime
def budget(stage):
    c = cpu(); log(f"  [{stage}] cpu {c:.0f} s")
    if c > BUDGET_CPU_S:
        log(f"NOT EVALUABLE: symbolic budget of 8 CPU-hours exceeded at stage {stage}")
        open(OUTF, "w").write("\n".join(lines) + "\n"); sys.exit(2)

T0 = time.time()
log("GKV1 derived vertex (C5 docstring action, covariant, general H_ij, flat values; A1 s2)")
tau = sp.Symbol("tau")
X4 = (t, x, y, z); Xs = (x, y, z)
MODE = ["n", "Nx", "Ny", "Nz", "zeta", "px", "py", "pz"]
HN = ["Hxx", "Hxy", "Hxz", "Hyy", "Hyz", "Hzz"]
NAMES = MODE + HN
F = {nm: sp.Function(nm)(*X4) for nm in NAMES}
Hm = sp.Matrix([[F["Hxx"], F["Hxy"], F["Hxz"]], [F["Hxy"], F["Hyy"], F["Hyz"]], [F["Hxz"], F["Hyz"], F["Hzz"]]])

def trunc(e):
    """keep eps^0..2 (all tau) and eps^3 with tau^1, tau^2"""
    e = sp.expand(e)
    out = 0
    for i in range(4):
        c = e.coeff(eps, i)
        if c == 0: continue
        if i == 3:
            c = sp.expand(c); c = tau * c.coeff(tau, 1) + tau ** 2 * c.coeff(tau, 2)
        out += c * eps ** i
    return out
def mul(a, b): return trunc(sp.expand(a) * sp.expand(b))

N = 1 + eps * F["n"]
Ninv = trunc(1 - eps * F["n"] + eps ** 2 * F["n"] ** 2 - eps ** 3 * F["n"] ** 3)
Nup = [eps * F["Nx"], eps * F["Ny"], eps * F["Nz"]]
s = eps * (2 * F["zeta"] * sp.eye(3) + tau * Hm)
h = sp.eye(3) + s
ss = s.applyfunc(sp.expand) * s
hinv = (sp.eye(3) - s + ss - ss * s).applyfunc(trunc)
detp = trunc(h.det())
xd = trunc(detp - 1)
sq = trunc(1 + xd / 2 - mul(xd, xd) / 8 + mul(mul(xd, xd), xd) / 16)
budget("metric")

def d(e, v): return sp.diff(e, v)
Gam = [[[trunc(sum(hinv[a, dd] * (d(h[dd, b], Xs[c]) + d(h[dd, c], Xs[b]) - d(h[b, c], Xs[dd])) for dd in range(3)) / 2)
         for c in range(3)] for b in range(3)] for a in range(3)]
budget("Christoffel")
Ric = sp.zeros(3)
for b in range(3):
    for dd in range(b, 3):
        e = 0
        for a in range(3):
            e += d(Gam[a][b][dd], Xs[a]) - d(Gam[a][b][a], Xs[dd])
            for c in range(3):
                e += mul(Gam[a][a][c], Gam[c][b][dd]) - mul(Gam[a][dd][c], Gam[c][b][a])
        Ric[b, dd] = trunc(e); Ric[dd, b] = Ric[b, dd]
R3 = trunc(sum(mul(hinv[b, dd], Ric[b, dd]) for b in range(3) for dd in range(3)))
budget("Ricci")

Ndown = [trunc(sum(h[i, j] * Nup[j] for j in range(3))) for i in range(3)]
DN = [[trunc(d(Ndown[j], Xs[i]) - sum(mul(Gam[kk][i][j], Ndown[kk]) for kk in range(3))) for j in range(3)] for i in range(3)]
Kd = sp.Matrix(3, 3, lambda i, j: mul((d(h[i, j], t) - DN[i][j] - DN[j][i]) / 2, Ninv))
Ku = sp.Matrix(3, 3, lambda i, j: trunc(sum(mul(mul(hinv[i, a], hinv[j, b]), Kd[a, b]) for a in range(3) for b in range(3))))
K2 = trunc(sum(mul(Ku[i, j], Kd[i, j]) for i in range(3) for j in range(3)))
th1 = trunc(sum(mul(hinv[i, j], Kd[i, j]) for i in range(3) for j in range(3)))
Ngr = mul(N, sq)
Lgrav = mul(Ngr, (R3 + K2 - (1 + beta) * mul(th1, th1)) / 4)          # mu_K = 0 at the flat values
budget("gravity sector")

Pd = [eps * F["px"], eps * F["py"], eps * F["pz"]]
Pu = [trunc(sum(hinv[i, j] * Pd[j] for j in range(3))) for i in range(3)]
u2 = trunc(sum(mul(Pu[i], Pd[i]) for i in range(3)))
LW = -mul(Ngr, sp.Rational(1, 2) * u2)                                  # W1 = 1/2, W2 = 0
clock = trunc(sum(mul(mul(sq, Pu[i]), d(N, Xs[i])) for i in range(3)))  # xi = 1
Ed = [mul(d(Pd[i], t) - sum(Nup[j] * d(Pd[i], Xs[j]) + Pd[j] * d(Nup[j], Xs[i]) for j in range(3)), Ninv) for i in range(3)]
EE = trunc(sum(mul(mul(hinv[i, j], Ed[i]), Ed[j]) for i in range(3) for j in range(3)))
LE = mul(Ngr, eta / 2 * EE)
sqinv = trunc(1 - (sq - 1) + mul(sq - 1, sq - 1) - mul(mul(sq - 1, sq - 1), sq - 1))
divP = mul(sqinv, sum(d(mul(sq, Pu[i]), Xs[i]) for i in range(3)))
LL = -mul(Ngr, gL / 2 * mul(divP, divP))
Fd = [[d(Pd[j], Xs[i]) - d(Pd[i], Xs[j]) for j in range(3)] for i in range(3)]
FF = trunc(sum(mul(mul(hinv[i, a], hinv[j, b]), Fd[a][b] * Fd[i][j]) for i in range(3) for j in range(3)
               for a in range(3) for b in range(3)))
LF = -mul(Ngr, gF / 4 * FF)
budget("P sector")

Ltot = sp.expand(Lgrav + LW + clock + LE + LL + LF)
L2 = Ltot.coeff(eps, 2).subs(tau, 1)
L3 = Ltot.coeff(eps, 3)
L3_1, L3_2 = sp.expand(L3.coeff(tau, 1)), sp.expand(L3.coeff(tau, 2))
budget("collect")

# ---------------------------------------------------------------- K0v: order 2 on (t, z), H = TT along z, vs C5 Mloc
F2 = {nm: sp.Function(nm)(t, z) for nm in C5NAMES}
sub = {F[nm]: F2[nm] for nm in MODE}
sub.update({F["Hxx"]: F2["hp"], F["Hyy"]: -F2["hp"], F["Hxy"]: F2["hx"], F["Hxz"]: 0, F["Hyz"]: 0, F["Hzz"]: 0})
L2r = L2.subs(sub).doit()
M2 = quad_matrix(sp.expand(L2r), [F2[nm] for nm in C5NAMES], (t, z), {x: 0, y: 0, z: 0})
Mflat = Mloc.subs({P0: 0, gg: 0, muK: 0, xi: 1, W1: sp.Rational(1, 2), W2: 0})
diff = (M2 - Mflat).applyfunc(lambda e: sp.simplify(sp.expand(e)))
K0v_ok = diff == sp.zeros(10, 10)
log(f"K0v {'PASS' if K0v_ok else 'FAIL'}  order-2 part (H = TT along z, on (t, z)) vs C5 Mloc at the flat values: "
    f"{sum(1 for e in diff if e != 0)} nonzero entries  [all 100 entries equal]")
budget("K0v")

# ---------------------------------------------------------------- monomials: (coef, [(field, nt, nx, ny, nz)] x 3)
idx = {F[nm]: i for i, nm in enumerate(NAMES)}
def factor_of(fac):
    if isinstance(fac, sp.Derivative):
        f = fac.expr; vc = dict(fac.variable_count)
        return (idx[f], int(vc.get(t, 0)), int(vc.get(x, 0)), int(vc.get(y, 0)), int(vc.get(z, 0)))
    return (idx[fac], 0, 0, 0, 0)
def monomials(L):
    out = {}
    for term in sp.Add.make_args(L):
        coef, fl = sp.Integer(1), []
        for fac, ex in term.as_powers_dict().items():
            if fac.has(*F.values()):
                fl += [factor_of(fac)] * int(ex)
            else:
                coef *= fac ** ex
        assert len(fl) == 3, term
        key = tuple(sorted(fl))
        out[key] = out.get(key, 0) + coef
    return [(sp.simplify(c), list(kk)) for kk, c in out.items() if sp.simplify(c) != 0]
mono1, mono2 = monomials(L3_1), monomials(L3_2)
log(f"  cubic monomials: {len(mono1)} with one graviton field, {len(mono2)} with two")
budget("monomials")
pickle.dump({"NAMES": NAMES, "K0v_pass": bool(K0v_ok), "mono_tau1": [(str(c), m) for c, m in mono1],
             "mono_tau2": [(str(c), m) for c, m in mono2], "cpu_s": cpu()}, open(PKL, "wb"))
log(f"done: wall {time.time() - T0:.0f} s, cpu {cpu():.0f} s; written {os.path.basename(PKL)}")
open(OUTF, "w").write("\n".join(lines) + "\n")
sys.exit(0 if K0v_ok else 1)
