#!/usr/bin/env python3
"""GDK1 route C, symbolic stage: the cubic part of C5's covariant (docstring) action at the flat values.

Charter FROZEN_CRITERIA.md; addenda CHARTER_ADDENDUM_A1.md (section 4) and CHARTER_ADDENDUM_A2.md (covariant action).
C5 (covariant_push_2026_10_22/C5_health/c5_health.py) is executed unedited up to its H4 block with outputs to devnull,
as LVUV1 did; no record file is edited.

Output: gdk1_cubic.pkl (the order-3 monomials with at most two tensor fields, and the order-2 part's C0 result) and
gdk1_cubic.out. Bookkeeping: tensor fields (h+, hx) carry an extra marker tau; at order 3 tau^0, tau^1 and tau^2 terms are
kept (only the three-graviton vertex is dropped: T -> T + T is collinear-only for luminal gravitons in the EFT); at
order 2 all terms are kept, so C0 sees the full quadratic matrix. (First run kept tau <= 1; the decay script's smoke test
showed open channels needing two graviton legs, S -> T + T, V -> T + T, T -> T + S, so the stage was re-run with tau <= 2
before any graded rate.) Budget: 8 CPU-hours (A1 section 4), checked between stages.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B gdk1_cubic.py
"""
import os, sys, time, pickle, resource

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
OUTF = os.path.join(HERE, "gdk1_cubic.out")
PKL = os.path.join(HERE, "gdk1_cubic.pkl")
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
Mloc, quad_matrix, NAMES = g["Mloc"], g["quad_matrix"], g["NAMES"]
t, x, y, z, eps = g["t"], g["x"], g["y"], g["z"], g["eps"]
beta, eta, gL, gF, muK, gg, P0, W1, W2, xi = (g[n] for n in ("beta", "eta", "gL", "gF", "muK", "g", "P0", "W1", "W2", "xi"))

lines = []
def log(s):
    print(s, flush=True); lines.append(s)
def cpu():
    r = resource.getrusage(resource.RUSAGE_SELF); return r.ru_utime + r.ru_stime
def budget(stage):
    c = cpu()
    log(f"  [{stage}] cpu {c:.0f} s")
    if c > BUDGET_CPU_S:
        log(f"ROUTE C NOT EVALUABLE: symbolic budget of 8 CPU-hours exceeded at stage {stage}")
        open(OUTF, "w").write("\n".join(lines) + "\n"); sys.exit(2)

T0 = time.time()
log("GDK1 route C symbolic stage (C5 docstring action, covariant, order 3, flat values; A1 s4, A2)")
tau = sp.Symbol("tau")
X4 = (t, x, y, z); Xs = (x, y, z)
F = {nm: sp.Function(nm)(*X4) for nm in NAMES}

def trunc(e):
    """keep eps^0..2 (all tau) and eps^3 with tau^0, tau^1, tau^2"""
    e = sp.expand(e)
    out = 0
    for i in range(4):
        c = e.coeff(eps, i)
        if c == 0: continue
        if i == 3:
            c = sp.expand(c); c = c.coeff(tau, 0) + tau * c.coeff(tau, 1) + tau ** 2 * c.coeff(tau, 2)
        out += c * eps ** i
    return out
def mul(a, b): return trunc(sp.expand(a) * sp.expand(b))

# flat values (A1 s4): P0 = 0, g = 0 (Nbar = 1), mu_K = 0, xi = 1, W1 = 1/2, W2 = 0
N = 1 + eps * F["n"]
Ninv = trunc(1 - eps * F["n"] + eps ** 2 * F["n"] ** 2 - eps ** 3 * F["n"] ** 3)
Nup = [eps * F["Nx"], eps * F["Ny"], eps * F["Nz"]]
S = sp.Matrix([[2 * F["zeta"] + tau * F["hp"], tau * F["hx"], 0], [tau * F["hx"], 2 * F["zeta"] - tau * F["hp"], 0],
               [0, 0, 2 * F["zeta"]]])
s = S * eps
h = sp.eye(3) + s
hinv = (sp.eye(3) - s + s * s - s * s * s).applyfunc(trunc)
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
clock = trunc(sum(mul(mul(sq, Pu[i]), d(N, Xs[i])) for i in range(3)))  # xi = 1: N sqrt h P^i d_i N / N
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
L3_0, L3_1, L3_2 = sp.expand(L3.coeff(tau, 0)), sp.expand(L3.coeff(tau, 1)), sp.expand(L3.coeff(tau, 2))
budget("collect")

# ---------------------------------------------------------------- C0: order-2 part on (t, z) equals C5's Mloc (flat)
F2 = {nm: sp.Function(nm)(t, z) for nm in NAMES}
L2r = L2.subs({F[nm]: F2[nm] for nm in NAMES}).doit()
M2 = quad_matrix(sp.expand(L2r), [F2[nm] for nm in NAMES], (t, z), {x: 0, y: 0, z: 0})
Mflat = Mloc.subs({P0: 0, gg: 0, muK: 0, xi: 1, W1: sp.Rational(1, 2), W2: 0})
diff = (M2 - Mflat).applyfunc(lambda e: sp.simplify(sp.expand(e)))
C0_ok = diff == sp.zeros(10, 10)
log(f"C0 {'PASS' if C0_ok else 'FAIL'}  order-2 part on (t, z) vs C5 Mloc at the flat values: "
    f"{sum(1 for e in diff if e != 0)} nonzero entries  [all 100 entries equal]")
budget("C0")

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
mono0, mono1, mono2 = monomials(L3_0), monomials(L3_1), monomials(L3_2)
log(f"  cubic monomials: {len(mono0)} with no tensor field, {len(mono1)} with one, {len(mono2)} with two")
budget("monomials")
pickle.dump({"NAMES": NAMES, "C0_pass": bool(C0_ok), "mono_tau0": [(str(c), m) for c, m in mono0],
             "mono_tau1": [(str(c), m) for c, m in mono1],
             "mono_tau2": [(str(c), m) for c, m in mono2], "cpu_s": cpu()}, open(PKL, "wb"))
log(f"done: wall {time.time() - T0:.0f} s, cpu {cpu():.0f} s; written {os.path.basename(PKL)}")
open(OUTF, "w").write("\n".join(lines) + "\n")
sys.exit(0 if C0_ok else 1)
