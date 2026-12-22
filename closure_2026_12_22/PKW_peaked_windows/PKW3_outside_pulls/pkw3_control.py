"""PKW3 controls. python3 -B pkw3_control.py -> pkw3_control.out (PKW3_MUTATE=1: ..._MUTATE.out, must exit 1)"""
from pkw3_lib import *
import types
O = open(HERE + f"/pkw3_control{'_MUTATE' if MUT else ''}.out", "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(o, m):
    global BAD; P(("PASS " if o else "FAIL ") + m); BAD += not o
src = open(HERE + "/../quick_look/peak.py").read(); pk = types.ModuleType("pk"); exec(compile(src, "peak", "exec"), pk.__dict__)
pt = Sph([1.], lo=.05, hi=1e3, nR=300, prof="point"); S1 = Sph([.3, 4 / 3, 5., 20.])
for m in (0, 3, 4):
    L_ = Law(m); ys = 10. ** np.arange(-6, 8.1, 1); e = [(y + pt.pull(L_, y)[0, 0]) / law(y) - 1 for y in ys]; ck(max(map(abs, e)) < .01, f"m {m}: one point mass gives the law, y 1e-6 to 1e8: worst {max(map(abs, e)):.1e}"); x = [pt.pull(L_, y)[0, 0] / (law(y) - y) - 1 for y in ys]; ck(max(map(abs, x)) < .02, f"m {m}: the same for the extra part alone: worst {max(map(abs, x)):.1e}")
    K = pk.Law(m, pk.solve(m, False)); ex = []
    for u in 10. ** np.arange(-6, 2.1, 1): r = np.array([1.]); a = K.fields(r * u, -3 * r * u * .7, 1., 1., 1.); b = L_.F(r * u, -3 * r * u * .7, 1., 1.); ex.append(2 * np.pi * b[0][0] / a[0][0] - 1)
    ck(max(map(abs, ex)) < .03, f"m {m}: quick_look's e(u) against this one (the field term at c 0.7, u 1e-6 to 1e2, inside what quick_look fitted): worst {max(map(abs, ex)):.1e}; deep constant e sqrt(u) here {L_.eu(np.array([1e-6]))[0][0]*1e-3:.3f}")
    a3 = cross([L_], [[0, 0, 1.]], (comps(), 0, 0), [], .1, 1 / 9, 200., dl=.1)[0, 0, 0]; ck(abs(-a3[2] / (law(.1) - .1) - 1) < .02, f"m {m}: the 3-D sum on one point: extra pull over the law's {-a3[2]/(law(.1)-.1):.4f}")
    v = S1.pull(L_, .1)[:, 0]; gN = .1 * S1.r / (1 + S1.r ** 2) ** 1.5; P(f"     m {m}: Plummer sphere, y 0.1, pull over the algebraic law at 0.3, 1.33, 5, 20 scale lengths: " + " ".join(f"{q:.3f}" for q in (gN + v) / law(gN)))
M = [1., .1]; A_, B_ = comps(), comps(.1, (0, 0, 1.))
for m in (0, 3, 4):
    L_ = Law(m); lone = (law(.01 * np.array(M)) - .01 * np.array(M)); a = cross([L_], [[0, 0, 0.], [0, 0, 1.]], (A_ + B_, 0, 0), [(A_, 0, 0), (B_, 0, 0)], .01, 1 / 9, 300., dl=.1)[0, 0]; a[0, 2] += lone[1]; a[1, 2] -= lone[0]; F1, F2 = M[0] * (a[0, 2] + .01 * M[1]), M[1] * (a[1, 2] - .01 * M[0]); d = 2 / 3 * math.sqrt(.01) * (1.1 ** 1.5 - 1 - .1 ** 1.5) ; ck(abs(F1 / F2 + 1) < .01, f"m {m}: two bodies 1 and 0.1, y 0.01: force over minus counterforce {-F1/F2:.4f}; force over the deep two-body formula {-F2/d:.3f}")
for m in (0, 3, 4):
    L_ = Law(m); r_ = 4 / 3 * DIR; k = {}
    for st in (.42, .3): k[st] = [-float((DW[:, None] * DIR * cross([L_], r_, (plum() + X_, bg, 0), [(plum(), 0, 0), (X_, bg, 0)], .01, .4, 60., step=st)[0, 0]).sum()) for X_, bg in ((comps(1e4, (0, 0, 40.)), 0), ([], 1e-3))]
    v = k[.42]; w = float((S1.pull(L_, .01, bg=1e-3) - S1.pull(L_, .01))[1, 0]); g0 = float(law(.01 * .48)); ck(abs(v[1] - w) < .01 * g0 and max(abs(a - b) for a, b in zip(*k.values())) < .005 * g0, f"m {m}: Plummer sphere, y 0.01, at 4/3: an even medium changes the pull by {v[1]/g0:+.4f} (3-D sum), {w/g0:+.4f} (round program); a host of 1e4 masses at 40 scale lengths by {v[0]/g0:+.4f}; finer grid {k[.3][1]/g0:+.4f}, {k[.3][0]/g0:+.4f}")
SB = Sph([4 / 3, 4.], lo=.3); LA = [Law(m) for m in (0, 3, 4)]
for i, r_ in enumerate((4 / 3, 4.)): c = -cross(LA, [[0, 0, r_]], (plum(), 0, 0), [], .01, .3, 300., dl=.08)[:, 0, 0, 2]; b = np.array([SB.pull(L_, .01)[i, 0] for L_ in LA]); g0 = float(law(.01 * r_ / (1 + r_ * r_) ** 1.5)); ck(np.abs(c - b).max() < .005 * g0, f"Plummer sphere, y 0.01, at {r_:.2f}, windows above 0.3: extra pull over the law's pull, 3-D sum / round program, m 0 3 4: " + ", ".join(f"{p_/g0:.4f} / {q_/g0:.4f}" for p_, q_ in zip(c, b)))
class One(Law):
    def __init__(s): s.m = 0
    def F(s, rho, q, ss, ga): return 2 * rho, 0 * rho
for pr, S_ in (("plummer", S1), ("point", pt)): n = S_.pull(One(), 1.)[:, 0] / (S_.r / (1 + S_.r ** 2) ** 1.5 if pr == "plummer" else S_.r ** -2.); ck(np.abs(n - 1).max() < .01, f"e = 1, w = 1 gives Newton through the windows, {pr}: " + " ".join(f"{q:.4f}" for q in n))
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
