"""LCC1: do the frozen Lean definitions say what the theory's own programs compute? The rules Push, IsTouch and IsBreak of LCC1_Statement.lean, written out line by line,
held against push() of RFM3 (rfm3.py) and meet() of GWP14 (gwp14_form.py). Only those functions are taken from the two files; nothing in them is run or changed.
python3 -B lcc1_match.py -> lcc1_match.out | MUTATE -> lcc1_match_MUTATE.out: the rules are altered (no eps; share q in place of 1 - q; energy along the pair's own motion) and must NOT match.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import ast, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(H, "..", ".."); MUT = "MUTATE" in sys.argv; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1])
def take(path, names, env):
    src = open(os.path.join(UP, path)).read()
    for n in ast.parse(src).body:
        nm = [n.name] if isinstance(n, ast.FunctionDef) else [t.id for t in n.targets if isinstance(t, ast.Name)] if isinstance(n, ast.Assign) else []
        if len(nm) == 1 and nm[0] in names: exec(compile(ast.Module([n], []), path, "exec"), env)
    return env
EPS, D0 = .003, .0741
p = take("closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/rfm3.py", {"push"}, {"np": np, "EPS": EPS})["push"]
g = take("closure_2026_12_23/GWP14_drag_and_breaking/gwp14_form.py", {"dot", "four", "boost", "into", "meet"}, {"np": np, "E_": np.longdouble, "QS": .15, "MUT": False}); meet, four = g["meet"], g["four"]
r = np.random.default_rng(12)
# Push D0 eps D E: 0 <= E, E = 0 -> D <= D0, 0 < E -> D = max(D0, E/(1+E)) + eps E
D = np.concatenate([r.uniform(0, .2, 100000), 10 ** r.uniform(-3, 3, 100000)]); E = p(D, D0); q = E > 0; fl = np.maximum(D0, E / (1 + E)) + (0 if MUT else EPS) * E
ok((E >= 0).all() and (D[~q] <= D0).all() and np.abs(fl / D - 1)[q].max() < 1e-9, "Push: %d fluxes, %d with a push; the rule holds, off by %.1e at most" % (len(D), q.sum(), np.abs(fl / D - 1)[q].max()))
# meetings: signs and names as in the Lean file
dot = lambda a, b: -a[:, 0] * b[:, 0] + (a[:, 1:] * b[:, 1:]).sum(1); perp = lambda P, x: x - (dot(x, P) / dot(P, P))[:, None] * P
N = 100000; vec = lambda s: (lambda z: z / np.linalg.norm(z, axis=1, keepdims=True) * (s * r.random(N) ** (1 / 3))[:, None])(r.normal(size=(N, 3)))
m = r.uniform(.2, 3, (N, 2)); u = r.uniform(0, .5, (N, 2)); U = np.stack([four(vec(.9)), four(vec(.9))], 1).astype(float); n = four(vec(.8)).astype(float); y = r.uniform(.01, .5, N); f = np.ones((N, 2)); f[N // 2:, 1] = 0
u1, V, f1, w, sf, br, no = [np.asarray(x) for x in meet(m, u, U, y, n, .6, f)]; M, M1 = m * (1 + u), m * (1 + u1); U1, U2, V1, V2 = [x.astype(float) for x in (U[:, 0], U[:, 1], V[:, 0], V[:, 1])]; M1 = M1.astype(float)
P = M[:, :1] * U1 + M[:, 1:] * U2; off = lambda a, b, k: (np.abs(a - b).max(1) / np.abs(P).max(1))[k].max(); T = M1[:, :1] * V1 + M1[:, 1:] * V2; share = .15 if MUT else .85
z = [np.abs(dot(x, x) + 1)[k].max() for x in (V1, V2) for k in (sf, br)]; ok(max(z) < 1e-7 and min(V1[:, 0].min(), V2[:, 0].min()) > 0, "vel1, vel2: every outcome is a four-velocity, off by %.1e at most" % max(z))
z = off(T, P, sf); ok(z < 1e-9, "IsTouch.total: %d touches, off by %.1e at most" % (sf.sum(), z))
z = off(perp(P, M1[:, :1] * V1), share * perp(P, M[:, :1] * U1), sf); ok(z < 1e-9, "IsTouch.shrink: off by %.1e at most" % z)
d = ((M1 - M) / m)[sf].astype(float); ok(np.abs(d[:, 0] - d[:, 1]).max() < 1e-9 and d.min() >= 0, "IsTouch: the warmth per unit charge is the same for both and never negative")
way = P / np.sqrt(-dot(P, P))[:, None] if MUT else n; Q = P + ((m * f).sum(1) * y)[:, None] * way
z = off(T, Q, br); ok(z < 1e-9, "IsBreak.total: %d breakings, off by %.1e at most" % (br.sum(), z))
z = np.abs(dot(V1, V2) / dot(U1, U2) - 1)[br].max(); ok(z < 1e-8, "IsBreak.speed: off by %.1e at most" % z)
a, b = perp(Q, V1 - V2), perp(Q, U1 - U2); k = dot(a, b) / dot(b, b); z = (np.abs(a - k[:, None] * b).max(1) / np.abs(b).max(1))[br].max(); ok(z < 1e-6 and k[br].min() > 0, "IsBreak.line: same line, same sense, off by %.1e at most" % z)
s = ((M1 - M) / (m * y[:, None])).astype(float)[br]; fb = f[br]; both = fb.min(1) == 1; ok(np.abs(s[both, 0] - s[both, 1]).max() < 1e-7 and np.abs(s[~both, 1]).max() == 0 and s[:, 0].min() > 0, "IsBreak: one share s for both that were calm, none for a free one, s from %.3f" % s[:, 0].min())
LG.append("%d of %d hold%s" % (len(LG) - bad, len(LG), " (altered rules: failures are wanted)" if MUT else "")); print(LG[-1])
open(os.path.join(H, "lcc1_match%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
