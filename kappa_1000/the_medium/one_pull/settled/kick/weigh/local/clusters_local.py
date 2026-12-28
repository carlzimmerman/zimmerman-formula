"""Z1, Z2, Z3, P of LINE_LOCAL.md: ../smooth/clusters_one.py and clusters_two.py with one change: the closed surfaces are the level surfaces of W (surfaces.py), one single set. Law and price less the mean pull on the matter inside, as before.
python3 clusters_local.py <one|two> <canonical|alt> <row> <log mass> -> loc_<one|two>_<f>_<row>_<x>.npz in _external_data/one_pull_settled_weigh"""
import pathlib, sys, time, types
H = pathlib.Path(__file__).resolve().parent; ME = sys.argv[1:]; S_ = H.parent / 'smooth'; ROWS = {'main': (5., 200., 14.25), 'reach100': (5., 100., 14.25), 'reach400': (5., 400., 14.25), 'l1': (1., 200., 14.25), 'l10': (10., 200., 14.25), '14': (5., 200., 14.), '14.5': (5., 200., 14.5), 'no_reach': (0., 1e7, 14.25)}
sys.path[:0] = [str(H), str(S_)]; sys.argv = ['x', 'none']
import surfaces as U
import numpy as np
def load(name, swaps):
    t = (S_ / f'{name}.py').read_text()
    for a, b in swaps: assert t.count(a) == 1, (name, t.count(a), a); t = t.replace(a, b)
    m = types.ModuleType(name); m.__file__ = str(S_ / f'{name}.py'); sys.modules[name] = m; m.U = U; m.SET = SET; exec(compile(t, name, 'exec'), m.__dict__); return m
SET = list(ROWS[ME[2]][:2]) if len(ME) > 2 else [5., 200.]; NEW = '''
def wpot(b, d, slope=False):
    if not hasattr(b, 'W_'): r = np.geomspace(.05, 20000, 6000); m = sum(b.g(r, k) for k in (0, 1)) * r * r / G; b.W_ = np.log(r), *U.round_(r, np.maximum.accumulate(m), *SET)
    return np.interp(np.log(np.maximum(d, .06)), b.W_[0], b.W_[2 if slope else 1])
def heat('''
MORE = [("neck = surface(big, b, c, D)[3]; s = Sky(min(2.6 * abs(neck), .8 * D), a0, nx, nx // 2);", """S = surface(big, b, c, D); RR = np.array(O.RAD(x), float)
    if not S[0].any() or S[0][0].any() or S[0][-1].any() or S[0][:, -1].any(): return DARK(G * sum(b.g(RR, k) * RR**2 / G for k in (0, 1)) / RR**2)      # no closed surface: law off
    neck = S[3]; s = Sky(min(max(2.6 * abs(neck), 45.), .8 * D), a0, nx, nx // 2);"""),
    ("lit = np.where(q[:, 0])[0]; ends = {}\n    for side, k in ((1, lit[-1]), (-1, lit[0])):", "lit = np.where(q[:, 0])[0]; ends = {}\n    for side, k in ((1, lit[-1]), (-1, lit[0])) if len(lit) else ():"), ("neck = min(ends.values());", "neck = min(ends.values()) if ends else (0., 0.);"),
    ("assert lM < LO, 'the step is reached inside'", "assert lM < LO, f'the step is reached inside at {D:.0f} kpc'"),
    ("ref = alone(f, x)[0]; o = [still(f, x, D, **k) for D in DS];", """ref = alone(f, x)[0]; o = []
    for D in DS:
        try: o.append(still(f, x, D, **k))
        except AssertionError as err: print(f'left out, {f}, 10^{x:g}: {err}', flush=True)
   """), ("i = [0, 4, 8]; print(", "n_ = len(o['neck']); i = [0, n_ // 2, n_ - 1]; print(")]
MORE2 = [("sh = shells(min(2.6 * abs(neck), .8 * D), ns, nm, lmax);", "sh = shells(min(max(2.6 * abs(neck), 45.), .8 * D), ns, nm, lmax);"), ("assert math.log10(M) < C.LO, 'the step is reached inside'", "assert math.log10(M) < C.LO, f'the step is reached inside at {D:.0f} kpc'")]
C = load('clusters_one', [("\ndef heat(", NEW),
    ("Phi = b.pot(np.hypot(s.X, s.P)) + c.pot(np.hypot(D - s.X, s.P));", "d1, d2 = np.hypot(s.X, s.P), np.hypot(D - s.X, s.P); Phi = wpot(b, d1) + wpot(c, d2); s1, s2 = wpot(b, d1, 1) / d1, wpot(c, d2, 1) / d2; s.dW = s1 * s.X - s2 * (D - s.X), (s1 + s2) * s.P;"),
    ("N = Phi + sum(F) * s.X;", "N = Phi;"), ("nx, ny = -(gx - sum(F))[k], -(s.gp)[k];", "nx, ny = s.dW[0][k], s.dW[1][k];"),
    ("fe = -G * (r2(xe, ye)**-.5).mean(1);", "fe = U.kern(r2(xe, ye), *SET).mean(1);"), ("fn = -G / math.sqrt((x - neck)**2 + y * y + soft**2);", "fn = float(U.kern((x - neck)**2 + y * y + soft**2, *SET));"), ("w * (fn - fe + dF * (neck - xe))", "w * (fn - fe)"),
    ("n = b.pot(np.hypot(xs, rs)) + c.pot(np.hypot(D - xs, rs)) + sum(F) * xs;", "n = wpot(b, np.hypot(xs, rs)) + wpot(c, np.hypot(D - xs, rs));"), *MORE])
C.DARK = lambda got: dict(got=got, more=0 * got, share=0., psi=np.zeros(len(C.AT)), Mneck=0., neck=0., side=0., left=0., lM=0., F=0., hot=1.)
D2 = load('clusters_two', [("s.t.append((p - p[-1], a, b,", "s.t.append((*U.round_(r, a + b, *SET), a, b,"), ("p, a, b, rho = (np.interp(np.log(R), s.l, q) for q in t)", "p, dp, a, b, rho = (np.interp(np.log(R), s.l, q) for q in t)"), ("-G * b * Y / R**3, rho])", "-G * b * Y / R**3, rho, dp * x / R, dp * Y / R])"),
    ("np.array([-G * (z**-.5).mean(0),", "np.array([U.kern(z, *SET).mean(0),"), ("top(on[0] + F * s.ax), top(on[1] - F * s.ax)", "top(on[0]), top(on[1])"), ("N = N0 + F * s.X - Nc", "N = N0 - Nc"),
    ("def top(y): i = int(np.argmax(y));", "def top(y):\n            i = int(np.argmax(y))\n            if i >= len(y) - 2: return float('inf'), s.ax[-1]      # no pass on this side, W only rises\n           "),
    ("nx, ny = -(v0[1] + v0[3] - F), -(v0[2] + v0[4]);", "nx, ny = v0[6], v0[7];"),
    ("s.ax = np.geomspace(.02, 1, 3000) * top", "s.ax = np.geomspace(.001, 1, 6000) * top"), ("S = Rays(P, .6 * D); neck = S.surface(F0)[1];", "S = Rays(P, .6 * D)\n    if np.argmax(S.on[0]) == 0: RR = np.array([Z.SIZE[x], 10., 20., 30.]); return C.DARK(G * sum(mg(RR)) / RR**2)      # W has no low point here: no closed surface, law off\n    neck = S.surface(F0)[1];"), ("sl = -((S.q[1] + S.q[3] - F) * S.X + (S.q[2] + S.q[4]) * S.Y) / S.r[:, None]", "sl = (S.q[6] * S.X + S.q[7] * S.Y) / S.r[:, None]"), *MORE2])
if __name__ == '__main__':
    p, f, r, x = ME[0], ME[1], ME[2], float(ME[3]); C.O.OUT = D2.Z.KZ = C.W / 'gal_smooth_main'; t = time.time(); k = dict(cl=ROWS[r][2]); o = C.run(f, x, **k) if p == 'one' else C.run(f, x, still=D2.still, alone=D2.alone, **k)
    np.savez(C.W / f'loc_{p}_{f}_{r}_{x:g}.npz', **o); C.tell(p, f, r, x, o, time.time() - t)
