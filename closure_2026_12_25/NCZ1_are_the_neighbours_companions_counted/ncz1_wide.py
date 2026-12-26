"""NCZ1 after both programs, no votes: the second program says part of the slope lies with the crowd round a big neighbour, not with its own companions. Much larger zones, and rings that hold none of its own. python3 -W ignore -B ncz1_wide.py zones | rings | far
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE_); from ncz1 import *; part = sys.argv[1]; s = Sky(); al = np.ones(len(s.i), bool); z = lambda k, side: zones(s.inv, s.X, s.dv, s.B, k=k, vmin=500., side=side)
def tell(lab, a, b, n=50):
    rg = np.random.default_rng(1); nh = len(s.u); f = lambda w=None: np.array([s.b(w=w, sub=q) for q in (al, ~a, ~b)]); v = f(); D = np.array([f(np.bincount(rg.integers(0, nh, nh), minlength=nh)[s.inv] + 1e-9) for _ in range(n)]); e = D.std(0); P("   %-44s takes %.3f, turned %.3f | all %+.3f, outside %+.3f +- %.3f, outside turned %+.3f +- %.3f | outside less all %+.3f +- %.3f, less turned %+.3f +- %.3f" % (lab, a.mean(), b.mean(), v[0], v[1], e[1], v[2], e[2], v[1] - v[0], (D[:, 1] - D[:, 0]).std(), v[1] - v[2], (D[:, 1] - D[:, 2]).std()))
P("slope b as read (the law should read +0.016)")
if part == "zones": tell("zones of 3 halo radii", z(3., 1), z(3., -1)); tell("zones of 4 halo radii", z(4., 1), z(4., -1))
if part == "rings": a, b = z(2., 1), z(2., -1); tell("only the ring from 2 to 4 halo radii", z(4., 1) & ~a, z(4., -1) & ~b); tell("only the ring from 2 to 6 halo radii", z(6., 1) & ~a, z(6., -1) & ~b)
if part == "far": a = z(6., 1); b = z(6., -1); tell("zones of 6 halo radii", a, b)
save("ncz1_wide_" + part)
