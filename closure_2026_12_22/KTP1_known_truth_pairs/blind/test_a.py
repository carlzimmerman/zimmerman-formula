"""Test (a): 300 simulated pairs, each alone, MGP1's run() against mover.c, same background (Lambda only, H0 70). (b2) two alone, back and forth."""
from blib import *; import time
T = M1.truepairs(); d0 = np.sqrt((T["r"] ** 2).sum(1)); rng = np.random.default_rng(3); k = np.sort(np.concatenate([rng.choice(np.flatnonzero(d0 < 1000), 200, False), rng.choice(np.flatnonzero(d0 >= 1000), 100, False)])); T = {q: T[q][k] for q in T}; N = len(k); fine = float(sys.argv[1]) if len(sys.argv) > 1 else .0005
Hd = np.sqrt(M1.OL) * M1.H0; ng = 7; sp = 30000.; gr = np.array(np.unravel_index(np.arange(N), (ng,) * 3)).T * sp + 5000.
def mine(mu, foot, H, ni, sch, held=0., split=True, fwd=False):
    """backward 3.8 Gyr without, forward 3.8 with; box so large that pairs do not feel each other"""
    b = 1.3 * 10 ** np.r_[T["l1"], T["l2"]]; g = dict(M=np.r_[T["M1"], T["M2"]], Rv=np.r_[T["Rv1"], T["Rv2"]], b=b, m6=M1.m6(b, foot)); kw = dict(box=ng * sp, reach=9000., om=0., ol=M1.OL, H0=M1.H0, held=held, skin=2000.); kw.update({} if split else dict(r2=-1.))
    x = np.concatenate([gr, gr + T["r"]]); v = np.concatenate([-T["v"] / 2, T["v"] / 2]) - Hd * np.concatenate([-T["r"] / 2, T["r"] / 2]); u = v * CV; p0 = par(**kw); p = par(mu=mu, foot=foot, **kw)
    if fwd: x, u, _, i = move(x, u, g, p, 0., 3.8, H, ni, sch); a = np.exp(Hd * CV * 3.8); r = (x[N:] - x[:N]) * a; return r, (u[N:] - u[:N]) / CV / a + Hd * r
    x, u, _, _ = move(x, u, g, p0, 0., -3.8, H, ni, sch); x, u, _, i = move(x, u, g, p, -3.8, 3.8, H, ni, sch); r = x[N:] - x[:N]; return r, (u[N:] - u[:N]) / CV + Hd * r
B = M1.run(T, 3.8, back=True, dt=fine); B2 = M1.run(T, 3.8, back=True, dt=.004)
for mu in (None, 0):
    q = M1.run(T, 3.8, mu=mu, dt=fine); r, v = mine(mu, "canonical", .01, 10, 1, fwd=True); ed, ev = [np.abs(np.sqrt((a * a).sum(1)) / np.sqrt((q[c] ** 2).sum(1)) - 1) for a, c in ((r, "r"), (v, "v"))]; print(f"forward only, mu {mu}: within 0.5 per cent d {np.mean(ed < .005):.3f}, v {np.mean(ev < .005):.3f}; median {np.median(ed):.1e} {np.median(ev):.1e}, worst {ed.max():.1e} {ev.max():.1e}", flush=True)
for mu, foot, held in ((None, "canonical", 0.), (0, "canonical", 0.), (2, "canonical", 0.), (0, "alt", 0.), (.76, "alt", 0.), (0, "canonical", 3.)):
    q = M1.run(B, 3.8, mu=mu, foot=foot, dt=fine, held=held or None); q2 = M1.run(B2, 3.8, mu=mu, foot=foot, dt=.004, held=held or None); D, V = [np.sqrt((q[c] ** 2).sum(1)) for c in "rv"]
    for nm, a in (("mine H 20 / 5 Myr, 4th order, split", (.02, 4, 1, held)), ("mine 20 / 2", (.02, 10, 1, held)), ("mine 10 / 1", (.01, 10, 1, held)), ("mine no split, 1", (.02, 20, 1, held, False)), ("MGP1 itself, 4 Myr", None)):
        r, v = mine(mu, foot, *a) if a else (q2["r"], q2["v"]); ed, ev = np.abs(np.sqrt((r * r).sum(1)) / D - 1), np.abs(np.sqrt((v * v).sum(1)) / V - 1); print(f"mu {mu} {foot} held {held or 'rule 6'} | {nm}: within 0.5 per cent d {np.mean(ed < .005):.3f}, v {np.mean(ev < .005):.3f}; median {np.median(ed):.1e} {np.median(ev):.1e}, worst {ed.max():.1e} {ev.max():.1e}", flush=True)
