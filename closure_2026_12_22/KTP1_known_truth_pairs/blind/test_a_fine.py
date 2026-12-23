"""Test (a) at a fine step on both sides: MGP1's run at 0.1 Myr, mover.c at 0.25 Myr (4th order). Backward 3.8 Gyr without, forward 3.8 with slow fall; and forward only."""
import sys; sys.argv = [sys.argv[0], ".01"]; import contextlib, io
with contextlib.redirect_stdout(io.StringIO()): exec(open(__file__.replace("_fine", "")).read().split("B = M1.run")[0])
for mu, foot, fwd in ((None, "canonical", True), (0, "canonical", False), (2, "canonical", False)):
    q = M1.run(T if fwd else M1.run(T, 3.8, back=True, dt=1e-4), 3.8, mu=mu, foot=foot, dt=1e-4); r, v = mine(mu, foot, .01, 40, 1, fwd=fwd); ed, ev = [np.abs(np.sqrt((a * a).sum(1)) / np.sqrt((q[c] ** 2).sum(1)) - 1) for a, c in ((r, "r"), (v, "v"))]
    print(f"mu {mu} {foot} {'forward only' if fwd else 'back first'}: within 0.5 per cent d {np.mean(ed < .005):.3f}, v {np.mean(ev < .005):.3f}; median {np.median(ed):.1e} {np.median(ev):.1e}, worst {ed.max():.1e} {ev.max():.1e}", flush=True)
