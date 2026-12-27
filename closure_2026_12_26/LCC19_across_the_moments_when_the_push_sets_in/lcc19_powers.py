"""LCC19, third program: with which power of the time is each field NOT smooth at a moment at which the push changes its layers? A MEASUREMENT, NO PROOF.

It follows the worlds of lcc19_later.py from such a moment (time 0) both ways and forms E(s) = D(4s) - 16 D(s) with D(s) = f(s) + f(-s) - 2 f(0).
A smooth field has D(s) = a s^2 + ... and E falls like s^4. A part c |s|^p, on one side or on both, leaves c s^p (4^p - 16) in E, so that E tells p
where that part is above the noise. What is printed is the largest E over all heights, at s = T/4096, T/1024, T/256, T/64 with T = 0.02, and the powers
between neighbours. In kind 4 the helper's spreading has no value at time 0; there the difference between the two sides is taken instead.
The method is tried first on made-up fields with known powers, a smooth one among them: these lines can fail, and then the program stops.
Limits: those of lcc19_later.py (constant threshold, one world of each kind, one number of heights); numbers E below about 1e-12 are noise; and a part
c s^2 on one side only is not seen, because 4^2 = 16.
Run: python3 -I lcc19_powers.py. It needs lcc19_later.py and lcc19_switch.py beside it and LCC18's lcc18_world.py where lcc19_switch.py looks for it."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcc19_later import *
S = [T / 4096, T / 1024, T / 256, T / 64, T / 16]


def told_by(D):
    E = [np.abs(D[i + 1] - 16 * D[i]).max() for i in range(len(D) - 1)]; return E, powers(E)


def try_method():
    """known answers first: c max(s, 0)^p beside a smooth part, and the smooth part alone (E falls like s^4, down to the noise)"""
    ok = True
    for p in (0.5, 1.0, 1.5, 2.5, None):
        f = lambda s: np.array([1 + 0.3 * s - 2 * s**2 + s**3 + 3 * s**4 + (0.01 * max(s, 0.0)**p if p else 0)]); E, q = told_by([f(s) + f(-s) - 2 * f(0.0) for s in S])
        good = abs(q[-1] - p) < 0.05 if p else max(E) < 1e-8; ok &= bool(good)
        print(f"{'PASS' if good else 'FAIL'}  made-up field, {f'power {p}' if p else 'smooth'}: E {show(E)}, powers {show(q, '.2f')}")
    return ok


def measure(kind, M):
    kw, sk = LUMPS if kind in (2, 4) else ONE_KIND
    if kind in (1, 3): sk = {**sk, "m": tuple((a, ((1, e, p),)) for a, e, p in sk["m"])}
    if kind == 4: W, st, z, level, _ = stretch_world(M, sk, kw)
    else: W, st, z, level = at_moment(kind, M, sk, kw)
    grows = (level(W, ahead(W, st, z, 1e-4)) - level(W, ahead(W, st, z, -1e-4))) / 2e-4; old = -1 if grows > 0 else 1; side = {}
    for sg in (1, -1):
        W.inv = None; s, q, a, side[sg] = st, z, 0, []
        for t in S: s, q = move(W, s, q, a, t**0.5, 4, 2, sg); a = t**0.5; side[sg].append({**told(W, s, q), "helper's spreading": spreading(W, s, q, rate_b(W, s, q, t / 40))})
    b1, b2 = (ahead(W, st, z, old * j * STEP0)["b"] for j in (1, 2)); f0 = {**told(W, st, z), "helper's spreading": spreading(W, st, z, old * (4 * b1 - 3 * z["b"] - b2) / 2 / STEP0)}
    print(f"\nKIND {kind}, {KINDS[kind]}, {M} heights")
    for n in f0:
        if kind == 4 and n == "helper's spreading": d = [np.abs(a[n] - b[n]).max() for a, b in zip(side[1], side[-1])]; print(f"      {n}: from side to side {show(d)}, powers {show(powers(d), '.2f')}"); continue
        E, q = told_by([a[n] + b[n] - 2 * f0[n] for a, b in zip(side[1], side[-1])]); print(f"      {n}: E {show(E)}, powers {show(q, '.2f')}")
    sys.stdout.flush()


if __name__ == "__main__":
    print(__doc__.split("\nRun:")[0] + "\n")
    if not try_method(): sys.exit("the method fails on fields with known powers: nothing is measured")
    for k, M in ((1, 32), (2, 32), (3, 32), (4, 64)): measure(k, M)
