"""LCC19, second program: worlds of flat sheets, followed both ways in time from a moment at which the push changes its layers.

THIS IS A CHECK BY NUMBERS AND NO PROOF. It asks how the fields pass such a moment. Four kinds of moment:
  1 out of silence: before it the push acts nowhere, after it in thin layers;
  2 a further layer springs up while the push already acts elsewhere;
  3 a peak of the flux passes the second corner of the push's rule;
  4 a whole stretch of heights reaches the threshold at once, while the push acts elsewhere.
Each world is started exactly at the moment (time 0) and followed to the times T/256, T/64, T/16, T/4 after it and before it, T = 0.02.
"Apart" is the largest difference between the two sides at the same distance in time. A power near 1 means that the field closes up: it
does not jump, and its slope in time stays bounded; a larger power means that it closes up faster still.
What is put in and what is asked. Both sides start from one state at time 0: how matter lies and moves, the wave and its beat, and the
growth of the slice. That these come to the same from both sides is put in. Asked is what the slice's own equations then make of them:
lengths, clock's rate, push, flux, even numbers, k_ij, and all slopes along the height.
The pass lines stand in one block of the program. They were set before its first run, with the numbers of an earlier trial known.
TWO THINGS WERE CHANGED AFTER THE FIRST RUN, in which 110 lines passed and 4 failed, all in kind 1; its output is kept as
lcc19_later_FIRST_RUN.out. (a) Lines A asked for a power between 0.9 and 1.1; the potential came out of silence with 1.5, which is faster
than asked, and failed. They now ask for at least 0.9. (b) The value at time 0 of the rate of b was read with the step 2e-5; the error of
that reading falls with the square of the step and was as large as what line C of kind 1 looks at. The step is now 5e-6.
Limits. The threshold is held constant in time here; in the theory it reads the mean charge. The fields kap, Q, Z-vector and Xi of the
theory are not computed (the Q and Z in this code are numbers of the flat world, not those fields). There is one world of each kind.
Kinds 1 to 3 are run at 32 and at 48 heights, kind 4 only at 64: nothing is said about how kind 4 changes with the grid.

Run: python3 -I lcc19_later.py [turn | kick | off]. It needs lcc19_switch.py beside it and LCC18's lcc18_world.py where lcc19_switch.py looks for it.
Wrong runs, in which named lines must fail (kinds 1 to 3 at 32 heights only, and kind 4):
  turn  after the moment the beat Z of the wave is -Z. The slices tie the shape to Z times the slope of the wave, so that a bare turn
        would make the shape jump too. Here the wave's shape is therefore the same at all heights at the moment: only k_ij jumps.
  kick  after the moment the momenta of the second kind of matter are 5 per cent larger, and the balance condition is restored.
  off   the threshold is 1 per cent higher than at the moment, so that nothing happens at time 0.
Python 3 and numpy. The times used go to the error output, so that the output itself is always the same."""
import os, sys, time
from math import erf
for v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(v, "2")
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcc19_switch import Across, move, step, balance, cases, G, PI

T = 0.02
TIMES = [T / 256, T / 64, T / 16, T / 4]
# THE PASS LINES. Powers are read at the two shortest pairs of times.
CLOSES = 0.9                 # A: least power with which each field closes up (first run: between 0.9 and 1.1)
STEP0 = 5e-6                 # B and C: the step with which the rate of b at time 0 is read (first run: 2e-5)
RATE_BOUND = 0.05            # B: the rate of b changes at a pace near 1 and T/4 is 0.005: about five to ten times what is expected
SMOOTH_ABOVE = 0.8           # C, kind 1: power of the part of the helper's spreading that is not smooth
NOT_GROWING = 1.5            # C, kind 1: change over time at the shortest time, against the largest at the longer ones
ROOT = (0.4, 0.6)            # C, kinds 2 and 3: like the root of the time
JUMP_BELOW = 0.15            # C, kind 4: a jump does not get smaller
AT_LEVEL = 1e-9              # D, kinds 1 to 3: distance of the peak from its level at time 0
ON_STRETCH = 1e-6            # D, kind 4: distance of the stretch from the threshold at time 0

KINDS = {1: "out of silence", 2: "a further layer", 3: "second corner", 4: "a whole stretch"}
MUST_FAIL = {"": [], "turn": [(k, "A k_ij") for k in KINDS], "kick": [(k, "A speeds") for k in KINDS],
             "off": [(k, d) for k in KINDS for d in ("D level", "D new")] + [(2, "C spreading"), (3, "C spreading")]}
MUST_PASS = {"turn": [(k, "A shape") for k in KINDS]}

# the world used for kinds 2 and 4: matter in lumps, so that the flux has several peaks of different height
LUMPS = (dict(A=2.0, a0=0.4, eps=0.5, f=(0.0, 1.0)),
         dict(m=((0.3, ((1, 0.8, 0.0),)), (0.7, ((1, 0.35, 0.0), (2, 0.55, 0.5)))), w=((0.3, 0.3), (0.9, 1.2)), rough=0.3, S=0.2, tilt=0.05,
              wave=((1, 0.06, 0.7), (2, 0.03, 2.0)), beat=((1, 0.25, 2.2), (2, 0.2, 0.4))))
ONE_KIND = cases["one kind has calm charge"]


class Later(Across):
    """the slice of the first program, which also keeps the flux on the fine grid"""
    def slice(s, st, u=None):
        z = super().slice(st, u); z["pf"] = (z["P0"] + s.I @ z["pot"]) / np.exp(s.I @ z["B"])**2; return z


def signed(W, z): return z["pf"] * 4 * PI * G / W.a0 / W.th                # the flux over the threshold
def second_corner(W): return 1 + W.eps / (1 - W.th)


def tops(W, z):
    """heights of the peaks and troughs of the flux over the threshold, highest first (a parabola through three points), and their places"""
    q = np.abs(signed(W, z)); a, c = np.roll(q, 1), np.roll(q, -1); i = np.where((q > a) & (q >= c))[0]
    h = q[i] + (a[i] - c[i])**2 / (8 * (2 * q[i] - a[i] - c[i])); o = np.argsort(-h); return h[o], i[o]


def balanced(W, st):
    """shift the momenta of the second kind of matter so that the balance condition holds"""
    m = st["m"][1]; return {**st, "w": [st["w"][0], st["w"][1] - balance(W, st) / (4 * PI * G * m.sum() * W.dq)]}


def begin(W, sk):
    """a world at time 0"""
    c = 2 * PI / W.A; some = lambda x, a: sum(q * np.cos(n * c * x + p) for n, q, p in a)
    m = [a * (1 + sum(e * np.cos(n * c * W.q + p) for n, e, p in h)) for a, h in sk["m"]]; w = [-d * np.sin(c * W.q + p) for d, p in sk["w"]]
    return balanced(W, dict(r=1 + sk["rough"] * np.cos(c * W.x + 0.3), X=[W.q, W.q], w=w, m=m, k=3.0, S=sk["S"], z=sk["tilt"] + some(W.x, sk["wave"]), Z=some(W.x, sk["beat"])))


def at_moment(kind, M, sk, kw):
    """kinds 1 to 3: the threshold is set so that time 0 is the moment. Gives the world, its state, its slice and the level that is zero there"""
    W = Later(M, th=0.99, **kw); st = begin(W, sk); z = W.slice(st); W.th *= z["full"]
    if kind == 1: return W, st, W.slice(st, z["u"]), lambda W, z: z["full"] - 1
    third = lambda W, z: (lambda h: h[2] if len(h) > 2 else 0)(tops(W, z)[0]) - 1
    level = third if kind == 2 else lambda W, z: tops(W, z)[0][0] - second_corner(W); lo, hi = 0.05 * W.th, 0.99999 * W.th
    for _ in range(50):
        W.th = (lo + hi) / 2; W.inv = None; z = W.slice(st, z["u"]); lo, hi = (W.th, hi) if level(W, z) > 0 else (lo, W.th)
    W.inv = None; return W, st, W.slice(st, z["u"]), level


def hill(x, a, b, w, A):
    """1 between a and b, 0 elsewhere, with edges of width w, round the box"""
    E = np.vectorize(erf); return sum((E((x - a + n * A) / w) - E((x - b + n * A) / w)) / 2 for n in (-1, 0, 1))


def stretch_world(M, sk, kw, th=0.08, edge=0.07):
    """kind 4: the flux is prescribed (a stretch at the threshold, a hill above it, a trough below minus the threshold); the calm matter that makes it is found"""
    W = Later(M, th=th, **kw); st = begin(W, sk); K = th * W.a0 / (4 * PI * G); x = W.x
    flux = lambda d: hill(x, 1.05, 1.85, edge, W.A) + 1.35 * hill(x, 2.0, 2.2, 0.09, W.A) - (1 + d) * 1.15 * hill(x, 0.55, 0.85, 0.09, W.A)
    def settle(d, z, st):
        for i in range(60):
            b, v = (z["b"], z["v"]) if z else (np.ones(M), st["r"]); P = K * flux(d) * b**2; dP = W.D @ P; m = W.at(W.q) @ (1.4 * np.max(dP / v) * v - dP)
            old = st["m"][1]; st = balanced(W, {**st, "m": [st["m"][0], m]}); W.inv = None if i < 3 else W.inv; z = W.slice(st, z["u"] if z else None)
            if i > 3 and np.abs(m - old).max() < 1e-12: break
        return st, z, np.mean(z["P0"] + z["pot"] - K * flux(d) * z["b"]**2) / K
    d0, d1 = 0.3, 0.35; st, z, e0 = settle(d0, None, st); st, z, e1 = settle(d1, z, st)
    for _ in range(12):                                                  # the depth of the trough is set so that the flux has the wanted free number
        d0, e0, d1 = d1, e1, d1 - e1 * (d1 - d0) / (e1 - e0); st, z, e1 = settle(d1, z, st)
        if abs(e1) < 1e-12: break
    xf = np.arange(W.Mf) * W.A / W.Mf; mid = (xf > 1.35) & (xf < 1.55); return W, st, z, lambda W, z: signed(W, z)[mid].mean() - 1, mid


def told(W, st, z):
    """the twelve fields that are compared"""
    r, b, N, psi, k, Q, Z, D = st["r"], z["b"], z["N"], st["z"], st["k"], z["Q"], st["Z"], W.D
    h = [(r * b)**2, (b * np.exp(psi))**2, (b * np.exp(-psi))**2]; m = [k / 3 + 2 * Q / b**3, k / 3 + (Z - Q) / b**3, k / 3 - (Z + Q) / b**3]; bend = [a * c for a, c in zip(h, m)]
    f = {"clock's rate": [N], "its slope": [D @ N], "shape": h, "its slopes": [D @ q for q in h], "its second slopes": [D @ D @ q for q in h], "k_ij": bend,
         "slopes of k_ij": [D @ q for q in bend], "potential": [z["Y"]], "flux": [z["p"] / (r * b)], "even numbers": [np.array([z["nu"]])], "places": st["X"], "speeds": W.rates(st, z)["X"]}
    return {n: np.concatenate(v) for n, v in f.items()}


def ahead(W, st, z, h): return W.slice(step(st, W.rates(st, z), h), z["u"])
def rate_b(W, st, z, h): return (ahead(W, st, z, h)["b"] - ahead(W, st, z, -h)["b"]) / 2 / h
def spreading(W, st, z, bt): return st["r"] * z["b"]**3 * (bt / z["b"] - z["N"] * (st["k"] / 3 - z["Q"] / z["b"]**3))      # the slope of the helper along the height
def powers(d):
    with np.errstate(all="ignore"): return [float(np.log(b / a) / np.log(4)) for a, b in zip(d, d[1:])]
def show(v, f=".1e"): return " ".join(format(float(x), f) for x in v)
def between(p, lo, hi): return all(lo < x < hi for x in p[:2])           # the two shortest pairs; a power that is no number fails


def new_places(kind, W, z0, mid):
    """a rule that gives the share of heights on which the new thing goes on: the layer, the stretch, or the part of the rule past the second corner"""
    if kind == 3: return lambda z: np.mean(np.abs(signed(W, z)) > second_corner(W))
    here = np.ones(W.Mf, bool) if kind == 1 else mid
    if kind == 2:                                                        # only the hill around the new peak, down to its feet
        q = np.abs(signed(W, z0)); i = tops(W, z0)[1][2]; here = np.zeros(W.Mf, bool); here[i] = True
        for s in (1, -1):
            j = i
            while q[(j + s) % W.Mf] < q[j % W.Mf]: j += s; here[j % W.Mf] = True
    return lambda z: np.mean((z["g"] != 0) & here)


def run(kind, M, wrong, lines):
    t0 = time.time(); kw, sk = LUMPS if kind in (2, 4) else ONE_KIND; mid = None
    if kind in (1, 3): sk = {**sk, "m": tuple((a, ((1, e, p),)) for a, e, p in sk["m"])}
    if wrong == "turn": sk = {**sk, "wave": ((1, 0.0, 0.0),)}
    if kind == 4: W, st, z, level, mid = stretch_world(M, sk, kw)
    else: W, st, z, level = at_moment(kind, M, sk, kw)
    new = new_places(kind, W, z, mid)
    if wrong == "off": W.th *= 1.01; W.inv = None; z = W.slice(st, z["u"])
    print(f"\nKIND {kind}, {KINDS[kind]}, {M} heights: threshold {W.th:.4f}, peaks of the flux over it {show(tops(W, z)[0][:4], '.4f')}, second corner at {second_corner(W):.4f}")
    def line(name, ok, say): lines.append((kind, M, name, bool(ok))); print(f"{'PASS' if ok else 'FAIL'}  {name}: {say}")

    grows = (level(W, ahead(W, st, z, 1e-4)) - level(W, ahead(W, st, z, -1e-4))) / 2e-4; old = -1 if grows > 0 else 1        # old: the side without the new thing
    side = {}
    for sg in (1, -1):
        s = st
        if sg == 1 and wrong == "turn": s = {**st, "Z": -st["Z"]}
        if sg == 1 and wrong == "kick": s = balanced(W, {**st, "w": [st["w"][0], 1.05 * st["w"][1]]})
        W.inv = None; q, a, side[sg] = z, 0, []
        for t in TIMES: s, q = move(W, s, q, a, t**0.5, 4, 2, sg); a = t**0.5; side[sg].append((s, q, told(W, s, q), rate_b(W, s, q, t / 40)))
    pairs = list(zip(side[1], side[-1]))

    # D: is time 0 really such a moment?
    if kind == 4: e = signed(W, z)[mid] - 1; line("D level", np.abs(e).max() < ON_STRETCH, f"on the middle of the stretch the flux over the threshold, less 1, is {e.min():.1e} to {e.max():.1e}")
    else: line("D level", abs(level(W, z)) < AT_LEVEL, f"at time 0 the peak is {abs(level(W, z)):.0e} from its level; it moves with {grows:.2f} per unit of time")
    has, no = ([new(x[1]) for x in side[s]] for s in (-old, old)); acts = [[np.mean(x[1]["g"] != 0) for x in side[s]] for s in (1, -1)]
    line("D new", min(has) > 0 and max(no) == 0, f"share of heights with the new thing: one side {show(has, '.4f')}, other side {show(no, '.4f')} (the push acts in all on {show(acts[0], '.3f')} after, {show(acts[1], '.3f')} before)")

    # A: do the fields close up?
    for n in pairs[0][0][2]:
        d = [np.abs(p[2][n] - m[2][n]).max() for p, m in pairs]; p = powers(d); line("A " + n, between(p, CLOSES, np.inf), f"apart {show(d)}, powers {show(p, '.2f')}")

    # B: the rate of b, against its value at time 0, which is read from the side without the new thing
    h = STEP0; b1, b2 = (ahead(W, st, z, old * j * h)["b"] for j in (1, 2)); b0 = old * (4 * b1 - 3 * z["b"] - b2) / 2 / h; l0 = spreading(W, st, z, b0)
    d = [np.abs(p[3] - m[3]).max() for p, m in pairs]; e = [max(np.abs(x[3] - b0).max() for x in pm) for pm in pairs]
    line("B rate of b", max(d + e) < RATE_BOUND, f"from side to side it changes by {show(d)}, against its value at time 0 (at most {np.abs(b0).max():.2f}) by {show(e)}; bound {RATE_BOUND}")

    # C: the helper's spreading
    L = {s: [spreading(W, x[0], x[1], x[3]) for x in side[s]] for s in side}
    if kind == 4: d = [np.abs(a - b).max() for a, b in zip(L[1], L[-1])]; p = powers(d); line("C spreading", between(p, -np.inf, JUMP_BELOW), f"apart {show(d)}, powers {show(p, '.2f')}")
    else:
        d = [np.abs(a + b - 2 * l0).max() for a, b in zip(L[1], L[-1])]; p = powers(d)
        line("C spreading", between(p, *(ROOT if kind > 1 else (SMOOTH_ABOVE, np.inf))), f"the part that is not smooth is {show(d)}, powers {show(p, '.2f')}")
        y = [[np.abs(a - l0).max() / t for a, t in zip(L[s], TIMES)] for s in (-old, old)]; say = f"change over time, one side {show(y[0])}, other side {show(y[1])}"
        if kind == 1: line("C change over time", all(v[0] <= NOT_GROWING * max(v[1:]) for v in y), say)
        else: print("      " + say)
    sys.stdout.flush(); print(f"kind {kind}, {M} heights: {time.time() - t0:.0f} s", file=sys.stderr, flush=True)


def end(wrong, lines):
    bad = [(k, M, n) for k, M, n, ok in lines if not ok]; print(f"\n{len(lines) - len(bad)} lines pass, {len(bad)} fail." + (" Failed:" if bad else ""))
    for k, M in sorted({(k, M) for k, M, n in bad}): print(f"  kind {k}, {M} heights: " + "; ".join(n for q, m, n in bad if (q, m) == (k, M)))
    good = lambda k, *names: all(ok for q, M, n, ok in lines if q == k and n.startswith(names))
    if wrong:
        lost = [f"kind {k} {n}" for k, n in MUST_FAIL[wrong] if any(ok for q, M, m, ok in lines if (q, m) == (k, n))]
        broke = [f"kind {k} {n}" for k, n in MUST_PASS.get(wrong, []) if not all(ok for q, M, m, ok in lines if (q, m) == (k, n))]
        print(f"WRONG RUN '{wrong}': " + ("every line that must fail did fail." if not lost else "THESE LINES SHOULD HAVE FAILED AND DID NOT: " + "; ".join(lost)))
        if wrong in MUST_PASS: print("The shape still passes, as it must." if not broke else "THESE LINES SHOULD HAVE PASSED AND DID NOT: " + "; ".join(broke))
        return
    print("\nWhat these worlds show, by numbers and not by proof (only where the lines it rests on passed):")
    root = "does not jump; its part that is not smooth falls like the root of the time"; how = {1: "changes over time at a rate that does not grow near the moment", 2: root, 3: root, 4: "jumps"}
    for k, name in KINDS.items():
        for what, need in (("all twelve fields close up, and the rate of b stays bounded", ("A", "B", "D")), ("the helper's spreading " + how[k], ("C", "D"))):
            print(f"  kind {k}, {name}: " + (what + "." if good(k, *need) else f"nothing is concluded on '{what}': a line it rests on failed."))


if __name__ == "__main__":
    wrong = sys.argv[1] if len(sys.argv) > 1 else ""
    if wrong not in MUST_FAIL: sys.exit("use: python3 -I lcc19_later.py [turn | kick | off]")
    print(__doc__.split("\n\nRun:")[0]); print(f"\n{'WRONG RUN: ' + wrong if wrong else 'THE RIGHT RUN'}"); lines = []
    for kind, M in [(k, M) for k in (1, 2, 3) for M in ((32,) if wrong else (32, 48))] + [(4, 64)]: run(kind, M, wrong, lines)
    end(wrong, lines)
