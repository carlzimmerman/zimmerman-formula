"""LCC18: moments that H1, H2 and H4 do not reach across. BY NUMBERS, in a small model; written after the proofs, found by a reader.
The push's rule (LCC1) bends at two sizes of the flux: at the threshold D0, where the push sets in, and at 1 + eps/(1 - D0) thresholds, where max(D0, E/(1 + E)) changes over. `Motion` asks for a clock's rate with two continuous slopes, in time too.
By hand: the clock's condition holds the push's term H = pull times flux less energy, whose slope jumps at each bend. Where the flux passes a bend with a slope along the height, that does no harm: the edges of the push may move. Where a peak or a trough of the flux comes to a bend at a time 0, two places at which it passes the bend run together or part, and second slopes in time grow without end beside that time, like 1/sqrt(|time|).
At the threshold this means: a stretch of heights in which the push acts dies out (a peak sinks through it) or splits in two (a trough sinks through it). Run backward it springs up, or two join.
The case that matters most: a push that is silent everywhere before a moment and acts after it. While it is silent the flux is told by the charge only up to one number, which is free. It sets in when half of what lies between the flux's highest peak and its lowest trough reaches the threshold, at both of them at once.
THE MODEL: heights on a circle; the flux is P0 + s f, s sinks with time; P0 is told by the pull summed round the circle, which is zero, as in the action; the clock's rate n by n'' = n + H. For the peak f has two peaks of unlike height and the LOWER one sinks through the bend, the higher one stays above; for the trough f has a double peak and the trough in it sinks through. For the silent push s grows with time, and n is zero before.
Printed: second differences in time of P0 and of n at two heights, for steps 1e-3, 1e-4, 1e-5. By hand they are a fixed number plus one that grows like 1/sqrt(step). So from one step to the next they rise by an amount which itself grows by the root of 10, 3.16. At the control, where neither a peak nor a trough is near a bend, they do not rise.
It proves nothing. Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. Run: python3 -B lcc18_bends.py"""
import numpy as np
from scipy.optimize import brentq

w = lambda x, t: 1 + 0.2 * np.cos(x + 0.3) + 0.1 * t * np.sin(x)                                       # the weight in the sum round the circle
grid = np.linspace(0, 2 * np.pi, 2001); node, weight = np.polynomial.legendre.leggauss(40)


class Flux:
    """a shape of the flux along the height; turn: its peaks and troughs, always at the same places; at: the value at the one that comes to the bend"""
    def __init__(s, f, df, pick): s.f, s.turn = f, [brentq(df, a, b, xtol=1e-15) for a, b in zip(grid, grid[1:]) if df(a) * df(b) < 0]; s.at = pick(sorted(f(np.array(s.turn))))


SHAPES = {"a peak": Flux(lambda x: 0.35 * np.sin(x) + np.sin(2 * x + 0.4), lambda x: 0.35 * np.cos(x) + 2 * np.cos(2 * x + 0.4), lambda v: v[-2]),
          "a trough": Flux(lambda x: np.sin(x) + 0.35 * np.sin(3 * x + 0.1), lambda x: np.cos(x) + 1.05 * np.cos(3 * x + 0.1), lambda v: v[-3])}


def rule(D, th, eps):
    """the push's rule: pull and energy for the flux D, a0 = 1; both odd and even in D"""
    d = np.abs(D); e1 = th / (1 - th); b = 1 + eps - d
    E = np.where(d <= th, 0, np.where(d <= th + eps * e1, (d - th) / eps, (-b + np.sqrt(b * b + 4 * eps * d)) / (2 * eps)))
    W = E * d - np.where(E <= e1, th * E + eps * E**2 / 2, th * e1 + eps * E**2 / 2 + E - np.log1p(E) - e1 + np.log1p(e1))
    return np.sign(D) * E, W


def total(g, F, D, th, eps, more=()):
    """sum round the circle of g, piece by piece between all places at which the flux D passes a bend"""
    ends = [0] + F.turn + [2 * np.pi]; cut = set(ends) | set(more)
    for a, b in zip(ends, ends[1:]):
        for lev in (th, -th, th + eps * th / (1 - th), -th - eps * th / (1 - th)):
            if (D(a) - lev) * (D(b) - lev) < 0: cut.add(brentq(lambda x: D(x) - lev, a, b, xtol=1e-15, rtol=1e-14))
    c = np.array(sorted(cut)); m, h = (c[1:] + c[:-1]) / 2, (c[1:] - c[:-1]) / 2
    return sum((g(m + h * q) * h).sum() * k for q, k in zip(node, weight))


def world(F, s, t, th, eps):
    """P0 and the clock's rate at two heights"""
    P0 = brentq(lambda P: total(lambda x: w(x, t) * rule(P + s * F.f(x), th, eps)[0], F, lambda x: P + s * F.f(x), th, eps), -s, s, xtol=1e-16, rtol=1e-15); D = lambda x: P0 + s * F.f(x)
    H = lambda x: rule(D(x), th, eps)[0] * D(x) - rule(D(x), th, eps)[1]
    return np.array([P0] + [-total(lambda y: np.cosh(np.pi - np.abs(y - a)) / (2 * np.sinh(np.pi)) * H(y), F, D, th, eps, (a,)) for a in (1.0, 4.0)])


bad = 0
for th, eps in ((0.05, 0.5), (0.1, 1.0)):
    second = 1 + eps / (1 - th)
    for what, F in SHAPES.items():
        v = F.f(np.array(F.turn)); s = 2 * th / (v.max() - v.min())
        p, q, r = (world(F, s * (1 + h), h, th, eps)[1:] / h**2 for h in (1e-3, 1e-4, 1e-5)); rise = (r - q) / (q - p); ok = np.all(np.abs(rise - np.sqrt(10)) < 0.2); bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  D0 = {th}, eps = {eps}, silent before, acting after (flux with {what}): second differences of the clock's rate at two heights {', '.join(f'{u[0]:.3g}' for u in (p, q, r))} and {', '.join(f'{u[1]:.3g}' for u in (p, q, r))}; the rise grows by " + ", ".join(f"{u:.2f}" for u in rise))
    for what, F in SHAPES.items():
        for name, size, most in (("the threshold", 1.0, False), (f"the second bend ({second:.2f} thresholds)", second, False), ("half way between, the control", (1 + second) / 2, True)):
            s = size * th / F.at
            for _ in range(80): s = (size * th - world(F, s, 0, th, eps)[0]) / F.at                      # just at the bend at the time 0
            p, q, r = ((lambda a, b, c: (a - 2 * b + c) / h**2)(*(world(F, s * (1 - t), t, th, eps) for t in (-h, 0, h))) for h in (1e-3, 1e-4, 1e-5))
            rise = (r - q) / (q - p); ok = np.all(np.abs(r - p) < 1e-2 * np.abs(p)) if most else np.all(np.abs(rise - np.sqrt(10)) < 0.2); bad += not ok
            print(f"{'PASS' if ok else 'FAIL'}  D0 = {th}, eps = {eps}, {what} at {name}: second differences of the flux's number {', '.join(f'{u[0]:.4g}' for u in (p, q, r))}; of the clock's rate at two heights {', '.join(f'{u[1]:.3g}' for u in (p, q, r))} and {', '.join(f'{u[2]:.3g}' for u in (p, q, r))}; " + ("no rise" if most else "the rise grows by " + ", ".join(f"{u:.2f}" for u in rise)))
print("ALL PASS" if not bad else f"{bad} FAIL")
