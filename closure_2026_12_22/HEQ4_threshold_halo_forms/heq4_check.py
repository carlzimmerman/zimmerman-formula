#!/usr/bin/env python3
"""HEQ4 known answers 1 to 3 and 5a (section 5). python3 -B heq4_check.py -> heq4_check.out.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from heq4_lib import *

OUT, BAD = [], 0


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def ck(ok, s):
    global BAD
    BAD += not ok
    P(("PASS " if ok else "FAIL ") + s)


one = lambda t: 1.


def still(foot, M, share, n=360, eps=.003, y0=Y0, D0=None):
    """halo at rest that holds share times the law's charge inside the let-go radius: on the law inside, at the limit outside; the eps term counted"""
    R, D0 = edge(M, foot, y0), y0 / (1 + y0)
    r = np.geomspace(.05, 60 * R, 200001)
    x = gb(M, r) / A0[foot]
    g = law(x)
    for _ in range(60):  # flux(E) = E - x at rest, E = pull
        E = x + np.maximum(D0, g / (1 + g)) + eps * g
        g = E
    q = (g - x) * A0[foot] * r * r / G
    Q = share * law_charge(M, foot, R)
    k = q <= Q
    w = np.linspace(0, 1, n + 1)[1:] ** 1.5
    qb = np.interp(w, np.linspace(0, 1, 2), [q[0], q[k][-1]])
    return Run(foot, M, np.interp(qb, q, r), np.diff(np.append(0, qb)), one, one, y0=y0, eps=eps), R


P("HEQ4 known answers")
for push in (1., .9):
    P(f"\n1. A halo at rest, 5 Gyr{'' if push == 1 else '; SABOTAGE: push 10 per cent lower, must break'}")
    res = []
    for f in A0:
        for M in MS:
            for share in (1., 3.):
                s, R = still(f, M, share)
                s.p.push = push
                rr = np.unique(np.concatenate([np.geomspace(2., R, 40), [R / 4, R / 2]]))
                S0 = s.sample(rr, 0)
                s.go(0, 4.5 / TU)
                S = [s.sample(rr, 0)]
                for k in range(25):
                    s.go(0, .02 / TU)
                    S.append(s.sample(rr, 0))
                S = np.array(S)
                rh, F_, L, A, x = verdict(S, rr, R, M, f)
                i = rr < R * .98
                dg, dv = np.abs(S[:, 3][:, i] / S0[3][i] - 1).max(), S[:, 1][:, i].max()
                ok = dg < .02 and dv < .02 and F_ and L
                res.append(ok)
                P(f"  {'ok ' if ok else 'off'} {f} {M:.0e} charge {share:g}: pull inside R moves {dg:.4f}, speed over circular {dv:.4f}, FORMS {F_}, ON THE LAW {L}, A {A:.3f}, outermost shell {s.R[-1] / R:.2f} R")
    ck(all(res) if push == 1 else not any(res), f"{sum(res)} of {len(res)} stay")

P("\n2. No push: dust ball and seed")
no = lambda t: 1e12
M = 1e10
for tc in (1.5, 6.):
    s, t = history("canonical", M, no, (tc, .3, "dense", 3.), n1=300, spread=0)
    s.Tw[:] = 0
    i, a = s.p.nreg - 1, None
    grid = np.linspace(t, 1.2 * tc / TU, 4000)
    for tt in grid[1:]:
        s.go(t, tt)
        t = tt
        if s.v[i] <= 0:
            a = t
            break
    ck(a is not None and abs(a * TU / tc - 1) < .005, f"ball meant to turn round at {tc} Gyr turns at {a * TU:.4f}")
zi = 200.
ti = t_of_z(zi)
Ms = 1e8
q = np.geomspace(1e-3 * Ms, 3e4 * Ms, 900)
R = (3 * q * (1 + RAT) / RAT / (4 * math.pi * RHO0 * (1 + zi) ** 3)) ** (1 / 3)
s = Run("canonical", Ms, R, np.diff(np.append(0, q)), no, one, ratio=RAT, lam=H0 ** 2 * OL, v=Hz(zi) * R, tab=(.5 * ti, T0), expand=1)
s.p.ah = .01
t, tr = ti, []
for tt in np.geomspace(.05 / TU, 2.5 / TU, 25):
    s.go(t, tt)
    t = tt
    k = np.flatnonzero(s.v > 0)
    j = k[0] if len(k) else 0
    while j + 1 < len(s.v) and (s.v[j + 1:] < 0).any():
        j = j + 1 + np.flatnonzero(s.v[j + 1:] < 0)[-1] + 1
    f = s.v[j - 1] / (s.v[j - 1] - s.v[j])
    tr.append((t, s.R[j - 1] + f * (s.R[j] - s.R[j - 1])))
tr = np.array(tr)
u = tr[:, 0] * TU > .3
p = np.polyfit(np.log(tr[u, 0]), np.log(tr[u, 1]), 1)[0]
ck(abs(p - 8 / 9) < .02, f"turnaround radius round a seed grows as t^{p:.3f} (textbook 0.889)")

P("\n3. Energy in a box without expansion: a cold cloud falls onto a galaxy, sticks, and settles")
for D0, tag in ((None, "limit 0.115"), (.5, "limit 0.5"), (1.5, "limit 1.5, a wall")):
    M, R0 = 1e10, 60.
    n = 500
    q = 5 * M * np.linspace(0, 1, n + 1)[1:] ** 2
    R = R0 * (q / q[-1]) ** (1 / 2.5)
    s = Run("canonical", M, R, np.diff(np.append(0, q)), one, one, D0=D0, cdt=.1, dtmax=.5)
    b = s.b

    def energy(s):
        K = .5 * (b * s.v ** 2).sum()
        W = -(G * (s.q) * b / s.R).sum() - (b * G * M / (s.R + s.p.ah)).sum()
        return K, W, L_.field_energy(C.byref(s.p), s.R, s.q, s.D0, 8)
    E0, ex, t = energy(s), 0, 0
    for tt in np.linspace(0, 3 / TU, 61)[1:]:
        s.go(t, tt)
        t = tt
        E = energy(s)
        ex = max(ex, E[0] + s.lost.sum() * (E[0] < 0), E[0])
        miss = abs(sum(E) + s.lost.sum() - sum(E0))
    big = max(ex, s.lost.sum())
    ck(miss / big < .02, f"{tag}: energy exchanged {big:.3e}, lost by sticking {s.lost.sum():.3e}, sum off by {miss / big:.4f} of it")
P(f"\nchecks failed: {BAD or 'none'}")
open(os.path.join(HERE, "heq4_check.out"), "w").write("\n".join(OUT) + "\n")
