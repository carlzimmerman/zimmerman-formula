#!/usr/bin/env python3
"""OWH17, added at 07:04 on 1 January 2027, after the freeze, no vote: does the push of many galaxies keep loose charge below the threshold when things move?
    nice -n 10 python3 -B owh17_shells.py canonical|alt   -> owh17_shells_<footing>.out
Crude on purpose. Loose charge = round shells, each with its own turning. The rest of the cluster is fixed: 4.5e14 Msun within 1 Mpc, growing as r to 2 Mpc. N galaxies (settled calm charge 5e10 to 5e12 Msun) stand still at random places within 1 Mpc.
A shell feels the cluster, the loose charge inside it, and the mean push on its sphere, which by Gauss's theorem is the mean of a0 x W's slope with D_0 there. What is round cannot show F3's drawing apart, nor what the galaxies get back.
f = loose pull over threshold. Units Mpc, Gyr, Msun.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, owh17_law as L
HERE = os.path.dirname(os.path.abspath(__file__)); FOOT = sys.argv[1]; a0 = L.FOOT[FOOT]; MPC, GYR, MS = 3.0856776e22, 3.15576e16, 1.98892e30; A0 = a0 * GYR ** 2 / MPC; G = 6.6743e-11 * MS * GYR ** 2 / MPC ** 3; FT = A0 * L.D0 / G; LG = []
FG = np.unique(np.concatenate([np.linspace(0, .8, 17), np.linspace(.8, .96, 17), np.linspace(.96, 1.03, 36), np.linspace(1.03, 1.3, 10), np.linspace(1.3, 4, 10), [6, 10, 20, 60]])); RG = np.geomspace(.03, 8, 26); Q = np.linspace(.2, 2, 37); AT = [2, 6, 10, 16, 26, 36]
def say(s=""): LG.append(s); print(s, flush=True)


def table(N, seed):
    """mean outward push in a0 on a sphere of radius r, loose pull f x threshold, 200 directions"""
    if N == 0: return np.tile(L.E(FG * L.D0), (len(RG), 1))
    r = np.random.default_rng(7); u = r.normal(size=(200, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; r = np.random.default_rng(seed); v = r.normal(size=(N, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; g = v * r.random(N)[:, None] ** (1 / 3); M = 10 ** r.uniform(np.log10(5e10), np.log10(5e12), N); P = np.zeros((len(RG), len(FG)))
    for i, R in enumerate(RG):
        d = g[None] - R * u[:, None]; q = np.linalg.norm(d, axis=-1); rt = np.sqrt(G * M / (A0 * L.D0)); K = d / q[..., None] * (G * M / A0 / np.maximum(q, .3 * rt) ** 2)[..., None]; Ku = (K * u[:, None]).sum(-1); K2 = (K * K).sum(-1)
        for j, f in enumerate(FG): A = f * L.D0; T = np.sqrt(np.maximum(A * A - 2 * A * Ku + K2, 1e-300)); P[i, j] = (1 - N) * L.E(np.array([A]))[0] + (L.E(T) / T * (A - Ku)).sum(1).mean()
    return P


class Look:
    def __init__(s, P): s.P, s.a, s.b = P, np.log(RG[0]), np.log(RG[1] / RG[0])
    def __call__(s, f, r):
        x = np.clip((np.log(r) - s.a) / s.b, 0, len(RG) - 1.000001); i = x.astype(int); w = x - i; f = np.clip(f, 0, FG[-1]); j = np.clip(np.searchsorted(FG, f, side="right") - 1, 0, len(FG) - 2); v = (f - FG[j]) / (FG[j + 1] - FG[j]); P = s.P
        return (1 - w) * ((1 - v) * P[i, j] + v * P[i, j + 1]) + w * ((1 - v) * P[i + 1, j] + v * P[i + 1, j + 1])


def Mb(r): return 4.5e14 * np.minimum(r, 2.) * r / (r + .05)
RR = np.geomspace(.01, 30, 6000); gb = G * Mb(RR) / RR ** 2; PB = np.concatenate([[0], np.cumsum(.5 * (gb[1:] + gb[:-1]) * np.diff(RR))])


def run(kind, N, seed=0, n=2000, dt=5e-4, push=True):
    P = table(N, seed); p = Look(P) if push else None; C = Look(np.concatenate([np.zeros((len(RG), 1)), np.cumsum(.5 * (P[:, 1:] + P[:, :-1]) * np.diff(FG) * L.D0, 1)], 1))
    if kind == "falls in": T, rg = 10., np.random.default_rng(1); r = (.5 ** 3 + (np.arange(n) + .5) / n * (8. ** 3 - .5 ** 3)) ** (1 / 3); l = r * rg.uniform(.1, .5, n) * np.sqrt(G * Mb(r) / r); v = np.zeros(n); mass = lambda t: 9e14 / n
    else: T, rg = 12., np.random.default_rng(3); r = 2.5 * np.sqrt((np.arange(n) + .5) / n); sg = np.sqrt(G * Mb(1.) / 2); v = sg * rg.normal(size=n); l = r * sg * np.hypot(rg.normal(size=n), rg.normal(size=n)); mass = lambda t: .5 * 4.97e13 * 6.25 / n * (1 + 5 * min(1, max(0, (t - 2) / 10)))
    def acc(r, m):
        o = np.argsort(r); M = np.empty(n); M[o] = (np.arange(n) + .5) * m; a = l * l / r ** 3 - G * (Mb(r) + M) / r ** 2
        return (a + A0 * p(M / (FT * r * r), r) if push else a), M
    def energy(r, v, M, m):
        e = m * np.sum(.5 * v * v + .5 * (l / r) ** 2 + np.interp(r, RR, PB)) - G * m * np.sum(M / r)
        if push: q = np.geomspace(.03, 12, 8000); w = C(m * np.searchsorted(np.sort(r), q) / (FT * q * q), q) * q * q; e += A0 ** 2 / G * np.sum(.5 * (w[1:] + w[:-1]) * np.diff(q))
        return e
    a, M = acc(r, mass(0)); E0 = energy(r, v, M, mass(0)); dr = 0.; F, tm, t, k = [], [], 0., 0
    while t < T - 1e-9:
        v += .5 * dt * a; r = r + dt * v; c = r < .01; r = np.where(c, .02 - r, r); v = np.where(c, -v, v); t += dt; a, M = acc(r, mass(t)); v += .5 * dt * a; k += 1
        if k % 25 == 0: F.append(mass(t) * np.searchsorted(np.sort(r), Q) / (FT * Q * Q)); tm.append(t)
        if k % 1000 == 0 and kind == "falls in": dr = max(dr, abs(energy(r, v, M, mass(t)) - E0) / (mass(t) * np.sum(.5 * v * v + .5 * (l / r) ** 2)))
    F, tm = np.array(F), np.array(tm); w = int(round(.25 / (25 * dt))); S = np.array([F[max(0, i - w):i + 1].mean(0) for i in range(len(F))]); first = ", ".join("%.1f" % tm[(S[:, j] > 1).argmax()] if (S[:, j] > 1).any() else "never" for j in (6, 16, 26))
    say("  %-36s f at 0.3, 0.5, 0.7, 1, 1.5, 2 Mpc after %s. First above 1 at 0.5, 1, 1.5 Mpc: %s%s" % (("no push" if not push else "loose charge's push alone" if N == 0 else "%d galaxies, draw %d" % (N, seed + 1)) + ("" if n == 2000 else ", %d shells" % n), "; ".join("%g Gyr: %s" % (z, " ".join("%.2f" % x for x in F[(tm > z - .5) & (tm <= z)].mean(0)[AT])) for z in ((4, 6, 8, 9.5) if kind == "falls in" else (4, 6, 9, 12))), first, "; energy kept to %.0e of the motion's" % dr if kind == "falls in" else ""))


if __name__ == "__main__":
    say("OWH17 shells, %s, no vote. %s\nThreshold: loose charge within r of %.3g Msun x (r/Mpc)^2. 2,000 shells, steps of 0.5 Myr, where nothing else is said. f = loose pull over threshold, mean over half a Gyr; first times in Gyr, mean over a quarter" % (FOOT, L.END, FT))
    say("\n1. Grows slowly: random motion as in the cluster (1,000 km/s each way), amount times 6 between 2 and 12 Gyr"); run("slow", 0, push=False); run("slow", 0); run("slow", 10); run("slow", 100); run("slow", 100, 1); run("slow", 100, n=4000, dt=2.5e-4); run("slow", 100, n=8000, dt=2.5e-4)
    say("\n2. Falls in: 9e14 Msun from rest between 0.5 and 8 Mpc, little turning"); run("falls in", 0, push=False); run("falls in", 0); run("falls in", 100); run("falls in", 100, 1)
    say("\n" + L.END); open(os.path.join(HERE, "owh17_shells_%s.out" % FOOT), "w").write("\n".join(LG) + "\n")
