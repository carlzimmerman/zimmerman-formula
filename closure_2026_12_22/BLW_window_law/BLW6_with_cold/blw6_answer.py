#!/usr/bin/env python3
"""BLW6, check of an assumption (post hoc, DEPARTURES.md): how the halo answers to its galaxy under form B, against the formula the rows use.   nice -n 10 python3 -W ignore -B blw6_answer.py -> blw6_answer.out
As OVL1's attack D4: the halo starts in balance with ordinary matter spread like the cold part (1/5.41 of it), the ordinary matter then sinks to a point in the middle over 1.5 Gyr while the window pull on the cold part is switched on with it, then 10 crossing times at 10 kpc. Mass inside a radius over the start; Newton twin beside it. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from blw6_lib import *
OUT = []; GYR = 3.15576e16; NS = 4000; SP = 600
def P(s=""): print(s, flush=True); OUT.append(str(s))
RR = np.array([10., 20., 30., 60.])
def run(Mb, foot, seed=4):
    M = m200(Mb); c, R2 = par(M, 0.); rng = np.random.default_rng(seed); Mc = X5 / (1 + X5) * M; p = (np.arange(NS) + .5) / NS; x = np.geomspace(1e-4, 1, 4000); r = np.interp(p, mn(x * c) / mn(c), x) * R2; mp = Mc / NS; soft = .5
    rg = np.geomspace(.3, 12 * R2, 700); mix = lambda q: coldin(M, q, 0.) / X5; gN = lambda q: GK * (mix(q) + coldin(M, q, 0.)) * q / (q * q + soft ** 2) ** 1.5; rho = np.where(rg < R2, 1 / ((rg / R2 * c) * (1 + rg / R2 * c) ** 2), 0); I = rho * gN(rg) * rg; s2 = np.concatenate([np.cumsum((.5 * (I[1:] + I[:-1]) * np.diff(np.log(rg)))[::-1])[::-1], [0]]) / np.maximum(rho, 1e-300) * KPC
    s = np.sqrt(np.interp(r, rg, s2)); v = rng.normal(size=(NS, 3)) * s[:, None]; v *= np.minimum(1, 1.7 * np.sqrt(3) * s / np.linalg.norm(v, axis=1))[:, None]; X = np.stack([r, 0 * r], 1); V = np.stack([v[:, 0], np.hypot(v[:, 1], v[:, 2])], 1)
    tc = 2 * math.pi * 10 * KPC / math.sqrt(float(GK * (Mb + coldin(M, 10., 0.)) / 100) * 10 * KPC); dt = tc / SP; n0 = 12 * SP; xc = None; n1 = int(1.5 * GYR / dt); n2 = 10 * SP; f_ = np.geomspace(.6, 3 * R2, 26); ed = np.geomspace(.3, 6 * R2, 61); mid = np.sqrt(ed[1:] * ed[:-1]); H = []; Mm = X5 ** -1 * Mc
    for i in range(n0 + n1 + n2 + 1):
        q = np.hypot(X[:, 0], X[:, 1]); o = np.sort(q); sink = min(max((i - n0) / n1, 0), 1); H.append(np.searchsorted(o, RR) / NS)
        if foot and sink > 0 and (i % 40 == 0 or xc is None): h = np.histogram(q, np.concatenate([[0], ed[1:]]))[0] * mp; xc = Round(f_, point=Mb, cs=mid, cm=h, nR=60, nm=10).pull("B", 0, foot)[1]
        enc = sink * Mb + (1 - sink) * mix(q) + mp * (np.searchsorted(o, q) + .5); acc = GK * enc * q / (q * q + soft ** 2) ** 1.5 + (sink * np.interp(np.log(q), np.log(f_), xc) if foot and sink > 0 else 0); A_ = -(acc / np.maximum(q, 1e-9))[:, None] * X
        if i: V += .5 * dt * A_
        V += .5 * dt * A_; X = X + dt * V / KPC
    H = np.array(H); return H[-3 * SP:].mean(0) / H[n0 - 3 * SP:n0].mean(0)
P("BLW6: the halo's answer under form B, no switch. Mass inside 10, 20, 30, 60 kpc over the start. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
def mass(Mb):
    OUT = []; P = lambda s: OUT.append(s)
    M = m200(Mb); b, c = GK * Mb / RR ** 2, GK * coldin(M, RR, 0.) / RR ** 2; sh = shells(M, 0.); P(f"{Mb:.0e} Newton twin {run(Mb, None).round(2).tolist()}; formula {answer(b + c, c).round(2).tolist()}")
    for f in FEET: y = b + c + Round(RR, point=Mb, cs=sh[0], cm=sh[1]).pull("B", 0, f)[1]; P(f"[{f}] {Mb:.0e} form B {run(Mb, f).round(2).tolist()}; formula used in the rows {answer(y, c).round(2).tolist()}")
    return OUT
from multiprocessing import get_context
with get_context("fork").Pool(3) as pool:
    for o in pool.map(mass, (1e9, 1e10, 6e10)): [P(x) for x in o]
open(os.path.join(HERE, "blw6_answer.out"), "w").write("\n".join(OUT) + "\n")
