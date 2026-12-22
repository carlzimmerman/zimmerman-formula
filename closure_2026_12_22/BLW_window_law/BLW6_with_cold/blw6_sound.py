#!/usr/bin/env python3
"""BLW6 part 5: is the joined energy sound?   nice -n 10 python3 -W ignore -B blw6_sound.py [MUTATE] -> blw6_sound[_MUTATE].out, .json
1 does the cold halo hold together where the law wins: round shells with angular momentum, settled for 10 crossing times under Newton's pull, then moved under the cold part's window pull w_c (ordinary matter fixed): 5 crossing times at 10 kpc to settle, then 20 more; a Newton twin beside it. Line (OVL1's D4, which is graded after settling): mass inside 10 and 30 kpc steady within 15 per cent, last against first of the 20. The change on settling is printed.
2 does a galaxy stay in its halo: pull back on ordinary matter when the halo is moved sideways, from the energy. Line (D3): largest pull above 3e-12 m/s^2.
MUTATE: the cold part feels nothing from balls where the law wins and nothing of itself (form C's rule put into B): the halo must fail, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
_m = "MUTATE" in __import__("sys").argv[1:]; import sys; sys.argv = sys.argv[:1]
from blw6_lib import *
import json
OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
GYR = 3.15576e16; NS = 4000; SP = 600                 # shells; steps per crossing time at 10 kpc
P(f"BLW6 soundness{' MUTATE' if _m else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("one field: every pull is an explicit integral over balls, so each arrangement of matter has exactly one field and there is no second state to fall into; w is convex in (b, c) for B and C, not for A (midpoint test in blw6_check)")
P("\n== 1. The cold halo under its own pull: mass inside 10 and 30 kpc under w_c: what settling changes (over the Newton twin), then last over first of 20 crossing times")
def run(Mb, form, D, foot, start=None, nstep=25 * SP, seed=4):
    """start = (X, V) of a settled halo; returns the mass inside 10 and 30 kpc at every step, the end state, the crossing time"""
    M = m200(Mb); c, R2 = par(M, 0.); rng = np.random.default_rng(seed); Mc = X5 / (1 + X5) * M; p = (np.arange(NS) + .5) / NS; x = np.geomspace(1e-4, 1, 4000); r = np.interp(p, mn(x * c) / mn(c), x) * R2; mp = Mc / NS
    rg = np.geomspace(.3, 12 * R2, 700); soft = .5; gN = lambda q: GK * (Mb + coldin(M, q, 0.)) * q / (q * q + soft ** 2) ** 1.5; rho = np.where(rg < R2, 1 / ((rg / R2 * c) * (1 + rg / R2 * c) ** 2), 0); I = rho * gN(rg) * rg; s2 = np.concatenate([np.cumsum((.5 * (I[1:] + I[:-1]) * np.diff(np.log(rg)))[::-1])[::-1], [0]]) / np.maximum(rho, 1e-300) * KPC      # Jeans, m^2/s^2
    s = np.sqrt(np.interp(r, rg, s2)); v = rng.normal(size=(NS, 3)) * s[:, None]; esc = 1.7 * np.sqrt(3) * s; n_ = np.linalg.norm(v, axis=1); v *= np.minimum(1, esc / n_)[:, None]; X = np.stack([r, 0 * r], 1); V = np.stack([v[:, 0], np.hypot(v[:, 1], v[:, 2])], 1)
    tc = 2 * math.pi * 10 * KPC / math.sqrt(float(gN(np.array(10.))) * 10 * KPC); dt = tc / SP; f_ = np.geomspace(.6, 3 * R2, 26); ed = np.geomspace(.3, 6 * R2, 61); mid = np.sqrt(ed[1:] * ed[:-1]); hist = np.zeros((nstep + 1, 2))
    if start: X, V = start[0].copy(), start[1].copy()
    for i in range(nstep + 1):
        q = np.hypot(X[:, 0], X[:, 1]); o = np.sort(q); m = np.array([(q < 10).sum(), (q < 30).sum()]) / NS
        if i % 40 == 0 and form:
            h = np.histogram(q, np.concatenate([[0], ed[1:]]))[0] * mp; S = Round(f_, point=Mb, cs=mid, cm=h, nR=60, nm=10); xc = S.pull(form, D, foot)[1]
            if _m: a0 = A0[foot]; k = S.k / a0; ub, uc = k * S.mb, k * S.mc; xc = a0 * (S.w * np.where(e(ub) > uc, -(ub + uc), 0)).sum((1, 2))
        hist[i] = m
        enc = Mb + mp * (np.searchsorted(o, q) + .5); acc = GK * enc * q / (q * q + soft ** 2) ** 1.5 + (np.interp(np.log(q), np.log(f_), xc) if form else 0); A_ = -(acc / np.maximum(q, 1e-9))[:, None] * X
        if i: V += .5 * dt * A_ * 1
        if i == nstep: break
        V += .5 * dt * A_; X = X + dt * V / KPC
    return hist, (X, V), tc / GYR
CASES = [("B", 0), ("B", 200), ("C", 0)] if not _m else [("B", 0)]; HOLD = {}
def mass(Mb):
    HOLD, RES, OUT = {}, {}, []; P = lambda s="": OUT.append(str(s))
    pre = run(Mb, None, 0, None, None, 10 * SP); t0 = run(Mb, None, 0, None, pre[1]); sm = lambda h: np.array([np.convolve(h[:, j], np.ones(SP) / SP, "valid") for j in (0, 1)]).T; ref = sm(t0[0]); drift = ref[-1] / ref[0]; P(f"{Mb:.0e} Newton twin after settling: part of the halo inside {ref[0].round(4).tolist()} at the start, {ref[-1].round(4).tolist()} after 25 crossing times of {t0[2]:.2f} Gyr"); RES[f"shell|{Mb:.0e}|Newton"] = drift.tolist()
    for f in FEET:
        for F, D in CASES: q = sm(run(Mb, F, D, f, pre[1])[0]); st = lambda v, a: v[a:a + 3 * SP].mean(0); set_ = st(q, 5 * SP) / st(ref, 5 * SP); r_ = st(q, len(q) - 3 * SP) / st(q, 5 * SP); w_ = (abs(q / ref - 1) > .15).any(1); first = float((np.argmax(w_) + SP / 2) * t0[2] / SP) if w_.any() else None; ok = bool((abs(r_ - 1) <= .15).all()); HOLD[f, F, D] = HOLD.get((f, F, D), True) and ok; RES[f"shell|{f}|{Mb:.0e}|{F} D {D}"] = set_.tolist() + r_.tolist() + [first]; P(f"[{f}] {Mb:.0e} {F} D {D or 'none'}: settling changes the mass inside 10 and 30 kpc by {set_.round(3).tolist()}{'' if first is None else f' (15 per cent off the twin after {first:.2f} Gyr)'}; then last over first {r_.round(3).tolist()} -> {'HOLDS' if ok else 'DRIFTS'}")
    return HOLD, RES, OUT
from multiprocessing import get_context
with get_context("fork").Pool(3) as pool:
    for h_, r_, o_ in pool.map(mass, (1e9, 1e10, 6e10) if not _m else (1e10,)):
        RES.update(r_); [P(x) for x in o_]
        for k_, v_ in h_.items(): HOLD[k_] = HOLD.get(k_, True) and v_
if _m: bad = not HOLD["canonical", "B", 0]; P(f"MUTATE: the halo {'comes apart, the word changed' if bad else 'still holds'}"); open(os.path.join(HERE, "blw6_sound_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
P("\n== 2. Pull back on the galaxy when its halo is moved sideways by d (kpc), 1e-12 m/s^2; ordinary matter a ball of gas and stars of half-mass radius 0.015 R200")
rho_ = np.concatenate([[0], np.geomspace(.3, 1500, 70)]); 
def off(Mb, form, D, foot, ds):
    M = m200(Mb); R2 = par(M, 0.)[1]; a = .015 * R2 / 1.3; x = np.geomspace(.02, 40, 61) * a; bm = np.diff(np.where(np.arange(61) == 0, 0, Mb * x ** 3 / (x * x + a * a) ** 1.5)); bs = np.sqrt(x[1:] * x[:-1]); cs, cm = shells(M, 0., 60); cs = np.maximum(cs, .3); a0 = A0[foot]; t, w = gl[24]; U = np.zeros(len(ds)); Fn = np.zeros(len(ds))
    Rg = np.geomspace(1., 60 * R2 if not D else 8 * R2, 44); dl = math.log(Rg[1] / Rg[0]); s = np.geomspace(.3, 60 * R2 if not D else 8 * R2, 64); ds_ = math.log(s[1] / s[0]); C = s[:, None]; tb = np.zeros((len(Rg), len(s))); lc = np.concatenate([[1e-3], np.geomspace(.2, 90 * R2, 150)])
    for i, R in enumerate(Rg):
        vol = 4 * math.pi / 3 * RHOB0 * R ** 3; k = GK / R ** 2 / a0; mb = Round._sum(bs, bm, s, np.array([R])) + vol; tc = Round._sum(cs, cm, lc, np.array([R]))
        for j, d in enumerate(ds): c_ = np.sqrt(s[:, None] ** 2 + d * d - 2 * s[:, None] * d * t); mc = np.interp(c_, lc, tc) + X5 * vol; Wx = wx(form, k * mb[:, None], k * mc, k * D * vol); U[j] += dl * (2 * math.pi * ds_ * s ** 3 * (Wx * w).sum(1)).sum()
    # a = (a0^2 / (pi G Mb)) dU/dd ; lengths kpc -> m; Newton's pull of the halo on the compact galaxy beside it
    ac = a0 ** 2 / (math.pi * G * Mb * MSUN) * np.gradient(U, ds) * KPC ** 2; q = np.array(ds); Nw = np.array([(GK * bm * np.array([_shell(M, b_, d) for b_ in bs])).sum() / Mb for d in ds]); return Nw, Nw - ac
def _shell(M, b, d):
    """mean pull along the offset on a thin shell b of ordinary matter at distance d from the halo's centre, over G"""
    t, w = gl[24]; r = np.sqrt(d * d + b * b + 2 * b * d * t); return float((w / 2 * coldin(M, r, 0.) / r ** 2 * (d + b * t) / r).sum())
ds = np.array([0., .25, .5, 1, 2, 3, 5, 7, 10, 14, 20.]); STAY = {}
for Mb in (1e9, 1e10, 6e10):
    for f in FEET:
        for F, D in (("B", 0), ("B", 200), ("C", 0)): Nw, a = off(Mb, F, D, f, ds); STAY[f, F, D] = STAY.get((f, F, D), True) and a.max() > 3e-12; RES[f"stay|{f}|{Mb:.0e}|{F} D {D}"] = a.tolist(); P(f"[{f}] {Mb:.0e} {F} D {D or 'none'}: d {ds.tolist()}: Newton {(Nw * 1e12).round(1).tolist()}, here {(a * 1e12).round(1).tolist()} -> {'STAYS' if a.max() > 3e-12 else 'NOT HELD'}")
P("\nWords: " + "; ".join(f"[{f}] {F} D {D or 'none'}: halo {'HOLDS' if HOLD[f, F, D] else 'CHANGES'}" + (f", galaxy {'STAYS' if STAY[f, F, D] else 'NOT HELD'}" if (f, F, D) in STAY else "") for f in FEET for F, D in CASES))
json.dump(RES, open(os.path.join(HERE, "blw6_sound.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "blw6_sound.out"), "w").write("\n".join(OUT) + "\n")
