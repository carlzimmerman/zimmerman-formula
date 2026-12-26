"""PLG1, after the reading, no vote: SPARC's discs ask for a larger a0 than the 60 radio discs most like each of them in star mass and gas mass, read at the same ring (table 8 of the reader's program). How wrong would speeds or star masses have to be to close that difference?
    nice -n 5 python3 -B -W ignore plg1_after_howmuch.py       writes plg1_after_howmuch.out
Uses the functions of READER/one_scale.py. READER/REPORT.md gives 13 per cent and about 0.3 dex from a straight line; here the shift is put in and a0 read again.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "READER"))
import numpy as np, one_scale as O
OUT = []
def say(s): print(s, flush=True); OUT.append(s)
H = 67.4; fw = O.H_OLD["wide"] / H; W = O.WD; J = np.flatnonzero(W["rad"]); lw = 2 * math.log10(fw); rw = W["r"] * fw
P = np.stack([W["ms"][J] + lw, W["hi"][J] + lw], 1); g = np.arange(-11.8, -8.6, .01)
def a0(y, gn): return float(np.interp(0, -np.median(y[:, None] - O.law(gn[:, None], g[None]), 0), g))
for name, D in (("SPARC", O.SP), ("63 others", O.OT)):
    E, N = [], []
    for q in D:
        f = 1. if q["H"] is None else O.H_OLD[q["H"]] / H; ring = .55 * 10 ** (.506 * q["hi"] - 3.293) * f; r = q["r"] * f; o = np.argsort(r); r = r[o]
        if not r[0] * .8 <= ring <= r[-1] * 1.25: continue
        t = np.array([q["x"] + 2 * math.log10(f), q["hi"] + 2 * math.log10(f)]); d = np.hypot(*(P - t).T); j = np.argsort(d)[:60]
        if d[j].max() > .4: continue
        ring = min(max(ring, r[0]), r[-1]); E.append((ring, np.interp(ring, r, q["own"][o] * f), np.interp(ring, r, q["V"][o]))); N.append(J[j])
    r, b, V = np.array(E).T; n = np.concatenate(N); target = a0(2 * np.log10(V) - np.log10(r), b / r)
    def like(dv=0., dm=0.): own = O.wide_own(W, dm) * fw; return a0(2 * (W["lv"][n] + dv) - np.log10(rw[n]), own[n] / rw[n])
    base = like(); say(f"{name}: {len(r)} discs ask for {10 ** target:.3e}, their look-alikes for {10 ** base:.3e}, difference {target - base:+.3f} dex")
    s = np.arange(0, .121, .004); v = float(np.interp(target, [like(dv=x) for x in s], s)); say(f"   closed by speeds of the look-alikes {v:.3f} dex higher, {100 * (10 ** v - 1):.0f} per cent (or the discs' own {100 * (1 - 10 ** -v):.0f} per cent lower)")
    s = np.arange(0, .81, .02); say(f"   or by star masses of the look-alikes {float(np.interp(target, [like(dm=-x) for x in s], s)):.2f} dex lower")
    s = np.arange(0, .61, .02); say(f"   or by {float(np.interp(-base, [-a0(2 * np.log10(V) - np.log10(r), b / r * 10 ** x) for x in s], s)):.2f} dex more ordinary matter, stars and gas alike, in the discs themselves")
say("Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "plg1_after_howmuch.out"), "w").write("\n".join(OUT) + "\n")
