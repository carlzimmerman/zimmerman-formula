#!/usr/bin/env python3
"""STA1, claims S2 (count), S3 and the known answers and sabotages on patches (FROZEN_CRITERIA.md 70d4f8c8d9): the full action, all ten parts of the metric, clock, push, calm, free and ordinary matter.
  python3 -B sta1_patch.py main | small | record | sabotage   -> sta1_patch_<which>.out
main: gate G8's 72 patches and formula 3; small: angles 1, 5, 89, waves of 100 kpc (lam = 1e-9 and 0: sta1_rest.py, DEPARTURES.md D3); record: the same program on the action on record, must be ill; sabotage: lam < 0, half the new term, its wrong sign.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np, mpmath as mp, sympy as sp
import sta1_action as A; from sta1_action import E, Q
U = (E.C_ / E.KPC) ** 2; AGE = 13.8e9; PULLS, ANG, WAVES = (.0805, .1, .3, 1., 10., 100.), (0, 45, 80), (10, 1); NM = [n for n in E.NAMES if n[-1] != "2"]; RC, RS = 3e6, 1e6; MM = {}
yr = lambda o: 1 / np.sqrt(-o * U) / E.YR
def formula(v):
    g = lambda s: mp.mpf(v[s].p) / v[s].q; k, S, C = g(E.k), g(E.sn), g(E.cs); return ((k * C) ** 2 + g(E.p0) / (g(E.s0) * g(E.K)) * (k * S) ** 2) * (1 + g(E.lam) * k ** 2 / (8 * mp.pi * g(E.p0) * g(E.s0) * S ** 2))
def one(job):
    """all motions of a patch: matter (|omega^2| below half k^2), gravity waves, the rest with the sign of its energy"""
    c, ft, x, an, wl, lam = job; M = MM[c]; kk = 2 * mp.pi / wl; v = E.patch(E.FOOT[ft], x, RC, RS, 0, lam, 0, an, kk); deg = 16 if c == 1 and an == 0 else 18
    r, still = E.roots(M, v, deg); im = max([float(abs(z.imag / z.real)) for z in r if abs(z) > 0] + [0]); r = [z.real for z in r]
    mat = [z for z in r if abs(z) < .5 * kk ** 2]; gw = [z for z in r if abs(z / kk ** 2 - 1) < 1e-3]; ex = [z for z in r if z not in mat and z not in gw]; four = 4 * mp.pi * (RC + RS) * E.GM
    Kt = np.sin(np.radians(an)) ** 2; g = lambda s: mp.mpf(v[s].p) / v[s].q; Kd = g(E.K) * (1 - Kt) + g(E.p0) / g(E.s0) * Kt; B = mp.matrix([[4 * mp.pi * RC * E.GM, 4 * mp.pi * RC * E.GM], [4 * mp.pi * RS * E.GM, 4 * mp.pi * RS * E.GM]]); B[0, 0] -= RC * E.GM / Kd; tr, de = B[0, 0] + B[1, 1], B[0, 0] * B[1, 1] - B[0, 1] * B[1, 0]; d = mp.sqrt(tr * tr / 4 - de); slow = sorted([-(tr / 2 + d), -(tr / 2 - d)]); mat = sorted(z for z in mat if abs(z) > 1e-9 * four)
    e = [(float(z), float(z * U), 0 if z <= 0 else int(mp.sign(E.energy(M, v, mp.sqrt(z)))), float(formula(v) / z) if an else 0) for z in ex]
    return dict(job=job, n=len(r) + still, gw=len(gw), ex=e, im=im, mat=[float(z / four) for z in mat], slow=[float(z / four) for z in slow], k2=float(kk ** 2))
LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
def prep(cs):
    for c in cs: MM[c] = E.matrix(A.action(c), NM)
def start(m): MM.update(m)
def run(jobs):
    with Pool(2, start, (MM,)) as p: return p.map(one, jobs, chunksize=2)
def tell(r):
    c, ft, x, an, wl, lam = r["job"]; w = "; ".join(("grows by e in %.3g yr" % yr(z[0]) if z[0] < 0 else "rings at %.4g k^2, energy %s" % (z[0] / r["k2"], "+" if z[2] > 0 else "-")) + (", formula/program %.6f" % z[3] if an and c == 1 else "") for z in r["ex"]) or "none"
    say("  %-9s pull %-7g angle %-3g wave %-4g lam %-6g motions %d, gravity waves %d; extra: %s; matter %s, slow limit %s" % (ft, x, an, wl, lam, r["n"], r["gw"], w, ", ".join("%.5f" % m for m in r["mat"]), ", ".join("%.5f" % m for m in r["slow"])))
def ill(r): return any((z[0] < 0 and yr(z[0]) < AGE) or z[2] < 0 for z in r["ex"])
def matter_as_slow(r): return len(r["mat"]) == len(r["slow"]) and max(abs(a / b - 1) for a, b in zip(r["mat"], r["slow"]))
def main(which):
    F = ("canonical", "alt")
    if which == "main":
        prep([1]); rnd = {E.G: 1, sp.pi: E.PI, E.s0: Q(2, 7), E.p0: Q(3, 11), E.K: Q(5, 13), E.F0: Q(1, 17), E.nu: Q(2, 19), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: Q(5, 29), E.k: Q(7, 3), E.ca: 0}; full = E.matrix(A.action(1), E.NAMES); off = E.matrix(A.action(1), E.OFF)
        for lam in (Q(1, 1000), 0):
            c = [E.count(full, {**rnd, E.lam: lam, E.sn: S, E.cs: C})[0] - 11 for S, C in ((0, 1), (Q(5, 13), Q(12, 13)), (Q(12, 13), Q(5, 13)), (1, 0))]; n0 = E.count(off, {**rnd, E.lam: lam, E.sn: Q(5, 13), E.cs: Q(12, 13), E.s0: 0, E.p0: 0, E.F0: 0})[0]; ok("COUNT lam = %s" % lam, n0 == 11 and c[1:] == [1, 1, 1] and c[0] == 0, "push off %s motions (two gravity waves, three for each of three kinds of matter); push on, extra at 0, 23, 67, 90 degrees: %s" % (n0, c))
        res = run([(1, ft, x, an, wl, 1e-3) for ft in F for x in PULLS for an in ANG for wl in WAVES])
    elif which == "small": prep([1]); res = run([(1, ft, x, an, wl, lam) for ft in F for x in (.0805, .3, 10.) for an, wl, lam in ((1, 10, 1e-3), (5, 10, 1e-3), (89, 10, 1e-3), (45, 100, 1e-3), (1, 100, 1e-3), (89, 100, 1e-3))])
    elif which == "record": prep([0]); res = run([(0, ft, x, an, wl, 1e-3) for ft in F for x in PULLS for an in ANG for wl in WAVES])
    else: prep([1, .5, -1]); res = run([(c, ft, x, an, wl, lam) for ft in F for c, lam in ((1, -1e-3), (.5, 1e-3), (-1, 1e-3)) for x in (.1, .3, 10.) for an in (0, 45, 80) for wl in (10, 1)])
    for r in res: tell(r)
    im = max(r["im"] for r in res); say("largest imaginary part of an omega^2, relative: %.1e" % im)
    if which in ("main", "small"):
        for ft in F:
            q = [r for r in res if r["job"][1] == ft]; ok("S3 %s, health" % ft, not any(ill(r) for r in q) and all(len(r["ex"]) == (0 if r["job"][3] == 0 else 1) and r["gw"] == 2 for r in q), "%d patches: %d with a growing or negative-energy extra motion" % (len(q), sum(ill(r) for r in q)))
            d = max(matter_as_slow(r) for r in q); ok("S3 %s, matter" % ft, d < 1e-3, "matter moves as in the slow limit to %.1e" % d)
            g = [abs(r["ex"][0][3] - 1) for r in q if r["ex"] and r["job"][5] == 1e-3]; ok("S3 %s, formula 3" % ft, max(g) < .01, "worst %.1e at lam = 0.001" % max(g))
    elif which == "record":
        for ft in F: q = [r for r in res if r["job"][1] == ft]; ok("KNOWN ANSWER %s" % ft, sum(ill(r) for r in q) == 36, "the action on record grows on %d of 36" % sum(ill(r) for r in q))
        o = [r["ex"][0][1] for r in res if r["job"] == (0, "canonical", .3, 45, 10, 1e-3)][0]; ok("KNOWN ANSWER rate", abs(o / -1.8113e-10 - 1) < 1e-3, "omega^2 = %.5g per s^2, EWG1 -1.8113e-10" % o)
    else:
        for c, lam, nm in ((1, -1e-3, "lam = -0.001"), (.5, 1e-3, "new term at half strength"), (-1, 1e-3, "new term with the wrong sign")):
            q = [r for r in res if r["job"][0] == c and r["job"][5] == lam]; b = sum(ill(r) for r in q); g = [r for r in q if r["job"][3]]; ok("SABOTAGE %s" % nm, 3 * b >= len(q), "seen: ill on %d of %d patches, %d of %d away from the flux's own line" % (b, len(q), sum(ill(r) for r in g), len(g)))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: STA1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(A.HERE, "sta1_patch_%s.out" % which), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1]))
