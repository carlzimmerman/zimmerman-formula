#!/usr/bin/env python3
"""OWH12, claims A2 and A3, known answers and sabotages (i) and (ii): plane ripples on patches, the full action (FROZEN_CRITERIA.md 651ca0416e).
  python3 -B owh12_patch.py known | g8 | angles | wall | two | clock   -> owh12_patch_<which>.out
known: STA1's push and no push, A2, the counts; g8: gate G8's 72 patches; angles: 1, 5, 89 degrees, 100 kpc, lam 0.001 and 1e-9; wall: inside OWH10's wall, own pull and free flux (sabotage i); two: two kinds in one place; clock: the coupling without the clock's rate (sabotage ii).
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
import random
import owh12_action as O; from owh12_action import E, Q, sp, mp, KIND
MM, LG, bad = {}, [], []; U = (E.C_ / E.KPC) ** 2; AGE = 13.8e9; FT = ("canonical", "alt")
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def names(dusts, kinds, free=False): return [n for n in E.NAMES if n in ("a", "b", "d", "al", "Bx", "By", "Bz") or (n == "u" and free) or (n[0] in "XYZ" and int(n[1]) < dusts) or (n[0] in "ux" and len(n) == 2 and not free and int(n[1]) < kinds)]
def prep(w):
    L0 = O.bare()
    if "own" in w: MM["own"] = E.matrix(sp.expand(L0 + O.kind(0)), names(2, 1))
    if "two" in w: MM["two"] = E.matrix(sp.expand(L0 + O.kind(0) + O.kind(1)), names(3, 2))
    if "clock" in w: MM["clock"] = E.matrix(sp.expand(L0 + O.kind(0, c=0)), names(2, 1))
    if "free" in w: MM["free"] = E.matrix(O.STA1, names(2, 0, True))
    if "even" in w: MM["even"] = E.matrix(sp.expand(L0 + O.kind(0, even=True)), names(2, 1))
    if "off" in w: MM["off"] = E.matrix(L0, names(2, 0))
def start(m): MM.update(m)
def one(job):
    m, tag, v, kinds, dusts = job; M = MM[m]; n = int(E.count(M, v)[0] * 2); r, still = E.roots(M, v, n); g = lambda s: mp.mpf(v[s].p) / v[s].q; kk = g(E.k); four = 4 * mp.pi * sum(g(x) for x in E.rho)
    im = max([float(abs(mp.im(x) / mp.re(x))) for x in r if abs(x) > 0] + [0]); r = [mp.re(x) for x in r]; gw = [x for x in r if abs(x / kk ** 2 - 1) < 1e-3]; mat = sorted([x for x in r if abs(x) < .5 * kk ** 2 and abs(x) > 1e-9 * four], key=float); ex = [x for x in r if abs(x) >= .5 * kk ** 2 and x not in gw]
    e = [(float(x / kk ** 2), 0 if x <= 0 else int(mp.sign(E.energy(M, v, mp.sqrt(x)))), float(1 / mp.sqrt(-x * U) / E.YR) if x < 0 else 0) for x in ex]; s = [x for x in O.slow(v, kinds) if abs(x) > 1e-9 * four]                                       # a motion that stands still counts on neither side
    return dict(m=m, tag=tag, extra=n // 2 - 2 - 3 * dusts, gw=len(gw), ex=e, mat=[float(x / four) for x in mat], slow=[float(x / four) for x in s], im=im)
def run(jobs):
    with Pool(3, start, (MM,)) as p: return p.map(one, jobs, chunksize=2)
def off(r): return max([abs(a / b - 1) for a, b in zip(r["mat"], r["slow"])] + [0]) if len(r["mat"]) == len(r["slow"]) else 9.
def ill(r): return any((x[0] < 0 and x[2] < AGE) or x[1] < 0 for x in r["ex"])
def tell(r): say("  %-5s %-62s extra %d, gravity waves %d%s; matter %s, slow limit %s" % (r["m"], r["tag"], r["extra"], r["gw"], "".join("; it %s" % ("grows by e in %.3g yr" % x[2] if x[0] < 0 else "rings at %.4g k^2, energy %s" % (x[0], "+" if x[1] > 0 else "-")) for x in r["ex"]), ", ".join("%.6g" % x for x in r["mat"]), ", ".join("%.6g" % x for x in r["slow"])))
def verdict(name, q): ok(name, all(r["extra"] == 0 and r["gw"] == 2 and not r["ex"] and off(r) < 1e-3 for r in q), "%d patches: %d with an extra motion; matter as in the slow limit to %.1e" % (len(q), sum(r["extra"] != 0 or bool(r["ex"]) for r in q), max(off(r) for r in q)))
PULLS = (.0805, .1, .3, 1., 10., 100.)
def job(m, ft, D, an, wl, rho, lam=1e-3, s=""): return (m, "%s%s D %.5g angle %g wave %g lam %g" % (ft, s, D, an, wl, lam), O.patch(ft, [D], rho, lam, [O.at_angle(an)], wl), 1, 2)
def main(w):
    say("OWH12 patches, %s. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B and the number of kinds by hand; footings never pooled" % w)
    H = (3e6, 1e6, 0)
    if w == "known":
        prep(("own", "free", "even", "off", "two", "clock")); k = KIND[0]; rnd = {E.G: 1, sp.pi: E.PI, E.ca: 0, E.lam: Q(1, 1000), E.k: Q(7, 3), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: Q(5, 29), E.s0: Q(2, 7), E.p0: Q(3, 11), E.K: Q(5, 13), E.F0: Q(1, 17), E.nu: Q(2, 19)}
        for i, q in enumerate(KIND): rnd.update({q["p"]: Q(3, 11 + i), q["s"]: Q(2, 7 + 2 * i), q["J"]: Q(13, 5 + i), q["W"]: Q(1, 9 + i), q["nu"]: rnd[E.rho[i]]})
        for lam in (Q(1, 1000), Q(0)):
            T = {}
            for S, C in ((0, 1), (Q(5, 13), Q(12, 13)), (Q(12, 13), Q(5, 13)), (1, 0)):
                v = {**rnd, E.lam: lam, E.sn: S, E.cs: C, KIND[0]["e1"]: S, KIND[0]["e2"]: 0, KIND[0]["e3"]: C, KIND[1]["e1"]: Q(3, 5) * C, KIND[1]["e2"]: Q(4, 5), KIND[1]["e3"]: -Q(3, 5) * S}
                for m, d in (("off", 2), ("even", 2), ("own", 2), ("two", 3), ("free", 2), ("clock", 2)): T.setdefault(m, []).append(int(E.count(MM[m], v)[0]) - 2 - 3 * d)
            say("  motions beyond two gravity waves and three per dust, at 0, 23, 67, 90 degrees, lam %s: %s" % (lam, "; ".join("%s %s" % x for x in T.items())))
            if lam: ok("KNOWN ANSWER, counts", T["off"] == [0] * 4 and T["free"] == [0, 1, 1, 1], "push off none; STA1's push one, none along the flux"); ok("COUNT, own pull, one kind and two", T["own"] == T["two"] == [0] * 4, "no extra motion in any direction"); ok("SABOTAGE (ii), count", T["clock"] != [0] * 4, "without the clock's rate in the potential: %s" % T["clock"]); ok("A2, count", T["even"] == [0] * 4, "even universe: none")
        J = [job("free", ft, float(O.flux(x)), an, 10, H) for ft in FT for x in (.3, 10.) for an in (45, 80)]; R = run(J)
        for r, j in zip(R, J):
            tell(r); v = j[2]; g = lambda s: mp.mpf(v[s].p) / v[s].q; kk, S, C = g(E.k), g(E.sn), g(E.cs); fo = (C ** 2 + g(E.p0) / (g(E.s0) * g(E.K)) * S ** 2) * (1 + g(E.lam) * kk ** 2 / (8 * mp.pi * g(E.p0) * g(E.s0) * S ** 2)); ok("KNOWN ANSWER, STA1's formula 3, " + r["tag"], len(r["ex"]) == 1 and abs(r["ex"][0][0] / fo - 1) < .01, "program over formula %.6f" % (r["ex"][0][0] / fo))
        ok("KNOWN ANSWER, STA1's number", abs(R[0]["ex"][0][0] / 6.311e12 - 1) < 1e-3, "omega^2/k^2 = %.5g, STA1 6.311e12" % R[0]["ex"][0][0])
        J = [job(m, ft, .1, 0, wl, H) for m in ("off", "even") for ft in FT for wl in (10, 1)]
        for j in J: j[2].update({k_: 0 for q in KIND[:1] for k_ in (q["s"], q["J"], q["W"], q["p"])}); j[2].update({E.s0: 0, E.p0: 0, E.K: 0, E.F0: 0})
        R = [one((a, b, {**c, KIND[0]["p"]: Q(1)}, 0, e)) for a, b, c, d, e in J]; h = len(R) // 2                                                                  # slow limit with kinds = 0: no push at all
        for r in R: r["tag"] = "no flux at rest: " + r["tag"].split(" D ")[0] + r["tag"][r["tag"].index(" wave"):]; tell(r)
        ok("A2, frequencies", all(abs(a / b - 1) < 1e-12 for x, y in zip(R[:h], R[h:]) for a, b in zip(x["mat"], y["mat"])) and all(off(r) < 1e-3 and r["gw"] == 2 and not r["ex"] for r in R), "even universe: the same with the push there and with it switched off, matter falls together as ordinary cold matter")
    elif w == "g8":
        prep(("own",)); R = run([job("own", ft, float(O.flux(x)), an, wl, H, s=" pull %g" % x) for ft in FT for x in PULLS for an in (0, 45, 80) for wl in (10, 1)])
        [tell(r) for r in R]; [verdict("A3a, " + ft, [r for r in R if r["tag"].startswith(ft)]) for ft in FT]
    elif w == "angles":
        prep(("own",)); R = run([job("own", ft, float(O.flux(x)), an, wl, H, lam, " pull %g" % x) for ft in FT for x in (.0805, .3, 10.) for an, wl in ((1, 10), (5, 10), (89, 10), (45, 100), (1, 100), (89, 100)) for lam in (1e-3, 1e-9)])
        [tell(r) for r in R]; [verdict("A3b, " + ft, [r for r in R if r["tag"].startswith(ft)]) for ft in FT]
    elif w == "wall":
        prep(("own", "free")); R = run([job(m, ft, q * O.D0, an, wl, (3e3, 1e4, 0), s=" at %.2f of the threshold" % q) for m in ("own", "free") for ft in FT for q in (.55, .65, .75, .85, .95) for an in (0, 45, 80) for wl in (10, 1) if (m, q) != ("free", .75)])
        for side in (1 - 1e-6, 1 + 1e-6): R += run([job("free", ft, .75 * side * O.D0, an, wl, (3e3, 1e4, 0), s=" at 0.75%s of the threshold" % ("-" if side < 1 else "+")) for ft in FT for an in (0, 45, 80) for wl in (10, 1)])          # DEPARTURES.md D1: at 0.75 itself the free flux needs 1/0
        [tell(r) for r in R]
        for ft in FT:
            verdict("A3c, " + ft, [r for r in R if r["m"] == "own" and r["tag"].startswith(ft)]); q = [r for r in R if r["m"] == "free" and r["tag"].startswith(ft)]; g = [r for r in q if " angle 0 " not in r["tag"]]; ok("SABOTAGE (i), " + ft, all(3 * sum(map(ill, z)) >= len(z) == 30 for z in ([r for r in q if "0.75" + x not in r["tag"]] for x in "+-")), "a free flux with the same energy is ill on %s of 30 patches in the wall with 0.75 taken from below / above; along the flux it has no extra motion, away from it ill on %d of %d" % (" / ".join(str(sum(ill(r) for r in q if "0.75" + x not in r["tag"])) for x in "+-"), sum(map(ill, g)), len(g)))
    elif w == "two":
        prep(("two",)); g = random.Random(12); J = []
        for ft in FT:
            for i in range(24):
                D = [float(O.flux(10 ** g.uniform(-1.09, 1))), g.uniform(.55, .95) * O.D0 if i % 2 else float(O.flux(10 ** g.uniform(-1.09, 1)))]; e = []
                for _ in range(2): x = [mp.mpf(g.gauss(0, 1)) for _ in range(3)]; n = mp.sqrt(sum(y * y for y in x)); e.append(tuple(y / n for y in x))
                rho = (10 ** g.uniform(5, 7), 3e3 if i % 2 else 10 ** g.uniform(5, 7), 10 ** g.uniform(5, 6.5)); wl = 10 ** g.uniform(0, 1.5); J.append(("two", "%s D %.4f and %.4f, cos to the ripple %+.2f and %+.2f, wave %.1f" % (ft, *D, float(e[0][2]), float(e[1][2]), wl), O.patch(ft, D, rho, 1e-3, e, wl), 2, 3))
        R = run(J); [tell(r) for r in R]; [verdict("A3d, " + ft, [r for r in R if r["tag"].startswith(ft)]) for ft in FT]
    elif w == "clock":
        prep(("clock",)); R = run([job("clock", ft, float(O.flux(x)), an, 10, H, s=" pull %g" % x) for ft in FT for x in (.1, .3, 10.) for an in (0, 45, 80)])
        [tell(r) for r in R]; [ok("SABOTAGE (ii), " + ft, any(r["extra"] or r["ex"] or off(r) > 1e-3 for r in R if r["tag"].startswith(ft)), "without the clock's rate in the potential: extra motion on %d of %d, ill on %d" % (sum(r["extra"] != 0 for r in R if r["tag"].startswith(ft)), len(R) // 2, sum(ill(r) for r in R if r["tag"].startswith(ft)))) for ft in FT]
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: OWH12; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(O.HERE, "owh12_patch_%s.out" % w), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1]))
