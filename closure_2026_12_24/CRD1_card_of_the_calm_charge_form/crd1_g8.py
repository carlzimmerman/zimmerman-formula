#!/usr/bin/env python3
"""CRD1 amendment A1 (658bbbcd51): the health gate G8 of the calm-charge form on the full action, with EWG1's second-order action (imported, read only).
  python3 -W ignore -B crd1_g8.py          -> crd1_g8.out       the action on record
  python3 -W ignore -B crd1_g8.py CONTROL  -> crd1_g8_CONTROL.out  the same patches with c_a = 1e-9, an action not on record: must read MET
kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, re, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); EW = os.path.join(HERE, "..", "EWG1_extra_wave_around_a_galaxy"); sys.path.insert(0, EW)
from multiprocessing import Pool
import numpy as np, mpmath as mp
CONTROL = "CONTROL" in sys.argv; sys.argv = sys.argv[:1]
import ewg1_every_direction as E1, ewg1_round_galaxy as E2
from ewg1_all_lam import omega2
CA = 1e-9 if CONTROL else 0.; PULLS, ANGLES, WAVES = (.0805, .1, .3, 1., 10., 100.), (0, 45, 80), (10, 1); AGE = 13.8e9; U = (E1.C_ / E1.KPC) ** 2
def one(job):
    """every motion of one patch: number, the extra one's omega^2 in 1/s^2, formula over program, sign of energy where it rings"""
    M, a0, x, an, wl, lam, ca = job; kk = 2 * mp.pi / wl; v = E1.patch(a0, x, 3e6, 1e6, 0, lam, ca, an, kk); r, still = E1.roots(M, v, 18); ex = [z.real for z in r if abs(z.real / kk ** 2 - 1) > 1e-3]; o = max(ex, key=abs)
    return len(r) + still, float(o * U), float(E1.formula(v) / (1 + mp.mpf(1.5) * lam) / o), 0 if o < 0 else int(mp.sign(E1.energy(M, v, mp.sqrt(o)))), max(float(abs(z.imag / z.real)) for z in r)
def main():
    L, bad = [], []
    def say(s=""): L.append(s); print(s, flush=True)
    def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
    say("CRD1 A1: gate G8 of the calm-charge form on the full action%s" % (", CONTROL: with c_a = 1e-9, not on record" if CONTROL else ""))
    L2 = E1.second(); nm = [n for n in E1.NAMES if n[-1] != "2"]; M = E1.matrix(L2, nm); Moff = E1.matrix(L2, [n for n in nm if n != "u"]); yr = lambda o: 1 / np.sqrt(-o) / E1.YR; word = {}
    e = np.geomspace(.0805, 100, 4000); D = e / (1 + e) + .003 * e; c = np.linspace(0, 1, 201)[:, None]; R = 1 / (c ** 2 * (1 / (1 + e) ** 2 + .003) + (1 - c ** 2) * D / e)
    say("\nknown answers"); ok("1 slow limit", abs(R.min() - 1.08) < .005, "metric and clock held still, a lump pushes at least %.3f times harder than it pulls: CRD1's old number, H2 looked met" % R.min())
    if not CONTROL:
        v = E1.patch(E1.FOOT["canonical"], .3, 3e6, 1e6, 0, 1e-3, 0, 45, 2 * mp.pi / 10); a, b = E1.count(Moff, v)[0], E1.count(M, v)[0]; ok("2 push off", (a, b) == (8, 9), "push off %s motions (two gravity waves, three for each of two dusts), push on %s" % (a, b))
    jobs = [(M, a0, x, an, wl, 1e-3, CA) for a0 in E1.FOOT.values() for x in PULLS for an in ANGLES for wl in WAVES]
    with Pool(4) as p: res = p.map(one, jobs, chunksize=3)
    half = len(jobs) // 2; assert half == 36
    if not CONTROL:
        ok("3 formula against full action", max(abs(r[2] - 1) for r in res) < .01, "72 patches, worst %.1e" % max(abs(r[2] - 1) for r in res)); q = res[2 * (2 * 3 + 1)][1]; ok("4 rate at 0.3 a0, 10 kpc, 45 degrees", abs(q / -1.8113e-10 - 1) < 1e-3, "%.5g 1/s^2, EWG1 and its second program -1.8113e-10" % q)
    for f, rs in (("canonical", res[:half]), ("alt", res[half:])):
        say("\n%s, lam = 0.001: the extra motion%s" % (f, "" if CONTROL else ", time to grow by e")); say("  pull/a0    10 kpc: 0, 45, 80 degrees           1 kpc: 0, 45, 80 degrees")
        for i, x in enumerate(PULLS):
            t = lambda r: ("%.3g d" % (yr(r[1]) * 365.25) if yr(r[1]) < 1e3 else "%.3g yr" % yr(r[1])) if r[1] < 0 else "rings %s" % ("+" if r[3] > 0 else "-"); g = rs[6 * i:6 * i + 6]; say("  %-8g   %-34s   %s" % (x, "  ".join("%-10s" % t(r) for r in g[0::2]), "  ".join("%-10s" % t(r) for r in g[1::2])))
        grow = sum(r[1] < 0 and yr(r[1]) < AGE for r in rs); minus = sum(r[1] > 0 and r[3] < 0 for r in rs); h2 = grow == 0 and minus == 0; say("  H2: %d of 36 patches grow by e within 13.8 billion years, %d ring with negative energy: %s" % (grow, minus, "holds" if h2 else "FAILS"))
        if not CONTROL:
            a = E1.FOOT[f] / E1.C_ ** 2 * E1.KPC; P, T = np.meshgrid(np.geomspace(.0805, 100, 400), np.radians(np.linspace(0, 89, 90))); o = np.array([omega2(a, P, 3e6, 1e6, 0., 0., 1e-3, np.cos(T), wl) for wl in (1, 10, 100)]); say("  between the patches, formula on 400 pulls by 90 directions at 1, 10 and 100 kpc: %d of %d grow, the slowest in %.3g years" % ((o < 0).sum(), o.size, yr(o.max())))
            s = open(os.path.join(EW, "ewg1_round_galaxy_%s.out" % f)).read(); m = re.findall(r"lam = 0\.001, whole galaxy.*?omega\^2 < 0: (\d+), > 0: (\d+).*?motion \((\d+), (\d+)\), store of y \((\d+), (\d+)\)\n\s+time to grow by e in years: ([\d.]+)", s); assert len(m) == 2
            for g, q in zip(("1e10", "1e11"), m): say("  whole galaxy of %s Msun (EWG1): %s of %d extra motions grow, the slowest in %s years; signs of motion %s +, %s -; signs of the store %s +, %s -" % (g, q[0], int(q[0]) + int(q[1]), q[6], q[2], q[3], q[4], q[5]))
            h1 = all(q[3] == "0" for q in m)
            for lam in (1e-9,): o = np.array([omega2(a, P, 3e6, 1e6, 0., 0., lam, np.cos(T), wl) for wl in (1, 10)]); say("  lam = %g: %d of %d grow, the slowest in %.3g years" % (lam, (o < 0).sum(), o.size, yr(o.max())))
            s = one((M, E1.FOOT[f], .3, 45, 10, -1e-3, 0.)); say("  lam = -0.001 (0.3 a0, 45 degrees, 10 kpc): omega^2 = %.3g, energy %s. lam = 0: grows in the inner part, negative energy farther out (EWG1, ewg1_all_lam.out). No choice of lam is healthy" % (s[1], "negative" if s[3] < 0 else "positive" if s[3] > 0 else "-"))
        else: h1 = all(r[3] > 0 for r in rs if r[1] > 0)
        h3 = True; say("  H1: no motion term of the wrong sign, empty and uniform space (LCC6) and here: %s. H3: one global time, as before: holds" % ("holds" if h1 else "FAILS")); word[f] = "MET" if h1 and h2 and h3 else "FAILS"
    if bad: word = {f: "NOT DECIDED" for f in word}
    say("\nG8 of the %s: canonical %s, alt %s. No measurement enters, so the word is the same with the teams' errors counted" % ("CONTROL action, not on record" if CONTROL else "calm-charge form", word["canonical"], word["alt"])); say("%s" % ("known answers all come out" if not bad else "MISSED: " + ", ".join(bad)))
    if not CONTROL:
        s = open(os.path.join(HERE, "crd1_card.out")).read()
        for f in E1.FOOT:
            g = dict((a, (b.strip(), d.strip())) for a, b, d in re.findall(r"^  %s\s+(G\w+)\s+A: (.*?)\s+B: (.*)$" % f, s, re.M)); assert len(g) == 17 and g["G8"] == ("MET", "MET"); g["G8"] = ("MET", "MET") if word[f] == "MET" else (word[f], word[f] + (" EVEN SO" if word[f] == "FAILS" else ""))
            n = lambda k, *w: sum(any(q[k].startswith(z) for z in w) for q in g.values()); b_strained = 1; say("%s card: A %d met, %d fail, %d not decided; B %d met or pass, %d fail, %d not decided; of B's passes one, G13a, is counted as strained on the page" % (f, n(0, "MET"), n(0, "FAILS"), n(0, "NOT DECIDED"), n(1, "MET", "PASSES"), n(1, "FAILS"), n(1, "NOT DECIDED")))
    say("Termination line: CRD1 A1; moves G8 of the calm-charge form only, on Carl's decision; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "crd1_g8%s.out" % ("_CONTROL" if CONTROL else "")), "w").write("\n".join(L) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main())
