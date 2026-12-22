#!/usr/bin/env python3
"""MBF12: independent recount (pure Python, separate parsing; no numpy) of the SPARC counts at R_last and of the Milky
Way exposed radius on the monopole of the census total, against mbf12_counts.json.  Verifies a fail as hard as a win.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G, MSUN, KPC, GYR = 6.674e-11, 1.98892e30, 3.0857e19, 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


def nu(y):
    return 1.0 / (1.0 - math.exp(-math.sqrt(y)))


chae = {}
with open(os.path.join(ROOT, "real_research/reviews/directional_efe_2026/laneB_data/chae21_env.csv")) as fh:
    head = fh.readline()
    for l in fh:
        t = l.strip().split(",")
        chae[t[0]] = float(t[1])

last = {}
for n in chae:
    rows = []
    with open(os.path.join(ROOT, f"real_research/data/sparc_data/{n}_rotmod.dat")) as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            rows.append([float(v) for v in l.split()[:6]])
    rows.sort()
    R, vo, ev, vg, vd, vb = rows[-1]
    v2 = vg * abs(vg) + 0.5 * vd * abs(vd) + 0.7 * vb * abs(vb)
    last[n] = (R, v2 * 1e6 / (R * KPC))

ref = json.load(open(os.path.join(HERE, "mbf12_counts.json")))
agree = True
for foot, a0 in A0.items():
    for rd in ("i", "ii", "iii"):
        for cut in (1.0, 4.0):
            for T in (10.0, 3.0):
                n_exp = 0
                for n, (R, gb) in last.items():
                    gN = 10 ** chae[n] * 1.2e-10
                    if rd in ("i", "iii"):
                        gX = nu(gN / a0) * gN
                    else:
                        gX = gN
                    tf = 2.3 * math.sqrt(2 * R * KPC / gX) / GYR
                    if gb < cut * gX and tf <= T:
                        n_exp += 1
                key = f"{'gX' if cut == 1.0 else '4gX'}|{T:g}Gyr"
                n_ref = ref["sparc_counts"][f"{foot}|{rd}"][key]["n_gal"]
                ok = n_exp == n_ref
                agree &= ok
                say(f"  {foot:9s} {rd:3s} {key:10s}: recount {n_exp:3d}  main {n_ref:3d}  {'AGREE' if ok else 'DIFFER'}")
say("SPARC recount agrees with the main script at every cut:", agree)

# NGC2841 by hand (the C2 control that failed at readings i / iii)
R, gb = last["NGC2841"]
gN = 10 ** chae["NGC2841"] * 1.2e-10
for foot, a0 in A0.items():
    say(f"  NGC2841 {foot}: R_last {R} kpc, g_bar {gb:.4e}, g_X(i) {nu(gN / a0) * gN:.4e}, g_X(ii) {gN:.4e} m/s^2")

# Milky Way monopole of the census total (C0): r_t = sqrt(G M / g_X)
mw = ref["mw_masses"]
Mtot = sum(mw.values())
for gX, lab in ((1.191e-12, "ii (graded)"),):
    rt = math.sqrt(G * Mtot * MSUN / gX) / KPC
    tf = 2.3 * math.sqrt(2 * rt * KPC / gX) / GYR
    say(f"  Milky Way monopole, M = {Mtot:.4e} Msun, reading {lab}: r_t = {rt:.1f} kpc, t_f(r_t) = {tf:.2f} Gyr "
        f"(main, disc model: {ref['mw']['C0_McMillan|canonical|ii_actual_GRADED']['r_t_kpc']:.1f} kpc)")
with open(os.path.join(HERE, "mbf12_handcheck.out"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
