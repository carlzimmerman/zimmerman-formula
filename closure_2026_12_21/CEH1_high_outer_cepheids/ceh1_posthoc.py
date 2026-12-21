#!/usr/bin/env python3
"""CEH1 POST HOC (written after ceh1.py and ceh1_stage2.py were read; carries no word): is the small same-place gap G a cancellation between
the central wedge and the wide-angle cells, where the giants' parallaxes are poor?   python3 -B ceh1_posthoc.py CEP.csv BIAS.csv GIANTS.npz"""
import json, math, os, sys
os.environ["CEH1_MUTATE"] = "PH"
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ceh1.py")).read()
exec(compile(src.split("    Gp, vr, det = gap(g, T, detail=True)")[0], "ceh1.py", "exec")); LOG.clear(); R_ = {}
say("CEH1 POST HOC: the same-place gap by azimuth. Information; carries no word; adopts nothing.")
SET = {"abs(az) < 30": lambda k: -30 <= k[1] < 30, "30 to 60": lambda k: not -30 <= k[1] < 30, "all": lambda k: True}
def agg(det): return {n: (sum(x[1] * (x[3] - x[4]) for x in det if f(x[0])) / max(1, sum(x[1] for x in det if f(x[0]))), sum(x[1] for x in det if f(x[0])), sum(f(x[0]) for x in det)) for n, f in SET.items()}
def run(name, g, hn=(2.0, 4.0), alt=None, nb=100):
    d = gap(g, T, detail=True)[2]; a = agg(d); bs = [agg(gap(g, T, boot=True, detail=True)[2]) for _ in range(nb)]; h2, h4 = (agg(gap(g, T, v, detail=True)[2]) for v in hn); d9 = agg(gap(alt, T, detail=True)[2]) if alt else a; say(f"\n  {name}")
    for n in SET:
        st = float(np.std([b[n][0] for b in bs])); sy = math.hypot(0.5 * (h4[n][0] - h2[n][0]), 0.5 * (d9[n][0] - a[n][0])); G = a[n][0]; R_[f"{name} | {n}"] = (G, st, sy, a[n][1], a[n][2])
        say(f"    {n:<13} {a[n][2]:2d} cells, {a[n][1]:3d} Cepheids: G = {G:+5.1f} +- {st:.1f} (stat) +- {sy:.1f} (syst), {abs(G) / math.hypot(st, sy):.1f} sigma; h_nu 2 / 4: {h2[n][0]:+.1f} / {h4[n][0]:+.1f}; giant distances x 0.94: {d9[n][0]:+.1f}")
    return d
d = run("all giants (as in T2)", g, alt=GT[0.94])
say("\n  by azimuth, 12-18 kpc: Cepheids, giants, gap (Cepheid weighted)")
for a in range(-60, 60, 10):
    w = np.array([(x[1], x[3], x[4]) for x in d if x[0][1] == a])
    if len(w): v = np.average(w[:, 1:], axis=0, weights=w[:, 0]); say(f"    az {a:+3d}..{a + 10:+3d}: {v[0]:.0f}, {v[1]:.0f}, {v[0] - v[1]:+.0f}  (N {int(w[:, 0].sum())})")
Gall = G
for lim in (10,):
    q = Gall["plx"] / Gall["eplx"] > lim; G = {k: v[q] for k, v in Gall.items()}; run(f"giants with parallax S/N > {lim}", giants(), alt=giants(0.94))
json.dump(R_, open(os.path.join(HERE, "ceh1_posthoc.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ceh1_posthoc.out"), "w").write("\n".join(LOG) + "\n")
