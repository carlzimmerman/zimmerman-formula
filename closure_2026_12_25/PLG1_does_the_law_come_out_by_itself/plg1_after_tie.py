"""PLG1 after the reading (no vote): is the own star-mass scale of the wide samples tied to SPARC's 3.6 micron light equally well for small and large galaxies? The galaxies in both are APF1's 73.
  python3 -B -W ignore plg1_after_tie.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, csv, math, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); APF = os.path.join(HERE, "..", "..", "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds"); sys.path.insert(0, APF)
import numpy as np, apf1_light as L, apf1 as A
M = A.meta(); names = {L.key(n): n for n in M}; H = {}; OUT = []
def P(s): print(s); OUT.append(s)
for x in csv.DictReader(open(L.SGA)):
    k = L.key(x["galaxy"])
    if k in names: H[names[k]] = L.light(x)
R = json.load(open(os.path.join(APF, "apf1_light.json")))["fr"]; n = list(H); own = np.array([math.log10(.5 * max(M[k]["L"], 1)) for k in n]); rule = np.array([math.log10(.5) + R["c0"] + R["c1"] * (H[k]["gr"] - .6) + np.log10(H[k]["fr"]) + 2 * math.log10(M[k]["D"]) for k in n]); d = own - rule; ok = np.isfinite(d) & (abs(d) < .4)
P(f"{ok.sum()} galaxies in both. SPARC's star mass less the wide samples' rule, middle, by star mass: " + ", ".join(f"{a} to {b}: {np.median(d[ok & (own >= a) & (own < b)]):+.3f} ({(ok & (own >= a) & (own < b)).sum()})" for a, b in ((7.5, 8.5), (8.5, 9.3), (9.3, 9.9), (9.9, 10.4), (10.4, 10.8), (10.8, 11.6)))); rng = np.random.default_rng(1)
for lo in (7.5, 9.3, 9.9): k = ok & (rule > lo); s = np.polyfit(rule[k] - 10.4, d[k], 1); b = [np.polyfit(rule[i] - 10.4, d[i], 1) for i in (rng.choice(np.flatnonzero(k), k.sum()) for _ in range(300))]; P(f"above {lo}: {s[1]:+.3f} +- {np.std([q[1] for q in b]):.3f}, trend per factor ten {s[0]:+.3f} +- {np.std([q[0] for q in b]):.3f} ({k.sum()} galaxies, scatter {np.std(d[k] - np.polyval(s, rule[k] - 10.4)):.3f})")
open(os.path.join(HERE, "plg1_after_tie.out"), "w").write("\n".join(OUT) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
