"""KWH1, after the words, no vote: the galaxies' joint count with the main light row alone and with every other row alone. python3 -B kwh1_after.py -> kwh1_after.out"""
import json, os, math; H = os.path.dirname(os.path.abspath(__file__)); R = lambda n: json.load(open(f"{H}/{n}.json")); L, P = R("kwh1_light_real"), R("kwh1_pairs_run"); G = []; MU = L["mu"]
for f in ("canonical", "alt"):
    for n, r in L["rows"].items():
        T = min((math.hypot(r[f]["W"][f"{m:g}|{t:g}"]["S"], P["S"][f"{f}|{t:g}"][i]), m, t) for i, m in enumerate(MU) for t in (.8, .5, .95)); c = r[f]["W"][f"{T[1]:g}|{T[2]:g}"]; G.append(f"{f}, {n}: least T {T[0]:.2f} at mu {T[1]:g}, theta {T[2]:g}; light {c['S']:.2f} (chi-square {c['chi2']:.1f}, ordinary {r[f]['ORD']['chi2']:.1f})")
G.append("Termination line: KWH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); print("\n".join(G)); open(H + "/kwh1_after.out", "w").write("\n".join(G) + "\n")
