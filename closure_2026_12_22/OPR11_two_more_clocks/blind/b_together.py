"""OPR11 blind, step 4: light and pairs together, T^2 = light^2 + pairs^2. OPEN below 3, ONLY STRAINED 3 to 5, SHUT from 5. python3 b_together.py"""
import os, json, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); L = json.load(open(H + "/b_light.json")); Q = json.load(open(H + "/b_pairs.json")); PR = json.load(open(H + "/b_price.json")); Y = Q["y0"]; i0 = [L["y0"].index(y) for y in Y]; S = []
def P(s): print(s); S.append(s)
word = lambda t: "OPEN" if t < 3 else "ONLY STRAINED" if t < 5 else "SHUT"
P("y0: " + " ".join(f"{y:g}" for y in Y))
for f in ("canonical", "alt"):
    lw, lm = (np.array(L["light"][f][k])[i0] for k in ("weak", "main")); W = {}
    for n in ("own curve", "R 15 per cent larger", "stronger of point and filled halo", "sharp step at contact", "R of the halo that light asks for"): W[n] = (lw, np.array(Q["pairs"][f"{f}|{n}"]["weak"]))
    W["main rows alone"] = (lm, np.array(Q["pairs"][f"{f}|own curve"]["main"])); W["main rows alone, R 15 per cent larger"] = (lm, np.array(Q["pairs"][f"{f}|R 15 per cent larger"]["main"]))
    for n, (a, b) in W.items():
        t = np.hypot(a, b); k = int(t.argmin()); P(f"{f}, {n}: light " + " ".join(f"{x:.2f}" for x in a) + " | pairs " + " ".join(f"{x:.2f}" for x in b) + " | together " + " ".join(f"{x:.2f}" for x in t) + f" -> least {t[k]:.2f} at y0 {Y[k]:g}: {word(t[k])}")
    ok = [y for y in Y if PR[f"{f}|{y:g}"][0] <= .05]; P(f"{f}: y0 with at most 5 per cent of SPARC beyond the rim: {ok}; of these also within .05 dex: {[y for y in ok if abs(PR[f'{f}|{y:g}'][1]) <= .05]}")
for f in ("canonical", "alt"):
    for n in ("own curve", "R 15 per cent larger"):
        T = np.hypot(np.array(L["light"][f]["weak"])[i0], Q["pairs"][f"{f}|{n}"]["weak"])
        for nm, g in (("at most 5 per cent beyond the rim", lambda q: q[0] <= .05), ("both price lines met", lambda q: q[0] <= .05 and abs(q[1]) <= .05)): t, y = min((a, y) for a, y in zip(T, Y) if g(PR[f"{f}|{y:g}"])); P(f"{f}, {n}, only y0 with {nm}: least {t:.2f} at y0 {y:g}: {word(t)}")
open(H + "/b_together.out", "w").write("\n".join(S) + "\n")
