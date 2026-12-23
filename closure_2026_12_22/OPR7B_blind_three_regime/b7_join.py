"""OPR7B join: the region of every gate, the running intersection and the word per footing by OPR7's frozen section 6. python3 -B b7_join.py [SABOTAGE]
SABOTAGE: no switch in time (mu = mu_L at every epoch); must move the word's gate."""
import sys, json, itertools; from b7_core import HERE
J = lambda n: json.load(open(f"{HERE}/{n}.json")); sab = len(sys.argv) > 1; O = []; P = lambda s: (O.append(s), print(s)); TH, ML, ZS, WW = (0.5, 0.8, 0.95), (1, 2, 3, 4, 5, 6.3, 8, 10), (1.0, 1.5, 2.0), (0.05, 0.1); MEM = list(itertools.product(TH, ML, ZS, WW)); OUT = {}
H, GR, KI, GP, G8 = J("b7_health"), J("b7_growth"), J("b7_kids"), J("b7_groups"), {f: J(f"b7_switch_{f}")["word"] for f in ("canonical", "alt")}
for f in ("canonical", "alt"):
    SP = {t: J(f"b7_sparc_{t:g}_{f}") for t in TH}; lo2 = (8.890e6, 198.25) if f == "canonical" else (8.889e6, 198.24)
    def g(n, m, var=""):
        t, mu, z, w = m; r = GR[f"{mu:g}|{z:g}|{w:g}"]
        if n == 1: return H[f"{f}|{t}"]["PASS"]
        if n == 2: return (mu if sab else r["muBBN"]) >= lo2[0] and (mu if sab else r["mu3400"]) >= lo2[1]
        if n == 3: return r["G3"][f"{t:g}"]
        if n == 4: return (mu / 3.2 if sab else r["a_mu_min"]) >= 200
        if n == 5: c = SP[t][f"{mu:g}"]; return c["a"][1] <= 0.05 and c["c"][1] <= 0.05 and (var != "strict" or c["b"][1] <= 0.05)
        if n == 6: k = KI[f"{f}|{t:g}|{mu:g}"]; return k.get("worst", 99) < 5 and not k["nohalo"] if var == "five" else bool(k.get("PASS")) and not k["nohalo"]
        if n == 7: return GP[f"{f}|{t:g}|{mu:g}"]["PASS"]
        return G8[f] == "PASS"
    def show(R): 
        d = {}
        for t, mu, z, w in R: d.setdefault((t, mu), 0); d[(t, mu)] += 1
        return "; ".join(f"theta {t:g}: mu_L " + ", ".join(f"{m:g}" + ("" if d[(t, m)] == 6 else f" ({d[(t, m)]} of 6)") for m in ML if (t, m) in d) for t in TH if any(k[0] == t for k in d)) or "none"
    P(f"== {f}{' SABOTAGE: no switch in time' if sab else ''}")
    for var, nm in (("", "frozen lines"), ("strict", "with count (b) of G5"), ("five", "with G6 failing only from 5 errors"), ("both", "with both")):
        run = MEM; word = None
        for n in range(1, 9):
            v = {5: "strict" if var in ("strict", "both") else "", 6: "five" if var in ("five", "both") else ""}.get(n, ""); R = [m for m in MEM if g(n, m, v)]
            if n == 8 and G8[f] == "NOT EVALUABLE": P(f"  G8: not evaluable, no region") if var == "" else None; word = word or "NOT EVALUABLE AT G8"; break
            if var == "" or v: P(f"  G{n}{' ' + nm if v else ''}: {len(R)} of 144 pass: {show(R)}{'   <- empties the region alone' if not R else ''}")
            new = [m for m in run if m in R]
            if not new and word is None: word = f"FAILS AT G{n}"; P(f"  [{nm}] left before G{n}: {show(run)}")
            run = new
        word = word or "SURVIVES EVERY GATE TRIED"; OUT[f"{f}|{var or 'frozen'}"] = word; P(f"  WORD {f}, {nm}: {word}")
tag = "_SABOTAGE" if sab else ""
if sab: base = J("b7_join"); same = [k for k in OUT if k.endswith("frozen") and OUT[k] == base[k]]; P("SABOTAGE " + ("NOT CAUGHT" if same else "CAUGHT: the word moves to another gate on both footings"))
json.dump(OUT, open(f"{HERE}/b7_join{tag}.json", "w"), indent=0); open(f"{HERE}/b7_join{tag}.out", "w").write("\n".join(O) + "\n")
