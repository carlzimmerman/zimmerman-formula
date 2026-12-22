#!/usr/bin/env python3
"""FLP1 ADDENDUM A1 (2b4e635881): the Lovisari groups at R2500, inside R_3. python3 -B flp1_a1.py -> flp1_a1.json / .out / _MUTATE.out.
Masses are hydrostatic (Lovisari+15 section 3.6), no dark-halo model. Adopts nothing. kappa = 1/2 FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); keep = {f: open(os.path.join(HERE, f)).read() for f in ("flp1.json", "flp1.out", "flp1_MUTATE.out")}
import numpy as np
src = open(os.path.join(HERE, "flp1.py")).read(); F = {"__file__": os.path.join(HERE, "flp1.py"), "__name__": "flp1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index('RES = dict(lane="FLP1"')], "flp1.py", "exec"), F)      # definitions only, writes nothing
assert all(open(os.path.join(HERE, f)).read() == t for f, t in keep.items())
S, G, MS, KPC, A0, XL, med, stats, flip = (F[k] for k in ("S", "G", "MS", "KPC", "A0", "XL", "med", "stats", "flip")); REPO = F["REPO"]; OUT, MUT = [], []
def P(s, m=False): print(s, flush=True); (MUT if m else OUT).append(s)
RN = json.load(open(os.path.join(REPO, "closure_2026_11_30", "RNP1_no_power_rows_reread", "rnp1_groups.json")))["foot"]; _l = [q.rstrip("\n").split("\t") for q in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if not q.startswith("#")]; LOV = [dict(name=d["name"], R5=float(d["R500_kpc"]), M5=float(d["M500_1e13"]) * 1e13, g5=float(d["Mgas500_1e12"]) * 1e12, R25=float(d["R2500_kpc"]), M25=float(d["M2500_1e13"]) * 1e13, g25=float(d["Mgas2500_1e12"]) * 1e12) for d in (dict(zip(_l[0], r)) for r in _l[1:])]
assert len(LOV) == 20 and all(abs(a_["M5"] - b_["M5"]) < 1 and abs(a_["g5"] - b_["g5"]) < 1 for a_, b_ in zip(LOV, S["LOV"])); ISO = {"IC1262", "NGC6338", "RXCJ1840.6-7709"}
def kvm(M): return 1.7e12 * (M / 1e14) ** .6
def rows(a0, s=.75, low=0.0, plant=None):
    o = {}
    for q in LOV:
        d = {}
        for t, M, g, R, st in (("in", q["M25"], q["g25"], q["R25"], s * kvm(q["M5"])), ("out", q["M5"], q["g5"], q["R5"], kvm(q["M5"]) * max(1.0, s if s > 1 else 1.0))):
            Mb = g + st; x = math.sqrt(a0 / (G * Mb * MS / (R * KPC) ** 2)); M = M * (1 - low)
            if plant == "law": M = Mb * (1 + XL(x))
            if plant == "share": M = Mb * 10
            d[t] = dict(X=M / Mb - 1, x=x, E=math.log10(M / (Mb * (1 + XL(x)))), D=math.log10((M / Mb - 1) / XL(x)) if M > Mb else np.nan, Mb=Mb)
        a, b = d["in"], d["out"]; dx = math.log(b["x"] / a["x"]); o[q["name"]] = dict(d, p=math.log(b["X"] / a["X"]) / dx, plaw=math.log(XL(b["x"]) / XL(a["x"])) / dx, pr=math.log(b["X"] / a["X"]) / math.log(q["R5"] / q["R25"]), v=(G * a0 * b["Mb"] * MS) ** .25 / 1e3)
    return o
def E(o, use): m, s = med([o[n]["in"]["E"] for n in use]); return m, math.hypot(s, .05)
def shape(o):
    pc, sc = med([q["p"] for q in o.values()]); dl, sl = med([q["p"] - q["plaw"] for q in o.values()]); w = "SET BY THE PULL" if abs(dl) <= 2 * sl and abs(pc) >= 3 * sc else "MORE CENTRAL THAN THE BARYONS" if pc < -.2 and (-.2 - pc) >= 3 * sc else "SET BY AMOUNT" if (abs(pc) <= 2 * sc or abs(pc) <= .2) and abs(dl) >= 3 * sl else "NEITHER"
    return dict(p=pc, s=sc, plaw=med([q["plaw"] for q in o.values()])[0], dl=dl, sl=sl, word=w, pr=med([q["pr"] for q in o.values()]))
def part4(a0, use, plant=None):
    B = {f"s {s}": E(rows(a0, s, plant=plant), use) for s in (.5, .75, 1.0, 1.5)}; B["masses 20 % lower"] = E(rows(a0, .75, .2, plant), use); B["masses 20 % lower, s 1"] = E(rows(a0, 1.0, .2, plant), use); br = lambda q: q[0] > .10 and q[0] >= 3 * q[1]; fo = lambda q: abs(q[0]) <= .10 or abs(q[0]) <= 2 * q[1]
    return B, "GROUPS BREAK THE LAW INSIDE R_3" if all(br(B[k]) for k in ("s 0.5", "s 0.75", "s 1.0", "s 1.5", "masses 20 % lower")) else "GROUPS FOLLOW THE LAW INSIDE R_3" if fo(B["s 0.75"]) and fo(B["s 1.0"]) else "NO VERDICT"
RES = dict(lane="FLP1 A1", criteria="2b4e635881", note="Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.", footings={}); fr = [5.41 * (q["g5"] + kvm(q["M5"])) / (q["M5"] - q["g5"] - kvm(q["M5"])) for q in LOV]; ka6 = abs(float(np.median(fr)) - .597) <= .001
P(f"KA6 RB1's f_ret at R500: {np.median(fr):.4f} (0.597): {'PASS' if ka6 else 'FAIL'}")
CE = {"canonical": {"cooling ceiling, lowest": 208.06, "cooling ceiling, median": 353.16, "cooling ceiling, highest": 617.16}, "alt": {"cooling ceiling, lowest": 223.29, "cooling ceiling, median": 371.67, "cooling ceiling, highest": 656.11}}
for ft, a0 in A0.items():
    per = {q["name"]: q for q in RN[ft]["primary"]["per"]}; r3 = [per[q["name"]]["R3"] for q in LOV if per[q["name"]]["R3"] == per[q["name"]]["R3"]]; ra = [q["R5"] / per[q["name"]]["R3"] for q in LOV if per[q["name"]]["R3"] == per[q["name"]]["R3"]]; want = {"canonical": (1.174, 1.569), "alt": (1.175, 1.571)}[ft]; ka7 = abs(min(ra) - want[0]) < 1e-3 and abs(max(ra) - want[1]) < 1e-3; ka7f = abs(min(r3) / 319 - 1) < .03 and abs(max(r3) / 598 - 1) < .03; use = [q["name"] for q in LOV if q["R25"] < per[q["name"]]["R3"] and not per[q["name"]]["above"]]; o = rows(a0); B, w4 = part4(a0, use); sh = shape(o); R = RES["footings"][ft] = dict(per=o, brackets=B, word4=w4, shape=sh, n_use=len(use), KA7=ka7)   # KA7: DEPARTURES 4
    P(f"\n[{ft}] KA7 as frozen: R_3 {min(r3):.0f} to {max(r3):.0f} kpc (n {len(r3)}) against 319 to 598: {'PASS' if ka7f else 'FAIL'}; per footing, R500 / R_3 {min(ra):.3f} to {max(ra):.3f} against RNP1's {want[0]} to {want[1]}: {'PASS' if ka7 else 'FAIL'}. {len(use)} of 20 groups have R2500 inside R_3 and sit below v*")
    q5 = lambda t, k: float(np.median([v[t][k] for v in o.values()])); P(f"[{ft}] at R2500 (x {q5('in', 'x'):.1f}): cold over baryons {q5('in', 'X'):.1f}, law {np.median([XL(v['in']['x']) for v in o.values()]):.1f}; at R500 (x {q5('out', 'x'):.1f}): {q5('out', 'X'):.1f}, law {np.median([XL(v['out']['x']) for v in o.values()]):.1f}")
    P(f"[{ft}] shortfall of the law at R2500, dex in total mass: " + "; ".join(f"{k} {v[0]:+.3f} +- {v[1]:.3f}" for k, v in B.items())); P(f"[{ft}] PART 4: {w4}")
    P(f"[{ft}] slope of X between the radii {sh['p']:+.2f} +- {sh['s']:.2f}, law {sh['plaw']:+.2f} (difference {sh['dl']:+.2f} +- {sh['sl']:.2f}); in radius {sh['pr'][0]:+.2f} +- {sh['pr'][1]:.2f}. PART 5: {sh['word']}; at s 0.5 / 1 / 1.5: " + " / ".join(f"{shape(rows(a0, s))['p']:+.2f} {shape(rows(a0, s))['word']}" for s in (.5, 1.0, 1.5)))
    fx = float(np.median([q["R25"] / q["R5"] for q in LOV])); xc = [float(np.exp(np.interp(math.log(fx * S["PROF"][n]["R500"]), np.log(d["r"]), np.log(d["D"] - 1)))) for n, d in F["xcop"]().items()]; P(f"[{ft}] no word: X at {fx:.2f} R500: groups {q5('in', 'X'):.1f}, X-COP {np.median(xc):.1f}"); R["same_fraction"] = [fx, q5("in", "X"), float(np.median(xc))]
    sp = sorted(use, key=lambda n: o[n]["v"]); h = len(sp) // 2; half = [part4(a0, sp[:h]), part4(a0, sp[h:])]; k = ["BREAK" in w for _, w in half]; f = ["FOLLOW" in w for _, w in half]; w6 = "FLIP BELOW THE GROUPS" if all(k) else "FLIP AT OR ABOVE THE GROUPS" if all(f) else "FLIP INSIDE THE GROUPS" if f[0] and k[1] else "NO VERDICT"; R["halves"] = [(float(o[u[0]]["v"]), float(o[u[-1]]["v"]), hb[0]["s 0.75"], hb[1]) for u, hb in zip((sp[:h], sp[h:]), half)]; R["word6"] = w6
    P(f"[{ft}] halves by law speed: " + "; ".join(f"{a:.0f} to {b:.0f} km/s {e[0]:+.3f} +- {e[1]:.3f} {w}" for a, b, e, w in R["halves"])); g, c = stats(F["sparc"](), a0), stats(F["xcop"](), a0); gr = {n: dict(v=q["v"], D=q["in"]["D"]) for n, q in o.items() if np.isfinite(q["in"]["D"])}; f3 = flip([g, gr, c]); R["flip"] = f3
    P(f"[{ft}] Part 3's scan with the groups at R2500: step between {f3['lo']:.0f} and {f3['hi']:.0f} km/s (gain {f3['gain']:.0f}; excess below {f3['low']:+.2f}, above {f3['high']:+.2f} dex); fastest galaxy in the scan {max(q['v'] for q in g.values()):.0f}, slowest group {min(q['v'] for q in gr.values()):.0f}. PART 6: {w6}")
    vs = {"canonical": 668.5, "alt": 807.9}[ft]; v2 = {n: per[n]["v200"] / per[n]["vstar"] for n in per}; side = {"v*": sum(v > 1 for v in v2.values()), "1.185 v*": sum(v > 6.41 / 5.41 for v in v2.values()), **{k_: sum(q["v"] > t for q in o.values()) for k_, t in CE[ft].items()}}; R["side"] = side; P(f"[{ft}] groups on the cluster side of each switch (of 20): " + ", ".join(f"{a} {b}" for a, b in side.items()))
    sw = {"without the three isothermal groups": [n for n in use if n not in ISO], **{f"without {n}": [m for m in use if m != n] for n in use}}; ch = [a for a, u in sw.items() if part4(a0, u)[1] != w4]; u = sw["without the three isothermal groups"]; e = E(o, u); P(f"[{ft}] without the three isothermal groups {e[0]:+.3f} +- {e[1]:.3f} (n {len(u)}); leaving out any one changes Part 4: {ch or 'never'}"); R["sweep_changes"] = ch
    need = [(q["in"]["Mb"] * (1 + XL(q["in"]["x"]))) for q in o.values()]; P(f"[{ft}] to rescue the law, all masses would have to be too high by {10 ** B['s 0.75'][0]:.2f} times (all stars inside R2500: {10 ** B['s 1.0'][0]:.2f}), or the stars {''}more by the factor that closes it: " + f"{next((s for s in np.arange(1, 20, .1) if E(rows(a0, float(s)), use)[0] <= 0), float('nan')):.1f} times KVM18")
    ta, tb = part4(a0, use, "law")[1], part4(a0, use, "share")[1]; ts = shape(rows(a0, plant="share"))["word"]; R["twins"] = [ta, tb, ts]; P(f"[{ft}] TWIN A law planted: {ta}; TWIN B share 9 planted: {tb}, {ts} -> {'bite' if 'FOLLOW' in ta and 'BREAK' in tb and ts == 'SET BY AMOUNT' else 'DO NOT BITE'}", True)
json.dump(RES, open(os.path.join(HERE, "flp1_a1.json"), "w"), indent=1, default=float); end = "\nAdopts nothing. kappa = 1/2 FITTED.\n"; open(os.path.join(HERE, "flp1_a1.out"), "w").write("\n".join(OUT) + end); open(os.path.join(HERE, "flp1_a1_MUTATE.out"), "w").write("\n".join(MUT) + end)
