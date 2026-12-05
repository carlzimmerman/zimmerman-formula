#!/usr/bin/env python3
"""BL2D3 C3 grading by FROZEN_CRITERIA.md section 2 (lines unchanged by D1) from moc_rows.jsonl.
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
T_H = {"form_b0.8": 0.067709, "form_b0.4": 0.044875, "m6": 0.228209}       # min over BL3's ladder (N 51200), unrounded
QUOTED = {"form_b0.8": 0.016, "form_b0.4": 0.009, "m6": 0.225}             # BL2D2 RESULT.md
A_HALF = {"form_b0.8": (1.0768750, 1.0778125, 1.07828125),                 # BL2D1 sph E runs N 800/1600/3200
          "form_b0.4": (1.035625, 1.0384375, 1.03890625), "m6": (1.144375, 1.1434375, 1.14390625)}
LAD = (2e-3, 1e-3, 5e-4, 2.5e-4)
rows = {}
for ln in open(os.path.join(HERE, "moc_rows.jsonl")):
    o = json.loads(ln); rows[(o["row"], o["dtau"], o["xmin"])] = o
out = {}; lines = []
pr = lambda s: (print(s), lines.append(s))
words = {}
for name in ("form_b0.8", "form_b0.4", "m6"):
    L = [rows.get((name, d, 0.02)) for d in LAD]
    if any(x is None for x in L):
        pr(f"{name}: ladder incomplete"); words[name] = "NOT GRADED (COMPUTE)"; continue
    tb = [x["tb"] for x in L]
    pr(f"{name}: t_b ladder (x_min 0.02) {tb}")
    for d, x in zip(LAD, L):
        i = x["info"]
        pr(f"   dtau {d:g}: feet {x['nfeet']}, layers {x['layers']}, reached {x['tmax_good']:.5f}, "
           + (f"break {i['family']} at t {i['t']:.6f}, r {i['r']:.5f}, label a {i['label']:.5f}, c {i['c']:.4g}, "
              f"Pi {i['Pi']:.4f}, 1 + dlnc/dlnPi {i['gnl']:.3f}" if i else "no crossing")
           + f"; classical min J before t_b {x['Jmin_before_tb']}, classical J<=1/2 at {x['Jhalf_t']}; "
           f"M check {x['Mdisc']:.1e}; max |v|+c {x['maxspeed']:.3g}; wall {x['wall']} s")
    Th = T_H[name]
    edge = [rows.get((name, 5e-4, xm)) for xm in (0.04, 0.02, 0.01)]
    if all(t is not None for t in tb):
        d1, d2 = abs(tb[2] - tb[1]), abs(tb[3] - tb[2])
        conv = (d2 == 0 or d1 / d2 >= 1.8) and d2 <= 0.02 * tb[3]
        err = d2
        p = math.log2(d1 / d2) if d1 > 0 and d2 > 0 else None
        tR = tb[3] + (tb[3] - tb[2]) / (2 ** p - 1) if p and p > 0 else tb[3]
        eb = [e["tb"] if e else None for e in edge]
        edge_ok = all(e is not None for e in eb) and max(abs(eb[0] - eb[1]), abs(eb[2] - eb[1])) <= max(err, 0.005 * tb[3])
        lab = L[3]["info"]["label"]
        inwin = abs(lab - 1) < 0.5
        pr(f"   converged {conv} (d {d1:.2e} -> {d2:.2e}, order {p if p is None else round(p, 2)}), t_b {tb[3]:.6f} +- {err:.1e}, "
           f"Richardson {tR:.6f}; edge test x_min 0.04/0.02/0.01 at dtau 5e-4: {eb} -> {'insensitive' if edge_ok else 'SENSITIVE'}; "
           f"label {lab:.4f} in |a-1|<0.5: {inwin}; T_h {Th}")
        if conv and edge_ok and inwin and tb[3] + 2 * err < Th: w = "BREAKS BEFORE T_half"
        elif conv and tb[3] - 2 * err > Th: w = "NO BREAKING BEFORE T_half"
        else: w = "NOT GRADED (" + ",".join(k for k, v in (("CONVERGENCE", conv), ("EDGE", edge_ok), ("WINDOW", inwin)) if not v) + (")" if not (conv and edge_ok and inwin) else "MARGIN)")
        ratio = tb[3] / QUOTED[name]
        ahalf = sum(A_HALF[name]) / 3
        reach = L[3]["maxspeed"] * (Th - tb[3])
        infl = abs(ahalf - lab) <= reach
        pr(f"   t_b / BL2D2's quoted {QUOTED[name]} = {ratio:.3f} (band [0.67, 1.5]: {0.67 <= ratio <= 1.5}); "
           f"T_half label {ahalf:.4f} vs break label {lab:.4f}: |diff| {abs(ahalf - lab):.4f} vs reach (max|v|+c)(T_h - t_b) {reach:.4f} -> "
           f"{'inside' if infl else 'OUTSIDE'} the domain of influence")
        out[name] = dict(tb=tb, err=err, tR=tR, conv=conv, edge=eb, edge_ok=edge_ok, label=lab, word=w, ratio=ratio,
                         date_ok=0.67 <= ratio <= 1.5, influence_ok=infl, info=L[3]["info"])
    else:
        no2 = tb[2] is None and tb[3] is None and min(L[2]["tmax_good"], L[3]["tmax_good"]) >= Th
        w = "NO BREAKING BEFORE T_half" if no2 else "NOT GRADED (CONVERGENCE)"
        out[name] = dict(tb=tb, word=w)
    words[name] = w
    pr(f"   ROW WORD: {w}")
ws = list(words.values())
if any(w == "NO BREAKING BEFORE T_half" for w in ws): c3 = "C3 DOES NOT STAND"
elif all(w == "BREAKS BEFORE T_half" for w in ws):
    lim = [n for n in out if not (out[n]["date_ok"] and out[n]["influence_ok"])]
    c3 = "C3 STANDS" if not lim else "C3 STANDS WITH LIMITS (" + "; ".join(
        f"{n}: " + ("date outside band" if not out[n]["date_ok"] else "") + (" T_half outside influence" if not out[n]["influence_ok"] else "") for n in lim) + ")"
else: c3 = "C3 NOT GRADED (" + "; ".join(f"{k}: {v}" for k, v in words.items() if v != "BREAKS BEFORE T_half") + ")"
pr("WORD (graded lines as frozen; known answers under D1): " + c3)
pr("Frozen-as-written known-answer lines (before D1): KA-b and KA-c (m6) failed -> C3 NOT GRADED (KNOWN ANSWER)")
out["word"] = c3
json.dump(out, open(os.path.join(HERE, "grade_c3.json"), "w"), indent=1)
open(os.path.join(HERE, "grade_c3.out"), "w").write("\n".join(lines) + "\n")
