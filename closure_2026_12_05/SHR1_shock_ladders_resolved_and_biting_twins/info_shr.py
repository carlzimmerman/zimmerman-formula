#!/usr/bin/env python3
"""SHR1 INFORMATION (not graded; written after the 1-D grade was printed): (1) the t1-leading shock tracked FORWARD
(|dr| <= 0.003 per output) to its last detection, per rung: its last time and radius (b0.4 A: does the edge shock break
out before t_end on fine rungs?); (2) for every Q that misses the frozen rule, the spread over the three finest rungs
against its tolerance. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
lines = []
P = [json.loads(l) for l in open(os.path.join(HERE, "parts_1d.jsonl")) if l.strip()]
for o in sorted(P, key=lambda o: (o["row"], o["cl"], -o["dr"])):
    ser = o["shocks"]; t1 = o["T_half_BL3"]
    k = min(range(len(ser)), key=lambda i: abs(ser[i][0] - t1))
    if len(ser[k]) < 2: continue
    cur = max(ser[k][1:], key=lambda z: z[1]); r = cur[0]; last = (ser[k][0], r, cur[2])
    for e in ser[k + 1:]:
        c = [z for z in e[1:] if abs(z[0] - r) <= 0.003]
        if not c: break
        z = min(c, key=lambda q: abs(q[0] - r)); r = z[0]; last = (e[0], z[0], z[2])
    lines.append(f"{o['row']} {o['cl']} dr {o['dr']:g}: t1-leading shock last seen t {last[0]:.4f} at r {last[1]:.5f} (dv_x {last[2]}); t_end {o['t_end']}; front at t_end {o['front_end']:.5f}")
g = json.load(open(os.path.join(HERE, "grade_shr_1d.json")))
lines.append("Misses of the frozen rule: spread (max - min) over the three finest rungs / tolerance")
for cell, v in g["one_d"].items():
    for q, r in v["Q"].items():
        if not r["ok"] and "Q" in r and all(x is not None for x in r["Q"][-3:]):
            s = max(r["Q"][-3:]) - min(r["Q"][-3:])
            lines.append(f"   {cell} {q}: finest three {[round(x, 6) for x in r['Q'][-3:]]}, spread {s:.3g} = {s / r['tol']:.2f} tol (tol {r['tol']:.3g}); monotone {r['mono']}, p {r['p'] if r['p'] is None else round(r['p'], 2)}")
open(os.path.join(HERE, "info_shr.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
