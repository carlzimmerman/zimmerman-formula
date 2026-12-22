"""CLF4: the blind reader's ring pushes (blind/blind_report.md) against the ones written before (clf4_setpoints.out). python3 -B clf4_blind_compare.py. Line: 0.05 of p."""
import re, os, sys
H = os.path.dirname(os.path.abspath(__file__)); me, bl, st = {}, {}, None
for l in open(H + "/clf4_setpoints.out"):
    m = re.match(r"(S\d) .*?\| T ([\d.]+) Gyr: .*? R_d \[([^\]]+)\]", l); k = (m[1], {"0": "static", "1000": "inf"}.get(m[2], m[2])); f = re.search(r"stars' fall over g ([\d.]+)", l); me[k] = [float(x) for x in m[3].split(",")], float(f[1]) if f else None
for l in open(H + "/blind/blind_report.md"):
    c = [x.strip().replace("*", "").replace("−", "-") for x in l.strip().strip("|").split("|")]
    if len(c) < 9: continue
    if re.match(r"S[123]$", c[0]): st = c[0]; c = c[1:]
    elif c[0] == "": c = c[1:]
    k = {"infinity": "inf", "∞": "inf", "T->inf": "inf"}.get(c[0], c[0])
    if re.match(r"[\d.]+$", k): k = f"{float(k):g}"
    try: v = [float(x) for x in c[1:9]]
    except ValueError: continue
    if st and (st, k) in me: bl[(st, k)] = v[:7], v[7]
bad = len(bl) != len(me); print(f"{len(bl)} of {len(me)} rows read")
for k in sorted(me):
    if k not in bl: print(k, "missing"); continue
    d = max(abs(a - b) for a, b in zip(me[k][0], bl[k][0])); ok = d < 0.05; bad += not ok; fa = "" if me[k][1] is None else f"; fall {me[k][1]:.4f} against {bl[k][1]:.4f}"; print(f"{'PASS' if ok else 'FAIL'} {k[0]} T {k[1]}: largest difference {d:.4f} of p{fa}")
print("ALL PASS" if not bad else "FAIL"); sys.exit(bad > 0)
