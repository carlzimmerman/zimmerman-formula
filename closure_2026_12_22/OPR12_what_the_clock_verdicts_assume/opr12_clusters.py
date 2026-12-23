"""OPR12 A1, after the fact: the same scores with standing clusters added. KWH1's own cluster numbers per setting (kwh1_joint.out); for the threshold clock FCP1's score of the law alone inside R500 (2.94 / 2.41), one radius, not the core. python3 -B opr12_clusters.py [joined] -> .out"""
import json, os, re, math, sys
H = os.path.dirname(os.path.abspath(__file__)); TAG = "_joined" if sys.argv[1:] == ["joined"] else ""; S = json.load(open(H + f"/opr12_score{TAG}.json")); K = json.load(open(H + "/../KWH1_whole_halo_of_the_soft_clock/kwh1_joint.json")); L = []
def P(s): print(s); L.append(s)
t = open(H + "/../KWH1_whole_halo_of_the_soft_clock/kwh1_joint.out").read().split("\n"); C = {}; f = None
for l in t:
    m = re.match(r"(canonical|alt): theta, mu", l); f = m.group(1) if m else f; q = [x.strip() for x in l.split("|")]
    if len(q) >= 6 or (len(q) == 5 and f):
        a = re.findall(r"[-\d.]+", q[0])
        if len(a) == 2 and a[0] == "0.5" and f and (f, a[1]) not in C: C[f, a[1]] = float(re.findall(r"[\d.]+", q[4])[0])
w = lambda x: "OPEN" if x < 3 else "STRAINED" if x < 5 else "SHUT"
for f in ("canonical", "alt"):
    for kd, ks in (("kwh", ("3.5", "5", "6.3", "8", "10")), ("own", ("0.08", "0.1", "0.13"))):
        r = []
        for s in ("ASIS", "FAST", "OUT"): v = min((math.hypot(S[f"{s}|{f}|{kd}|{k}"]["T"], C[f, k] if kd == "kwh" else {"canonical": 2.94, "alt": 2.41}[f]), k) for k in ks); r.append(f"{s} {v[0]:.2f} {w(v[0])} (at {v[1]})")
        P(f"{f} {'KWH1 clock' if kd == 'kwh' else 'threshold clock'}, light + pairs + clusters: " + "; ".join(r))
P("clusters used for KWH1: " + str({f"{a} {b}": c for (a, b), c in C.items()})); open(H + f"/opr12_clusters{TAG}.out", "w").write("\n".join(L) + "\n")
