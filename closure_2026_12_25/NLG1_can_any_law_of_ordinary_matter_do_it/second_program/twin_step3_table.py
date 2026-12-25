import json, os, numpy as np, twin_common as t
for kind, txt in (("true", "true laws (false alarms)"), ("triple", "dwarfs' speeds tripled"), ("newt2", "clusters on Newton, dwarfs at twice MOND")):
    p = os.path.join(t.HERE, f"twin_step3_{kind}.jsonl")
    if not os.path.exists(p): continue
    R = [json.loads(l) for l in open(p)]
    for room in ("full", "half"):
        for cls in (1, 2):
            q = [r for r in R if r["cls"] == cls and r["room"] == room]; k = np.array([r["k"]/r["n"] for r in q]); T = np.array([r["T"] for r in q])
            print(f"{txt:42s} {room} room class {cls}: skies {len(q)}  below 1/1000: {(k < .001).sum()}  below 1/100: {(k < .01).sum()}  below 1/20: {(k < .05).sum()}  T median {np.median(T):.2f} largest {T.max():.2f}  worst broken rule {max(r['viol'] for r in q):.0e} worst gap {max(r['gap'] for r in q):.0e}")
