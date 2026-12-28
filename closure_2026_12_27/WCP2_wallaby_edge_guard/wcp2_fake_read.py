"""WCP2: what the made-up galaxies say. python3 -B wcp2_fake_read.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import json, glob, numpy as np, wcp2_fit as F
for kind in ("plain", "rough", "torn"):
    T = []; n = c = 0
    for p in sorted(glob.glob("fake_%s_*.jsonl" % kind)):
        for l in open(p):
            d = json.loads(l); o, t = d["o"], d["t"]; n += 1
            if not (o["ok"] and o["nr"] >= 4 and o["last"] >= 3 and 30 <= o["inc"] <= 85): continue
            k = o["last"]; r = o["r"][k]; c += o["cut"] > 0; T.append((np.log10(o["V"][k] / np.interp(r, t["r"], t["V"])), o["inc"], r / t["rout"], t["seed"]))
    if not T: continue
    T = np.array(T); x = T[:, 0]; print("%-5s kept %d of %d, edge cut in %d: middle %+.3f, scatter %.3f, root mean square %.3f, reach %.2f of the true edge; worst %s" % (kind, len(T), n, c, np.median(x), 1.4826 * np.median(abs(x - np.median(x))), np.sqrt((x ** 2).mean()), np.median(T[:, 2]), [(int(q[3]), round(q[0], 3), round(q[1])) for q in T[np.argsort(-abs(x))[:4]]]))
