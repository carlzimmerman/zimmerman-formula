"""WCP1: what the made-up galaxies say of the program. python3 -B wcp1_fake_read.py fake_*.jsonl"""
import sys, json, numpy as np, wcp1_fit as F
L = [json.loads(l) for p in sys.argv[1:] for l in open(p)]
mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
for rough in (False, True):
    A = [l for l in L if l["rough"] == rough]; G = [l for l in A if l["o"]["ok"]]; print("\n%s: made %d, fitted %d; not fitted: %s" % ("ROUGH" if rough else "PLAIN", len(A), len(G), [l["o"]["why"] for l in A if not l["o"]["ok"]]))
    if not G: continue
    T = []
    for l in G:
        o, t = l["o"], l["t"]; k = o["last"]; r = o["r"][k]; v = np.interp(r, t["r"], t["V"]); w = o["V"][k]; ti = t["inc"] + (t["bend"][0] * np.clip((r / (len(t["r"]) * F.RING) - .5) / .5, 0, 1) if t["bend"] else 0); T.append((np.log10(w / v), np.log10(w * np.sin(o["inc"] * F.D2R) / (v * np.sin(ti * F.D2R))), o["inc"] - t["inc"], o["inc"], r / F.BEAM, o["chi2"], np.log10(v), o["eV"][k] / w / 2.3026, t["seed"]))
    T = np.array(T); use = (T[:, 3] >= 30) & (T[:, 3] <= 85) & (T[:, 4] >= 1)
    for nm, k in (("all fitted", np.ones(len(T), bool)), ("tilt 30 to 85", use), ("tilt 40 to 85", use & (T[:, 3] >= 40)), ("reach 3 beams or more", use & (T[:, 4] >= 3)), ("reach under 3 beams", use & (T[:, 4] < 3)), ("slower than 100 km/s", use & (T[:, 6] < 2)), ("faster", use & (T[:, 6] >= 2))):
        if k.sum() < 3: continue
        x = T[k]; print("  %-22s %3d  log speed at last ring, fit less true: middle %+.3f, scatter %.3f, worst %+.3f | before the tilt %+.3f, %.3f | tilt %+.1f, %.1f deg | listed error %.3f" % (nm, k.sum(), np.median(x[:, 0]), mad(x[:, 0]), x[np.argmax(abs(x[:, 0])), 0], np.median(x[:, 1]), mad(x[:, 1]), np.median(x[:, 2]), mad(x[:, 2]), np.median(x[:, 7])))
    b = T[abs(T[:, 0]) > .1]; print("  off by more than 0.1:", [(int(q[8]), round(q[0], 2), round(q[3]), round(q[4], 1)) for q in b])
