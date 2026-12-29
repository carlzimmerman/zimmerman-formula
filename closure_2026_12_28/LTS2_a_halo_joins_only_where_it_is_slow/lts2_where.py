"""LTS2, beside the page, written after the vote was read: where does the inner charge go in the runs that 'slip' by the page's count (own charge inside 4/3 Re below half of its start)? TAKEN: at least half of the loss is found there as the cluster's charge. OUT: it left.
python3 -B lts2_where.py"""
import json, glob, os, sys, numpy as np; ME = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.dirname(os.path.dirname(ME)) + "/_external_data/lts2/"; out = []; N = {}
def P(s): print(s); out.append(s)
KIND = {"_c1": "vote", "_c1d3": "vote", "_r1": "rows", "_r2": "rows", "_r3": "rows", "_c2": "change 2", "_h1": "hard", "_h2": "hard", "_h5": "hard", "_h6": "hard", "_h7": "hard"}
P("run; time; place in the cluster, kpc; last turning points of the orbit before it, kpc; own and taken-over charge inside, share of the start, 0.3 before, then and 0.2 after; all mass inside then and at the end")
for p in sorted(glob.glob(BOX + "[PJ]_*_80000_*.json") + glob.glob(BOX + "[PJ]_*_240000_*.json")):
    b = os.path.basename(p)[:-5]; t = "_" + b.split("_")[-1]
    if t not in KIND or "alone" in b: continue
    o = json.load(open(p))["out"]; s = o[0]["g"][0]; g, c = [np.array([e[q][0] for e in o]) / s for q in "gc"]; R = np.array([e["at"] for e in o]); al = np.array([sum(e[q][0] for q in ("stars", "g", "c", "b")) for e in o]); al = al / al[0]; k = np.flatnonzero(g < .5); orb = b.split(b.split("_")[1] + "_")[1].split("_80000")[0].split("_240000")[0]; key = (KIND[t], b[0], b.split("_")[1], orb); N.setdefault(key, []).append("-")
    if not len(k): continue
    k = k[0]; i, j = max(0, k - 3), min(k + 2, len(o) - 1); w = "TAKEN" if c[k:j + 1].max() - c[max(0, k - 10):k + 1].min() >= .5 * (g[i] - g[k]) else "OUT"; N[key][-1] = w; tp = [int(R[q]) for q in range(1, k + 1) if q + 1 < len(R) and R[q] >= R[q - 1] and R[q] > R[q + 1]]
    P("  %-32s %-5s %.1f %4.0f %-14s | %.2f %.2f %.2f | %.2f %.2f %.2f | %.2f %.2f" % (b, w, o[k]["t"], R[k], tp[-3:], g[i], g[k], g[j], c[i], c[k], c[j], al[k], al[-1]))
P("\ncount: kind, set, galaxy, orbit: each run ('-': keeps its inner charge)")
for k in sorted(N): P("  %-9s %s %s %-10s %s" % (*k, " ".join(N[k])))
q = [w for k, v in N.items() if k[0] in ("vote", "change 2") for w in v]; P("\nthe page's 36 runs: %d TAKEN, %d OUT, %d keep it" % (q.count("TAKEN"), q.count("OUT"), q.count("-"))); open(ME + "/lts2_where.out", "w").write("\n".join(out) + "\n")
