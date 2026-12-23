"""LHL1B: why check (a) misses 0.1 for FAST and OUT. The moved pairs are the same, the random lines of sight are not (OPR12 re-orders its list, so the same seed gives other directions). python3 -B lhl1b_whyfail.py -> .out"""
from lhl1b_score import *; import lhl1b_score as Z
def main():
    cs = [("none", 0)] + have; kk = lambda c: [(f, "main", c, 1.) for f in (FT if c[0] != "none" else FT[:1])]
    for nm, s in (("ASIS", "one|0"), ("OUT", "none|0")):
        for c in cs:
            for a in kk(c):
                m = np.log(np.array(rd(*a, s))); o = np.log(np.array(json.load(open(f"{Q.SRC}/mv/" + os.path.basename(fn(*a))))[nm])); d = m - o; P(f"{nm} {a[0]} {c[0]} {c[1]:g}: ln width, mine less OPR12's, by ring: mean of 13 draws {np.round(d.mean(0), 3).tolist()} +- {np.round(d.std(0, ddof=1) / 13 ** .5, 3).tolist()}; scatter of one draw {np.round(d.std(0, ddof=1), 3).tolist()}; published draw {np.round(d[0], 3).tolist()}")
    S = json.load(open(HERE + "/lhl1b_score.json"))["all"]; sk = np.load(Q.SRC + "/sky.npz")["w"]; d = np.array([[np.log(json.load(open(f"{OWN}/sky_{i}_{k}.json"))["none|0"]) for k in WS.SD] for i in range(len(WS.DR))]) - np.log(sk[:, :, 2]); P(f"the skies without orphans, mine against OPR12's: largest difference in ln {np.abs(d).max():.1e}")
    # scores with OPR12's moved lists put in the place of mine, all else mine
    Z0 = np.load(os.path.join(EX0, "wgh1", "score.npz")); r = light(); D = Z0["D"].copy(); ar = lambda q: np.array([[np.log(json.load(open(f"{OWN}/sky_{i}_{k}.json"))[q]) for k in WS.SD] for i in range(len(WS.DR))]); D[:, :, 0] += ar("one|0") - ar("none|0"); od = lambda f, n, c, al: json.load(open(f"{Q.SRC}/mv/" + os.path.basename(fn(f, n, c, al))))["OUT"]; p = np.array(Z0["p"], float)
    for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(od("canonical", "back first" if n == "back first" else "main", ("none", 0), 1.))
    d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; KP.ALPHA = tuple((n, al / r["none"], er) for n, al, er in NEWW); L = []
    for f in FT:
        for c in [c for c in have if c[0] != "one"]:
            R = {(f, n, c, 1., 0, False): od(f, n, c, 1.) for n in WS.FR}
            for (_, a0, _e), (_, a1, _e1) in zip(AL0, KP.ALPHA): R[f, "main", c, a1, 0, False] = od(f, "main", c, a0); R["canonical", "main", None, a1, 0, False] = od("canonical", "main", ("none", 0), a0)
            g = KP.grade(R, f, c, 0)[0][0]; L.append(abs(g - ST0["OUT|" + key(f, c)]["S"])); P(f"OUT {f} {c[0]} {c[1]:g}: score with OPR12's directions {g:.3f}, stored {ST0['OUT|' + key(f, c)]['S']:.3f}, with mine {S['none|0|' + key(f, c)]['S']:.3f}")
    P(("PASS" if max(L) < .02 else "FAIL") + " with OPR12's own directions the stored OUT scores come back"); open(HERE + "/lhl1b_whyfail.out", "w").write("\n".join(Z.LG) + "\n")
main()
