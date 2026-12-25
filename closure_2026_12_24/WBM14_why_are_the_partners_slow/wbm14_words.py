#!/usr/bin/env python3
"""WBM14: the words by the rules.
python3 -B wbm14_words.py A       reads the real pairs of the three pools (wbm14_kind.run), all rows
python3 -B wbm14_words.py CD      from the files of wbm14_teach.py       python3 -B wbm14_words.py B     from the files of wbm14_foretell.py
python3 -B wbm14_words.py try     C and D with made-up skies in the place of the real pairs (test of this program; how often each word comes)"""
from wbm14_kind import *
from wbm13_weak import gapword, GP
from wbm14_teach import GROUP
GS = list(GROUP) + ["everything"]; show = lambda x: " / ".join("%+.3f +- %.3f" % tuple(q) for q in x)


def wordA(Q):
    """Q[f] = (T, its error, I, its error, error of T - I)"""
    k = [I / e < -3 and abs(T - I) < 2.5 * d for T, _, I, e, d in Q]; l = [abs(I) < 2 * e and abs(T - I) >= 2.5 * d for T, _, I, e, d in Q]; p = [I / e < -3 and abs(T - I) >= 2.5 * d and I > T for T, _, I, e, d in Q]
    return "KIND" if all(k) else "LUCK" if all(l) else "IN PART" if all(p) else "CANNOT TELL"


def partA(cu, zones=ZA, only=None, O=None):
    Q = []; show_ = []
    for f in FOOTS:
        o = O[f] if O else run(f, cu, True, quiet=True)
        for z in ZA: o[z]["err"] = {k: max(o[z]["sd"][k], o[z]["boot"][k]) for k in POOL}
        v = joint(o, lambda z, k: o[z]["real"][k], zones); s = joint(o, lambda z, k: o[z]["sky"][k] - o[z]["mean"][k], zones); g = joint(o, lambda z, k: 1., zones); up = {k: np.sqrt(joint_err(o, k, zones)) for k in ("T", "I", "middle", "close")}; i = only or "I"; Q.append((v["T"], up["T"], v[i], up[i], float(np.hypot(up["T"], up[i])))); show_.append((v, up, o))
    return Q, show_


def joint_err(O, k, zones):
    """variance of a joint number from the errors of its parts (pools and zones hold different pairs)"""
    e = lambda z, p: O[z]["err"][p]; u = {z: e(z, "strong") ** -2 for z in zones}; t = sum(u.values()); u = {z: x / t for z, x in u.items()}; p = lambda z: e(z, "strong") ** 2 if k == "T" else 1 / (e(z, "middle") ** -2 + e(z, "close") ** -2) if k == "I" else e(z, k) ** 2; return sum(u[z] ** 2 * p(z) for z in zones)


def load_teach(f, cu): fs = sorted(x for x in os.listdir(O14) if x.startswith("teach_%s_%s_" % (f, cu))); q = [np.load(os.path.join(O14, x)) for x in fs]; return {k: np.concatenate([x[k] for x in q]) for k in q[0].files}


def tw(D): e = D["N|T"].std(0, ddof=1) ** -2; return e / e.sum()


def partC(D, J, w):
    """share explained, group by group: J real or a made-up sky"""
    o = {}
    for g in GS: s = D["N|says|" + g]; m, e = s.mean(0), s.std(0, ddof=1); b = np.maximum(e, J["boot"][g]) if "boot" in J else e; o[g] = (float(((np.array(J["says"][g]) - m) * w).sum()), float(np.sqrt(((w * b) ** 2).sum()) if "boot" in J else ((s - m) @ w).std(ddof=1)))
    return o


def wordC(R, T):
    """R[f][group] = (explained, error), T[f]"""
    big = lambda g: all(R[i][g][0] <= .5 * T[i] and R[i][g][0] / R[i][g][1] <= -3 for i in range(2)); n = [g for g in GROUP if big(g)]
    if n: return "NAMED: " + ", ".join(n)
    if big("everything"): return "SEVERAL TOGETHER"
    if all(abs(R[i]["everything"][0]) < 2 * R[i]["everything"][1] or abs(R[i]["everything"][0]) < .25 * abs(T[i]) for i in range(2)): return "NOT NAMED"
    return "CANNOT TELL"


def partD(f, D, J, t="off", zones=ZA):
    j = [ZA.index(z) for z in zones]; return {k: share(f, {z: J[t][z][k] for z in zones}, {z: D["N|%s|%s" % (t, k)][:, i] for z, i in zip(zones, j)}, {z: D["B|%s|%s" % (t, k)][:, i] for z, i in zip(zones, j)}, k, zones) for k in STEPS}


def shareword(q, k, extra=(0, 0)):
    N, B = [], []
    for i, f in enumerate(FOOTS): a = q[i][k]; N.append(abs(a["A"]) / np.hypot(abs(a["A"] / a["zN"]) if a["zN"] else a["err"], extra[i])); B.append(abs(a["A"] - 1) / np.hypot(abs((a["A"] - 1) / a["zB"]) if a["zB"] else a["err"], extra[i]))
    for near, far, nm in ((N, B, "NEWTON"), (B, N, "THE BOOST")):
        if max(near) < 2 and min(far) >= 2: return ("FAVOURS " if min(far) >= 3 else "LEANS ") + nm, np.round(N, 1), np.round(B, 1)
    return "CANNOT TELL", np.round(N, 1), np.round(B, 1)


if __name__ == "__main__":
    if sys.argv[1] == "A":
        ROWS = (("p20", ZA, None, "main"), ("p20", ZA, "middle", "middle pairs alone"), ("p20", ZA, "close", "close pairs alone"), ("p20", ("R", "N"), None, "far and never-used alone"), ("p20", ("U", "R"), None, "old lists alone"), ("p20", ("N",), None, "never-used alone"), ("all", ZA, None, "double-looking pairs left in"), ("p20ruwe", ZA, None, "both RUWE below 1.05"), ("p20faint", ZA, None, "both stars beyond MG 4")); C = {}; w0 = None
        for cu, zs, only, nm in ROWS:
            if cu not in C: C[cu] = {f: run(f, cu, True, quiet=True) for f in FOOTS}
            Q, S = partA(cu, zs, only, C[cu]); w = wordA(Q); w0 = w0 or w; print("%-30s T %s   other pairs %s   -> %s%s" % (nm, show([q[:2] for q in Q]), show([q[2:4] for q in Q]), w, "" if w == w0 else "   (another word)"))
            if nm == "main":
                for f, (v, up, o) in zip(FOOTS, S):
                    print("    %s: middle %+.4f +- %.4f, close %+.4f +- %.4f; they differ by %.1f errors" % (f, v["middle"], up["middle"], v["close"], up["close"], abs(v["middle"] - v["close"]) / np.hypot(up["middle"], up["close"])))
                    for z in ZA: print("       %s  " % z + "   ".join("%s %+.4f +- %.4f (skies %.4f, resampled %.4f)" % (k, o[z]["real"][k], o[z]["err"][k], o[z]["sd"][k], o[z]["boot"][k]) for k in POOL))
        if not os.environ.get("FAKE"): json.dump({f: {z: {k: C["p20"][f][z][k] for k in ("real", "err", "sd", "boot")} for z in ZA} for f in FOOTS}, open(os.path.join(HERE, "wbm14_kind.json"), "w"), indent=1)
    elif sys.argv[1] == "CD":
        W0 = None
        for tag, nm in (("p20", "main"), ("p20middle", "taught by middle pairs alone"), ("p20close", "taught by close pairs alone"), ("p20faint", "both stars beyond MG 4"), ("all", "double-looking pairs left in"), ("p20noangle", "afterwards, no vote: angle apart not taught"), ("p20middlenoangle", "afterwards, no vote: angle apart not taught, middle pairs alone")):
            fs = [os.path.join(HERE, "wbm14_teach_%s_%s.json" % (f, tag)) for f in FOOTS]
            if not all(os.path.exists(x) for x in fs): print(nm, "not there"); continue
            J = [json.load(open(x)) for x in fs]; D = [load_teach(f, tag) for f in FOOTS]; w = [tw(d) for d in D]; R = [partC(d, j, u) for d, j, u in zip(D, J, w)]; T = [float(((np.array(j["T"]) - d["N|T"].mean(0)) * u).sum()) for d, j, u in zip(D, J, w)]; To = [float(((np.array(j["Toff"]) - d["N|Toff"].mean(0)) * u).sum()) for d, j, u in zip(D, J, w)]; toe = [((d["N|Toff"] - d["N|Toff"].mean(0)) @ u).std(ddof=1) for d, u in zip(D, w)]
            print("%s\n  C: partners minus all strong %s; left when all that was taught is off %s -> %s" % (nm.upper(), " / ".join("%+.4f" % t for t in T), show(list(zip(To, toe))), wordC(R, T)))
            [print("       %-34s %s" % (g, show([r[g] for r in R]))) for g in GS]
            qon, qoff = ([partD(f, d, j, t) for f, d, j in zip(FOOTS, D, J)] for t in ("on", "off")); g0, g1 = [gap(q) for q in qon], [gap(q) for q in qoff]; print("  D: gap before %s, after %s -> %s" % (show(g0), show(g1), gapword(g1)))
            [print("       %-8s before %s, after %s -> %s %s %s" % ((k, show([(q[k]["A"], q[k]["err"]) for q in qon]), show([(q[k]["A"], q[k]["err"]) for q in qoff])) + shareword(qoff, k))) for k in ("fit", "matched")]; [print("       lists %-4s gap after %s; fit %s; matched %s" % (n, *[show(x) for x in zip(*[(lambda q: (gap(q), (q["fit"]["A"], q["fit"]["err"]), (q["matched"]["A"], q["matched"]["err"])))(partD(f, d, j, "off", zs)) for f, d, j in zip(FOOTS, D, J)])])) for n, zs in GP if n != "all"]
    elif sys.argv[1] == "try":
        from collections import Counter
        D = [load_teach(f, sys.argv[2]) for f in FOOTS]; w = [tw(d) for d in D]; n = len(D[0]["N|T"]); print("skies", n, "weights of the lists", [x.round(2) for x in w]); print("one sky's error of partners - all %s; left after teaching %s" % tuple([(d[k] @ u).std(ddof=1).round(4) for d, u in zip(D, w)] for k in ("N|T", "N|Toff"))); [print("   error of what is taught, %-34s %s" % (g, [((d["N|says|" + g]) @ u).std(ddof=1).round(4) for d, u in zip(D, w)])) for g in GS]
        for t in ("on", "off"):
            for h in "NB":
                q = [[partD(f, d, {t: {z: {k: d["%s|%s|%s" % (h, t, k)][i, j] for k in STEPS} for j, z in enumerate(ZA)}}, t) for i in range(n)] for f, d in zip(FOOTS, D)]; g = [[gap(x) for x in y] for y in q]; print("taught line %s, made-up %s: fit %s, matched %s, gap %s +- %s" % (t, dict(N="Newton", B="law")[h], *[[round(float(np.mean([x[k]["A"] for x in y])), 2) for y in q] for k in ("fit", "matched")], [round(float(np.mean([x[0] for x in y])), 2) for y in g], [round(y[0][1], 2) for y in g]), dict(Counter(gapword(x) for x in zip(*g))))
    else:
        for tag in ("p20", "all"):
            J = [json.load(open(os.path.join(HERE, "wbm14_ruwe_%s_%s.json" % (f, tag)))) for f in FOOTS]; g = [j["all"]["gap"] for j in J]; print("PART B, skies whose hidden stars ask colours and RUWE,", dict(p20="double-looking pairs out", all="all pairs")[tag] + ": gap", show(g), "->", gapword(g), "; " + "; ".join("%s %s -> %s" % (k, show([(j["all"][k]["A"], j["all"][k]["err"]) for j in J]), shareword([j["all"] for j in J], k)[0]) for k in ("fit", "matched"))); [print("     lists %-4s gap %s" % (n, show([j[n]["gap"] for j in J]))) for n in ("old", "new", "near", "far")]
