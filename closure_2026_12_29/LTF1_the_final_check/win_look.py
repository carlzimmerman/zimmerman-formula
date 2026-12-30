"""LTF1, after the grade: two looks at the clean pass. No vote; nothing in a program of the vote is changed.   python3 -W ignore -B win_look.py guard GAL ORB DRAW | first SET GAL ORB DRAW | show
guard: the same run of set J once more, with the guard's acts sorted: bit without push (its shape has no weight), number too large, number not valid. For the last two 100 times the weight is added up: a bit was at or below 100 one step before.
first: the first program with LTS3's rule (join=3) and shapes to l = 8, on the orbits and draws where it had left the lines with l = 4.
The first time I left join at its default, which is LTS1's law, the first version of the rule; those runs are kept as lts1law_*.json and shown as what they are"""
import os, sys, json, math, glob, ctypes; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); X = ROOT + "/_external_data/ltf1"; W = X + "/win/"
def put(z, p): json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); print(os.path.basename(p), "%.0f s" % z["sec"], flush=True)
old = lambda z: sum(math.log10(sum(e[k][0] for k in ("stars", "g", "c", "b"))) for e in z["out"][-5:]) / 5
if sys.argv[1] == "guard":
    import second; g, o, d = sys.argv[2], sys.argv[3], int(sys.argv[4]); a = "if(!(S<=100)){gd[0]+=1;"; assert second.SRC.count(a) == 1 and second.SRC.count("/* set J: shapes h") == 1
    second.SRC = second.SRC.replace("/* set J: shapes h", "d GX[6];\n/* set J: shapes h").replace(a, a + "if(!(vw[q_]>0))GX[0]+=1;else if(S==S){GX[1]+=1;GX[3]+=100*vw[q_];}else{GX[2]+=1;GX[4]+=100*vw[q_];}"); keep = []; L0 = second.lib
    second.lib = lambda *a, **k: keep.append(L0(*a, **k)) or keep[-1]
    z = second.run("J", g, o, 80000, d, say=False); G = list((ctypes.c_double * 6).in_dll(keep[-1], "GX")); put(dict(z, GX=G), W + "guard_%s_%s_d%d.json" % (g, o, d))
elif sys.argv[1] == "first":
    s, g, o, d = *sys.argv[2:5], int(sys.argv[5]); sys.path.insert(0, ROOT + "/closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it"); import lts3; n = lts3.load(False, "first"); n["BOX"] = W + "raw"; os.makedirs(n["BOX"], exist_ok=True)
    z = dict(n["one"](s, g, o, 80000, tag="_l8_join3_d%d" % d, draw=d, L=8, join=3), set=s); assert o == "alone" or max(e["let"] for e in z["out"]) > 0, "the rule of LTS3 is not on"; put(z, W + "first_%s_%s_%s_d%d.json" % (s, g, o, d))
else:
    print("Guard of set J, the same runs once more: is the run the same; acts on bits without push, too large, not valid; the most the last two can have thrown away over the push's energy at the start (line 0.01)")
    for p in sorted(glob.glob(W + "guard_*.json")):
        z = json.load(open(p)); y = json.load(open("%s/runs8/J_%s_%s_80000_d%d.json" % (X, z["gal"], z["orb"], z["draw"]))); G = z["GX"]; print("  %s %s draw %d: %s | %d, %d, %d | %.1e, %.1e" % (z["gal"], z["orb"], z["draw"], "the same in every number" if z["out"] == y["out"] else "NOT THE SAME", *G[:3], G[3] / z["U0"], G[4] / z["U0"]))
    for nm, h in (("first", "First program with LTS3's rule, inner mass in the cluster less alone, same draw, dex, shapes to l = 8; beside it LTS3's own run with l = 4"), ("lts1law", "The same program with LTS1's law, the first version of the rule, l = 8 (run by mistake; LTS1 had -0.28 to -0.34)")):
        print(h); T = {}
        for p in glob.glob(W + nm + "_*.json"): z = json.load(open(p)); T[z["set"], z["gal"], z["orb"], z["draw"]] = old(z)
        for k in sorted(T):
            if k[2] != "alone" and (k[0], k[1], "alone", k[3]) in T:
                q = [ROOT + "/_external_data/lts3/%s_%s_%s_80000%s.json" % (k[0], k[1], b, t) for b, t in ((k[2], "_v%d" % k[3]), ("alone", {2: "", 3: "_d3"}.get(k[3], "?")))]; b = " (l = 4: %+.3f)" % (old(json.load(open(q[0]))) - old(json.load(open(q[1])))) if nm == "first" and all(map(os.path.exists, q)) else ""; print("  set %s %s %s draw %d: %+.3f%s" % (*k, T[k] - T[k[0], k[1], "alone", k[3]], b))
