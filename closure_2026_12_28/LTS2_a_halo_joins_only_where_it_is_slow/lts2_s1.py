"""A1, S1: is the slide chance, or did the mended finder bring it? Set P, 3e10, round orbit, own halo kept, LTS1's law, draws 3 to 6, each with LTS1's finder and with the mended one.   python3 -B lts2_s1.py run LANES | read"""
import sys, os, json, math, subprocess, time; from concurrent.futures import ThreadPoolExecutor; import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); L1 = os.path.dirname(ME) + "/LTS1_the_last_two_sets_each_as_one"; X = os.path.dirname(os.path.dirname(ME)) + "/_external_data"; BOX = X + "/lts2"; S = "P_3e10_round500_80000"
def run(a):
    w, d = a; t = "_S1%s%d" % (w, d)
    if os.path.exists("%s/%s%s.json" % (BOX, S, t)): return
    c = [ME + "/lts2.py", "run", "P", "3e10", "round500", "80000", "tag=%r" % t, "over=0", "draw=%d" % d] if w == "m" else ["-c", "import sys; sys.path.insert(0, %r); import lts1 as Q; Q.BOX = %r; Q.one('P', '3e10', 'round500', 80000, tag=%r, draw=%d, over=0)" % (L1, BOX, t, d)]
    r = subprocess.run([sys.executable, "-W", "ignore", "-B"] + c, stdout=open("%s/logs/%s%s.log" % (BOX, S, t), "w"), stderr=subprocess.STDOUT, env={**os.environ, "NT": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}); print(time.strftime("%H:%M"), t, "exit", r.returncode, flush=True)
def read():
    M = lambda z: np.array([math.log10(max(sum(e[k][0] for k in ("stars", "g", "c", "b")), 1.)) for e in z["out"]]); up = lambda z: float(M(z)[-5:].mean() - M(z)[0]); J = lambda p: json.load(open(p)); L = []; T = {}
    a = float(np.mean([up(J("%s/P_3e10_alone_80000%s.json" % (BOX, t))) for t in ("", "_d3")]))
    for w, nm, p2 in (("o", "LTS1's finder", X + "/lts1/%s_k5.json" % S), ("m", "mended finder", "%s/%s_K2b.json" % (BOX, S))):
        for d in range(2, 7):
            z = J(p2 if d == 2 else "%s/%s_S1%s%d.json" % (BOX, S, w, d)); g, s = [np.array([e[k][0] for e in z["out"]]) / z["out"][0][k][0] for k in ("g", "stars")]; k = np.flatnonzero((g < .5) & (s > .5)); T[w, d] = (len(k) > 0, up(z) - a)
            L.append("%s, draw %d: %s; inner mass %+.3f dex; own cold mass there at its lowest %.2f of the start, stars %.2f; halo's middle at most %.1f kpc from the stars'" % (nm, d, "SLIDES at %.1f" % z["out"][k[0]]["t"] if len(k) else "stays", T[w, d][1], g.min(), s.min(), max(e["away"] for e in z["out"])))
    o, m = [sum(T[w, d][0] for d in range(2, 7)) for w in "om"]; q = [v[1] for v in T.values() if not v[0]]; ok = all(abs(v + .010) < .03 for v in q)
    L.append("slides: %d of 5 with LTS1's finder, %d of 5 with the mended one. S1: %s" % (o, m, "CHANCE" if o else "OURS" if m >= 3 else "OPEN")); L.append("%s runs that stay lie within 0.03 of -0.010: %s" % ("PASS" if ok else "FAIL", " ".join("%+.3f" % v for v in q))); print("\n".join(L)); open(ME + "/lts2_s1.out", "w").write("\n".join(L) + "\n"); return o > 0 and ok
if __name__ == "__main__":
    if sys.argv[1] == "run": list(ThreadPoolExecutor(int(sys.argv[2])).map(run, [(w, d) for d in range(3, 7) for w in "om"])); print("S1 DONE")
    else: read()
