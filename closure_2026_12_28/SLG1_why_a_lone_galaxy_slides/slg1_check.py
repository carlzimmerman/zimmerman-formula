"""SLG1's known answers.   python3 -W ignore -B slg1_check.py 1..7 | all"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import slg1 as s, numpy as np
from slg1 import G, A0; CK = s.BOX + "/check"; os.makedirs(CK, exist_ok=True); f = "canonical"; a0 = A0[f]; q = sys.argv[1]; w = lambda ok, t: print(("PASS " if ok else "FAIL ") + t, flush=True); lg = lambda o: np.log10(np.array(o["calm"])); X = lambda o: np.array([z["at"] for z in o])
def direct(x, m, t, e=.3): return np.array([G * ((m / (((x - p) ** 2).sum(1) + e * e) ** 1.5)[:, None] * (x - p)).sum(0) for p in t])
if q == "1":
    x, v, m, NS = s.start(f, 640000, off=(2., 0, 0)); y = x - np.median(x[:NS], 0); r = np.sqrt((y * y).sum(1)); calm = np.arange(len(m)) >= NS; a = s.Shells(4).pull(y, m, calm, a0, "0")[0]; g = np.random.default_rng(1); E = []
    for lo, hi in ((3, 10), (10, 30), (30, 100), (100, 200)): k = g.choice(np.flatnonzero(calm & (r > lo) & (r < hi)), 60); d = direct(y, m, y[k]); E.append(float(np.median(np.linalg.norm(a[k] - d, axis=1) / np.linalg.norm(d, axis=1))))
    w(max(E) < .03, "(1) the pull of the shells against the plain sum over all points, stars 2 kpc off the middle, 640,000 charges: off by %s in the middle at 3-10, 10-30, 30-100, 100-200 kpc, line 0.03" % " ".join("%.4f" % e for e in E))
if q == "2":        # third law and a moved halo
    x, v, m, NS = s.start(f, 640000, off=(0., 0, 0)); calm = np.arange(len(m)) >= NS; S = s.Shells(8); y = x.copy(); r = np.sqrt((x * x).sum(1)); n = {}
    for p in "SQA": y[:] = x; y[calm & (r < 20)] += (1., 0, 0); h = S.pull(y, m, calm, a0, p)[1]; n[p] = float(np.linalg.norm(h.mean(0)) / np.sqrt((h * h).sum(1)).mean())
    h0 = S.pull(x, m, calm, a0, "S"); y = x + (.5, 0, 0); far = (r[calm] > 10) & (h0[2] > 0); e = {p: float(np.median(np.linalg.norm(S.pull(y, m, calm, a0, p)[1] - h0[1], axis=1)[far] / h0[2][far])) for p in "SQA"}
    w(n["Q"] < .003 and max(e.values()) < .02, "(2) the inner 20 kpc of charge moved by 1 kpc: the push of the halo on itself, over its mean size: shortcut %.4f, own action %.4f (line 0.003), action on record to first order %.4f. A whole halo moved by 0.5 kpc: the push moves along, off by %.4f %.4f %.4f in the middle, line 0.02" % (n["S"], n["Q"], n["A"], e["S"], e["Q"], e["A"]))
if q in "3" + "4":      # quiet galaxy; energy
    for p in ("S", "Q", "A") if q == "3" else ("Q", "S"):
        x, v, m, NS = s.start(f, 80000, off=(0., 0, 0) if q == "3" else (2., 0, 0)); o, c = s.move(f, x, v, m, NS, push=p, T=2. if q == "3" else .5, meets=q == "3")
        if q == "3": d = np.abs(lg(o[-1]) - lg(o[0]))[1:].max(); w(d < .015 and o[-1]["rest"] > .97 and np.linalg.norm(X(o)[-1]) < 1, "(3) %s: a galaxy with nothing to disturb it, 2 billion years: charge inside 10 to 300 kpc moves by at most %.4f dex, line 0.015; at rest %.3f, line 0.97; off the middle by %.2f kpc, line 1" % (p, d, o[-1]["rest"], np.linalg.norm(X(o)[-1])))
        else: e = np.array([z["kin"] + z["pot"] + z["push"] for z in o]); k = max(z["kin"] for z in o); d = np.abs(e - e[0]).max() / k; (w(d < .02, "(4) own action, no meetings, stars 2 kpc off, half a billion years: the energy of all moves by %.4f of the energy of motion, line 0.02" % d) if p == "Q" else None)
if q == "5": x, v, m, NS = s.start(f, 80000, off=(3., 0, 0), nfw=True); o, c = s.move(f, x, v, m, NS, nfw=True, meets=False, T=3.); a = X(o)[:, 0]; w(abs(a[-5:]).mean() < 1., "(5) an ordinary halo with random speeds of its own, no push, stars 3 kpc off: after 3 billion years %.2f kpc, line 1" % abs(a[-5:]).mean())
if q == "6": x, v, m, NS = s.start(f, 80000, off=(1., 0, 0)); o, c = s.move(f, x, v, m, NS, push="Q", T=5., extra=1500.); d = np.linalg.norm(X(o), axis=1).max(); w(d > 20, "(6) sabotage, the stars pushed away from the middle of all mass, stronger the farther they are: off by %.1f kpc, must be over 20" % d)
if q == "7":
    x, v, m, NS = s.start(f, 80000, off=(0., 0, 0)); D = []
    for dt in (.002, .0005): o, c = s.move(f, x, v, m, NS, push="S", T=.5, dt=dt); D.append(o[-1]["rest"])
    w(D[0] < .9 and D[1] > .97, "(7) the step must be seen: at rest after half a billion years %.3f with GIC1's step in this program, %.3f with a quarter of it" % tuple(D))
if q == "all": L = [open("%s/%d.txt" % (CK, k)).read().strip() for k in range(1, 8)]; print("\n".join(L + [s.END])); open(s.ME + "/slg1_check.out", "w").write("\n".join(L + [s.END]) + "\n")
