"""After the fact: the page's dense tables without the galaxies above signal to noise 40, which alone pin the turbulence and rise that the model shares between all. usage: FOOTING SAMPLE"""
import sys, json, pickle, numpy as np, hbm2; L = hbm2.L; ft, s = sys.argv[1:]; d = pickle.load(open(hbm2.W + "/dense.pkl", "rb")); L.SF, L.TF, L.F50A, L.F50B = np.linspace(4, 12, 17), np.linspace(.02, .8, 27), d["F50A"], d["F50B"]
C = hbm2.rows_C(); k = np.array([r["snc"] / r["W"] ** .5 < 40 for r in C]); S = d["C"].take(k); sa = np.array(d["A"].own) < 40
lp, fr = L.make_lp(d["A"].take(sa) if "A" in s else None, S, ft, dict(dF=0.)); c, g = L.sample(lp, fr, nw=48, nstep=3500, burn=1200, seed=5); p = L.summ(c, fr)
json.dump(dict(lab=f"{ft}:{s}", post=p, diag=g, sd=float(c[:, 0].std())), open(f"{hbm2.W}/faint_{ft}_{s}.json", "w"))
print(ft, s, "left out: C", int((~k).sum()), "A", int((~sa).sum()), "D", p["D"], "sd %.3f" % c[:, 0].std(), "rt", p["rt"], "sig", p["sig"], "f", p["f"], "drift %.2f" % g["drift"], flush=True)
