"""After the fact: is the joint A + C number settled? New seeds on the page's grid (33 x 33) and on a finer one (65 x 97). usage: hbm2_mix.py FOOTING GRID SEED"""
import sys, json, numpy as np, pickle, hbm2; L = hbm2.L
ft, gr, sd = sys.argv[1], sys.argv[2], int(sys.argv[3]); d = pickle.load(open(hbm2.W + "/samples.pkl", "rb")); A, C = d["SA"], d["C"]
if gr == "fine":
    L.SF, L.TF = np.linspace(4, 12, 65), np.linspace(.02, .8, 97); L.F50A, L.F50B = L.up(L.W50A), L.up(L.W50B)
    for S, rows in ((A, L.sample_A()), (C, hbm2.rows_C())): S.LL = L.up(np.maximum(np.array([L.line_like(r["v"], r["f"], r["rms"], r["cz"]) for r in rows]), -60.))
lp, fr = L.make_lp(A, C, ft, dict(dF=0.)); c, g = L.sample(lp, fr, nw=64, nstep=6000, burn=2000, seed=sd); p = L.summ(c, fr)
json.dump(dict(lab=f"{ft} {gr} {sd}", post=p, diag=g, sd=float(c[:, 0].std())), open(f"{hbm2.W}/mix_{ft}_{gr}_{sd}.json", "w")); np.save(f"{hbm2.W}/mix_{ft}_{gr}_{sd}.npy", c[::40])
print(ft, gr, sd, "D", p["D"], "rt", p["rt"], "sig", p["sig"], "f", p["f"], "acc %.2f drift %.2f" % (g["acc"], g["drift"]), flush=True)
