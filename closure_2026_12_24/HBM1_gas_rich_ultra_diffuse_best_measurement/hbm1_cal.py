"""After the fact: B's published widths raised by what the fake lines ask for (2 log W + 0.05, + 0.08 or + 0.11), alone and joined with A."""
import sys, os, json, pickle, warnings; warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np, hbm1_lib as L
W = os.path.join(L.REPO, "_external_data", "hbm1"); ft = sys.argv[1]
for x in sys.argv[2:]:
    what, c = x.split("="); c = float(c); B = L.sample_B()
    for r in B: r["W"] *= 10 ** (c / 2); r["eW"] *= 10 ** (c / 2)
    SB = L.Sample(B, np.array([L.width_like(r["W"], r["eW"], L.W50B) for r in B]), "B"); SB.setV(ft, L.lawg(SB.Mb, SB.R, L.A0[ft]))
    SA = pickle.load(open(W + "/samples.pkl", "rb"))["SA"] if what == "joint" else None
    lp, fr = L.make_lp(SA, SB, ft); ch, d = L.sample(lp, fr, nw=48, nstep=2600, burn=1000, seed=9)
    json.dump(dict(lab=f"cal:{ft}:{x}", post=L.summ(ch, fr), diag=d, sd=float(ch[:, 0].std())), open(f"{W}/run_cal_{ft}_{what}_{c:.2f}.json", "w")); print(ft, x, L.summ(ch, fr)["D"], d, flush=True)
