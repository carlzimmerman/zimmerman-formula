"""GWP4, after the fact: the groups of galaxies weighed on ordinary halos, no push and no loss, as the clusters' control is. No vote; written after the groups had missed.
python3 -W ignore -B gwp4_groups_control.py -> gwp4_groups_control.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import gwp4_follow as Z; from gwp4_lib import *; import gwp_groups as GG; from concurrent.futures import ProcessPoolExecutor
D, LG = BIG + "/fo", []
def one(a):
    st, e = a; p = D + "/ctl_group%d_e%g.json" % (st, e)
    if not os.path.exists(p): fall(0); o = L.cluster(GG.body(st), "canonical", 0, .35, e, push=0.); json.dump(o, open(p, "w"))
    return json.load(open(p))
if __name__ == "__main__":
    J = [(st, e) for e in (.4, .25, .6) for st in (1, 2)]
    with ProcessPoolExecutor(6) as ex: O = dict(zip(J, ex.map(one, J)))
    for f in FT:
        for e in (.4, .25, .6):
            v = []
            for st in (1, 2):
                o = O[st, e]; rad = GG.RR if len(o["q"]) == 8 else T.RAD; a = T.A0[f] / T.A0["canonical"]; K, b = np.array(o["K"]) / a, np.array(o["b"]) / a; v.append(GG.miss(f, K / T.KL(b), st))
            LG.append("%-9s ordinary halos, no push, history %.2f: measured over model %+.3f to %+.3f dex" % (f, e, min(v), max(v)))
    LG.append("GWP4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); print("\n".join(LG)); open(HERE + "/gwp4_groups_control.out", "w").write("\n".join(LG) + "\n")
