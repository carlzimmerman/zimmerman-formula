"""TCL3, one extra run without a vote (DEPARTURES.md D9). The stand-in for the field pushes along the cold pull at each place, so the pushes on all the cold matter do not add up to nothing, as those of a real field would (D6).
Here the sum is taken away: the mass-weighted mean push on all cold points, renewed whenever all points are summed (at least every 0.05 Gyr), is subtracted from each. Everything else is tcl3_lib.run, taken from its own source.
  python3 -W ignore -B tcl3_nonet.py -> _external_data/tcl3/runs/xcop_canonical_t0_s1_nonet.json, tcl3_nonet.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, types; sys.dont_write_bytecode = True
import numpy as np, tcl3_lib as L
SRC = open(L.HERE + "/tcl3_lib.py").read(); OLD = "ac[ci] -= (a0 * push(q / a0, D, eta) / q)[:, None] * ge\n"; assert SRC.count(OLD) == 1
NEW = "pp = (a0 * push(q / a0, D, eta) / q)[:, None] * ge; NET.see(pp, mt[i][ci], len(i) == len(x)); ac[ci] -= pp - NET.net\n"
class Net:
    net = np.zeros(3); size = []
    def see(s, pp, m, whole):
        if whole: s.net = (m[:, None] * pp).sum(0) / m.sum(); s.size.append(float(np.linalg.norm(s.net) / ((m * np.sqrt((pp * pp).sum(1))).sum() / m.sum() + 1e-30)))
M = types.ModuleType("tcl3_nonet_lib"); M.__file__ = L.HERE + "/tcl3_lib.py"; M.NET = Net(); exec(compile(SRC.replace(OLD, NEW), "tcl3_lib_nonet", "exec"), M.__dict__)
if __name__ == "__main__":
    S = M.lumpy("xcop", 1); o = M.run(S, "xcop", "canonical", tau=0, log=lambda z: print(z, flush=True)); p = L.BIG + "/runs/xcop_canonical_t0_s1_nonet"; np.savez_compressed(p + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), cold=o["_c"], m=o["_m"].astype(np.float32), body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]])
    o = {a: b for a, b in o.items() if a[0] != "_"}; o.update(seed=1, tag="_nonet"); json.dump(o, open(p + ".json", "w")); a = json.load(open(L.BIG + "/runs/xcop_canonical_t0_s1.json")); z = M.NET.size
    T = ["X-COP like, canonical, no loss, seed 1, with the sum of all pushes taken away: k_run at 100 kpc %+.2f; as it voted %+.2f" % (math.log(o["q"][1]), math.log(a["q"][1])), "the sum taken away was %.3f of the mean size of the push in the middle of the run's life, %.3f at the most" % (np.median(z), max(z)), "by radius 50 to 1000 kpc: %s; as it voted %s" % (" ".join("%+.2f" % math.log(q) for q in o["q"]), " ".join("%+.2f" % math.log(q) for q in a["q"])), "TCL3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"]
    print("\n".join(T)); open(L.HERE + "/tcl3_nonet.out", "w").write("\n".join(T) + "\n")
