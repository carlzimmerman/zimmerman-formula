"""Part B, before the real pairs: both readings of the skies that ask each star's RUWE; list by list.  python3 -B partB_skies.py FOOT LIST"""
from skiesD import *
f, l = sys.argv[1:3]; K = Kind(l, f); M = members(K); o = {"t": K.base("strong", case="ruwe") - K.base("strong").mean()}
for h, g in (("N", "N"), ("B", "B_" + f)): V = np.exp(sky(l, g, "ruwe").astype(float)); o["m" + h + "0"] = RD.matched(V, M); o["f" + h + "0"] = RD.fitted(V, get(l)["L"], f, keep(l))
np.savez(os.path.join(TMP, "D_ruwe_%s_%s.npz" % (f, l)), **o)
