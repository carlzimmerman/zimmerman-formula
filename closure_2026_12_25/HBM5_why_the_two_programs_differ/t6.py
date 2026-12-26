"""both programs' line term against the referee, before and after the finer steps"""
import both, os, pickle, numpy as np
pts, out = pickle.load(open(both.W + "/ref_line.pkl", "rb")); b = both.P2("C", "canonical"); a = both.P1("C", "canonical"); g = b.data["C"]; sn = b.ld.sn(g, g["W50"]); rf = {}
for w in ("first", "second"): rf[w] = out[w, 1][1].copy(); rf[w][:, [j for j in range(44) if os.path.exists(f"{both.W}/ref_{w}_2_{j:02d}.npy")]] = out[w, 2][1]
def show(n, m, w): x = np.array([m.each(p)["Cnum"] for p in pts]) - rf[w]; x -= x.mean(0); k = np.argsort(-abs(x).max(0))[:4]; print(f"{n:16s} sum over 44 {x.sum(1).round(2)} middle to middle {(x[1]-x[0]).sum():+.2f} worst {[(g['id'][j], round(sn[j]), abs(x[:, j]).max().round(3)) for j in k]}")
show("first, as was", a, "first"); f = both.W + "/LL1_C_3.npy"
if os.path.exists(f): h = a.h; o = a.X["C"]; a.X["C"] = h.S3(o.S, np.load(f).astype(float), h.SG, h.TG); show("first, repaired", a, "first")
show("second, as was", b, "second"); f = both.W + "/K2_C_3_1.npy"
if os.path.exists(f): b.M.d["C"]["K"] = np.ascontiguousarray(np.load(f)); b.M.cK.clear(); show("second, repaired", b, "second")
