"""which piece of the second program's line term is off: its own tables, its fine tables, and the repaired tables, against the referee"""
import both, pickle, numpy as np
pts, out = pickle.load(open(both.W + "/ref_line.pkl", "rb")); b = both.P2("C", "canonical"); g = b.data["C"]; sn = b.ld.sn(g, g["W50"]); rf = out["second", 1][1].copy()
J2 = [j for j in range(44) if __import__("os").path.exists(f"{both.W}/ref_second_2_{j:02d}.npy")]; rf[:, J2] = out["second", 2][1]
def show(n, m): x = np.array([m.each(p)["Cnum"] for p in pts]) - rf; x -= x.mean(0); w = np.argsort(-abs(x).max(0))[:4]; print(f"{n:14s} sum {x.sum(1).round(2)} middle to middle {(x[1]-x[0]).sum():+.2f} worst {[(g['id'][j], round(sn[j]), abs(x[:, j]).max().round(3)) for j in w]}")
show("second, as was", b); show("fine tables", both.P2("C", "canonical", "fine")); K = np.ascontiguousarray(np.load(both.W + "/K2_C_3_1.npy")); b.M.d["C"]["K"] = K; b.M.cK.clear(); show("repaired", b)
