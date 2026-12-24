"""step 2: only light. The line, the systems' light, no mass against light and no speed."""
from s1_lib import *
P = load_pairs(); C = Colours(P); d, flow, al = load_systems(); print("selection", flow, "with light ratio", len(d["G"]))
print("formula masses are those of the lists: largest difference", {l: tuple(round(float(np.max(np.abs(mass_of_MG(P[l]["MG" + n]) / P[l]["M" + n] - 1))), 4) for n in "12") for l in LISTS})
print("line", [(m, round(float(C.line(m)), 3)) for m in range(3, 13)], "G-RP at BP-RP 0.8,1.5,2.5", C.grp(np.array([.8, 1.5, 2.5])).round(3))
q = (d["MG1"] > 4.5) & (d["MG1"] < 8.5) & (d["MG2"] > 4.5) & (d["MG2"] < 8.5); print("both 4.5 to 8.5:", q.sum(), dict(zip(*np.unique(d["how"][q], return_counts=True))))
e = d["c"] - C.together(d["MG1"], d["MG2"]); print("excess of these: 5/16/50/84/95 per cent", np.quantile(e[q], [.05, .16, .5, .84, .95]).round(3), "beyond 0.3:", (np.abs(e[q]) > .3).sum())
print("light ratio 16/50/84", np.quantile(d["fr"][q], [.16, .5, .84]).round(3)); sf = (d["fru"] - d["frl"]) / 2; print("error of ln light ratio 16/50/84/95", np.quantile((sf / d["fr"])[q], [.16, .5, .84, .95]).round(3)); print("stated errors ln m1", np.quantile(d["sl1"][q], [.16, .5, .84]).round(3), "ln m2", np.quantile(d["sl2"][q], [.16, .5, .84]).round(3)); print("parallax error (per cent)", (100 * np.quantile((d["eplx"] / d["plx"])[q], [.16, .5, .84])).round(3))
print("same system twice?", len(d["sid"]) - len(np.unique(d["sid"])))
for l in LISTS:
    p = P[l]; both = np.all([(p["MG" + n] > 4.5) & (p["MG" + n] < 8.5) for n in "12"], 0); ex = np.stack([p["c" + n] - C.line(p["MG" + n]) for n in "12"]); print(l, "strong", p["strong"].sum(), "and both 4.5-8.5", (p["strong"] & both).sum(), "excess 16/50/84", np.nanquantile(ex[:, p["strong"] & both], [.16, .5, .84]).round(3), "error/orbital speed", np.quantile(p["ratio"][p["strong"] & both], [.16, .5, .84]).round(3))
