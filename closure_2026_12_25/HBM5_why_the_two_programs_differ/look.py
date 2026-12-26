"""HBM5 step 2, first look: inputs, then both likelihoods at the two fitted middles of C alone (canonical), galaxy by galaxy."""
import both, time, numpy as np, json
a = both.P1("C", "canonical"); b = both.P2("C", "canonical"); S1 = a.X["C"].S; g = b.data["C"]
print("inputs, largest |difference|: log V law", abs(S1.V["canonical"] - np.log10(b.ld.vlaw(g, b.ld.A0["canonical"]))).max(), " x_R", abs(S1.xR / g["xR"] - 1).max(), " q", abs(1 - S1.e - g["q"]).max(), " log S", abs(S1.lS - np.log10(g["S"])).max(), " k", a.h.L.KP, b.ln.KP)
rows = a.h.hbm2.rows_C(); print("rms first/second, 0 16 50 84 100 per cent", np.percentile([x["rms"] / y for x, y in zip(rows, g["rms"])], [0, 16, 50, 84, 100]).round(3))
E1 = both.R + "/_external_data/"; p1 = json.load(open(E1 + "hbm3/run_canonical_C_base.json"))["post"]; q2 = json.load(open(E1 + "hbm4/work/fit_canonical_main_C.json")); p2 = {k: v[1] for k, v in q2["pars"].items()}; mp = dict(sig0="sig", rt0="rt", ggC="gB", eC="eB", wA="wB")
v1 = np.array([p1[mp.get(n, n)][2] for n in a.names]); v2 = np.array([p2[n] for n in a.names]); r = []
for n, v in (("middle of first", v1), ("middle of second", v2)):
    t = time.time(); x = a.lnp(v); t1 = time.time() - t; t = time.time(); y = b.lnp(v); A, B = a.each(v), b.each(v); assert abs(A["C"].sum() + a.prior(v) - x) < 1e-6
    print(n, "ln post first %.2f second %.2f, difference %.2f" % (x, y, x - y), "| seconds %.3f %.3f" % (t1, time.time() - t)); r.append((A, B))
(A1, B1), (A2, B2) = r; d = {k: (A2["C" + k] - A1["C" + k]) - (B2["C" + k] - B1["C" + k]) for k in ("", "num", "Z")}
print("ln L(second middle) - ln L(first middle): first program %.2f, second %.2f" % ((A2["C"] - A1["C"]).sum(), (B2["C"] - B1["C"]).sum()), "| gap: line term %.2f, chance term %.2f" % (d["num"].sum(), -d["Z"].sum()))
sn = b.ld.sn(g, g["W50"])
for j in np.argsort(-abs(d[""]))[:14]: print(g["id"][j], "SN %3.0f W50 %4.0f" % (sn[j], g["W50"][j]), "gap %+.2f line %+.2f chance %+.2f" % (d[""][j], d["num"][j], -d["Z"][j]))
