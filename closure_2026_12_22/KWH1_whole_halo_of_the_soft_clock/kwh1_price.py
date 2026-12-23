"""KWH1, after the words, no vote: share of SPARC galaxies measured beyond the core if the core is 0.85 or 0.8 of the largest (kwh1_edge.py: such a core keeps its charge). Uses kwh1_joint.py's own loading and core(); a plain rescaling of the radius. python3 -B kwh1_price.py -> kwh1_price.out"""
import os; HD_ = os.path.dirname(os.path.abspath(__file__)); s = open(HD_ + "/kwh1_joint.py").read(); exec(s[:s.index("J = {}; P(")]); LG.clear()
for f in FT:
    for m, th in ((5., .5), (3.5, .5), (3.5, .8)):
        v = LI["rows"]["main"][f]["W"][f"{m:g}|{th:g}"]; lb = np.array(MID) + np.log10(v["N"]); lx = np.log(np.array(v["X"])); rc = np.array([core(M, float(np.exp(np.interp(np.log10(M), lb, lx))), f, m, th)[0] for M in GA[:, 0]]); P(f"{f} mu {m:g} theta {th:g}: beyond the core " + ", ".join(f"{100 * (GA[:, 1] > rc * k).mean():.1f} per cent (core times {k:g})" for k in (1, .85, .8)))
P("Termination line: KWH1; " + END); open(HD_ + "/kwh1_price.out", "w").write("\n".join(LG) + "\n")
