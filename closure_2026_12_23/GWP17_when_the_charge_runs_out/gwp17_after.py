"""GWP17, after the fact: the word if the sabotage is judged only where it differs from the model (eta above 0), and the windows at 3 errors. python3 -B gwp17_after.py -> gwp17_after.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, numpy as np
ETA = (0., 1., 1.5, 2., 2.7, 3.5, 5., 7., 10.); D = {x: json.load(open("gwp17_%s.json" % x)) for x in "ABC"}; L = []
def P(s): print(s); L.append(s)
def win(z, lim): x = np.linspace(0, 10, 4001); i = np.all([np.abs(np.interp(x, ETA, q)) < lim for q in z], 0); return "%.1f to %.1f" % (x[i].min(), x[i].max()) if i.any() else "none"
for ft in ("canonical", "alt"):
    for v in D["B"][ft]:
        a, b = ([D[k][ft][v][str(e)]["z"] for e in ETA] for k in "AB"); c = [[D["C"][ft][v][str(e)][k] for e in ETA] for k in ("zs", "zh")]; two = (np.abs(a) < 2) & (np.abs(b) < 2); three = two & np.all(np.abs(c) < 2, 0)
        w = "ONE NUMBER CARRIES ALL THREE" if three.any() else "THE DISCS ONLY" + (", THE LIGHT IS AGAINST IT" if (np.abs(c).max(0)[two] >= 3).all() else "") if two.any() else "NOT ENOUGH"; t = D["A"][ft][""]["turned"]
        P("[%s] %-30s %s | windows of eta at 2 errors: discs by line width %s, by last ring %s, light %s, all %s | at 3 errors: %s, %s, %s, all %s" % (ft, v or "as frozen", w, *[win(z, 2) for z in ([a], [b], c, [a, b] + c)], *[win(z, 3) for z in ([a], [b], c, [a, b] + c)]))
    P("[%s] at eta 2: line widths %+.1f errors, last rings %+.1f, light %+.1f in shape and %+.1f in height; the law alone %+.1f and %+.1f" % (ft, D["A"][ft][""]["2.0"]["z"], D["B"][ft][""]["2.0"]["z"], D["C"][ft][""]["2.0"]["zs"], D["C"][ft][""]["2.0"]["zh"], {"canonical": -3.3, "alt": -3.4}[ft], {"canonical": -4.0, "alt": -4.3}[ft]))
P("GWP17, after the fact; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open("gwp17_after.out", "w").write("\n".join(L) + "\n")
