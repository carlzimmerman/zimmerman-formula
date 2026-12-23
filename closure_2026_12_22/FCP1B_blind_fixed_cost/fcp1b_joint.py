"""FCP1B: main row only, light and pairs side by side, T = sqrt(light^2 + pairs^2). Reads this folder's own json files. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, json, math
H = os.path.dirname(os.path.abspath(__file__)); rd = lambda n: json.load(open(os.path.join(H, n))); L = rd("fcp1b_light.json"); R = {}
for n in ("known", "main", "extra", "checks"): R.update(rd(f"fcp1b_pairs_{n}.json"))
o = ["Main row only; the page's words use the weakest of all rows, so these are not the page's words", "footing    y0     light S  pairs excess  T"]
for f in ("canonical", "alt"):
    for y in (.03, .05, .065, .08, .1, .13, .185): a, b = L[f]["y0"][f"{y:g}"]["S"], R[f"{f}:{y:g}"]["excess"]; o.append(f"{f:10s} {y:<6g} {a:6.2f}  {b:6.2f}        {math.hypot(a, b):.2f}")
o.append("Checks of the pairs' excess: " + "; ".join(f"{k} {v['excess']:.2f}" for k, v in rd("fcp1b_pairs_checks.json").items())); print("\n".join(o)); open(os.path.join(H, "fcp1b_joint.out"), "w").write("\n".join(o) + "\n")
