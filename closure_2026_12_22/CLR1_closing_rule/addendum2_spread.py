"""CLR1 addendum 2, after the fact, no vote: how much the row "with the start speed" leans on the spread of 1,000 km/s that amendment A6 of CXC4 chose. The same count (addendum2_window.py, run in memory, nothing written), the spread set to 500, 1,000 and 2,000 km/s; and the start speeds of the Bullet's passes that fit.
  python3 -W ignore -B addendum2_spread.py        (after cxc4_start.py read)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, io, json, math, contextlib
H = os.path.dirname(os.path.abspath(__file__)); src = open(H + "/addendum2_window.py").read(); src = src[:src.index('P("\\nthe table of the page')]; L = []; MW = json.load(open(H + "/../SCM1_soft_clock_in_the_milky_way/scm1.json"))
def P(s): print(s); L.append(s)
def least(sp):
    g = {"__file__": H + "/addendum2_window.py", "__name__": "x"}; s = src.replace('z["with_start"]', '(z["c"] + (z["missing"] / %g) ** 2)' % sp); assert s != src
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, "w", "exec"), g)
    r = []
    for f in ("canonical", "alt"): tot = lambda b: math.hypot(b["tot"][3][0], MW[f]["S"]["%g|%g" % (b["mu"], b["th"])]); z = min((b for b in g["KEEP"][f] if b["e"] and "%g|%g" % (b["mu"], b["th"]) in MW[f]["S"]), key=tot); x = tot(z); r.append((f, x, g["nsig"](x * x, 6), z["th"], z["mu"]))
    return r
P("all together with the start speed counted in, least of all settings: light, clusters, rotation curves, the Milky Way (SCM1), the Bullet and its start; added in squares, and in plain errors (six numbers)")
for sp in (500., 1000., 2000.): P("  spread %4.0f km/s: " % sp + "; ".join("%s %.2f = %.1f at theta %g, %g per Mpc" % z for z in least(sp)))
J = [z for z in json.load(open(H + "/../CXC4_soft_clock_in_the_bullet/cxc4_start.json")) if z["kind"] == "soft"]
g = [z for z in J if z["word"] == "WINDOW"]; v = sorted(z["v0"] for z in g); P("passes that read WINDOW: %d, started 2 Mpc apart at %.0f to %.0f km/s; the slowest five %s; the most a fall gives there %.0f" % (len(g), v[0], v[-1], " ".join("%.0f" % x for x in v[:5]), max(z["fall"] for z in g)))
P("CLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_spread.out", "w").write("\n".join(L) + "\n")
