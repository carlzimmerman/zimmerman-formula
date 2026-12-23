"""CXC4: the least misfit of every setting, by view and program, from the saved cases. No new physics, no vote.
  python3 -W ignore -B cxc4_table.py -> cxc4_table.out
First program: _external_data/cxc4 (cases, wide/cases). Blind program: ../CXC4B_blind_soft_clock/runs.jsonl (from above) and, if it is there, runs_side.jsonl. Only runs with the page's own cells, gas share, lens masses and galaxies. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); BIG = os.path.dirname(UP) + "/_external_data/cxc4"; L = []
def P(s=""): print(s); L.append(s)
B = {}
def add(kind, foot, th, mu, who, view, b, near, v, c, mass, word): B.setdefault((kind, foot, th, mu), []).append(dict(who=who, view=view, b=b, near=near, v=v, c=c, mass=mass, word=word))
for p in sorted(glob.glob(BIG + "/cases/*.json") + glob.glob(BIG + "/wide/cases/*.json")):
    o = json.load(open(p)); s = o["set"]
    if s["kind"] == "twin" or s["dx"] != 1 or s["m"] != .015 or s["fgas"] != .17 or s["ml"] != 1: continue
    for r in o["reads"]:
        z = r["score"]["main"]
        if z: add(s["kind"], s.get("foot", "-"), s.get("th", 0.), s.get("mu", s.get("R")), "first", "side" if s.get("view") == "side" else "above", round(1000 * s["b"]), r["near"], r["v"], z["c"], z["mass"], z["word"])
for fn in ("runs.jsonl", "runs_side.jsonl"):
    p = UP + "/CXC4B_blind_soft_clock/" + fn
    for r in ([json.loads(q) for q in open(p)] if os.path.exists(p) else []):
        if not r.get("scene") or not r["counts"] or (r["gas"], r["lens"], r["res"], r["dx"], r["mg"]) != (.17, 1., 1., .032, 1.5): continue
        m = r["read"]["map50"]; view = "side" if r.get("side") else "above"
        if m["word"] not in ("SHUT", "CANNOT TELL", "WINDOW"): continue
        if r["mode"] == "soft": add("soft", r["ft"], r["th"], float(r["mu"]), "blind", view, r["b"], 1000 * r["smin"], r["speed"], m["chi2"], m["mass"], m["word"])
        elif r["mode"] == "plain": add("local", "-", 0., .35 if abs(r["mu"] - 8.77) < .1 else .5, "blind", view, r["b"], 1000 * r["smin"], r["speed"], m["chi2"], m["mass"], m["word"])
def cell(v):
    if not v: return "not run"
    q = min(v, key=lambda x: x["c"]); return f"{q['c']:.1f} (mass {q['mass']:.1f}) {q['word']}, {q['b']:.0f} kpc off, passes at {q['near']:.0f}, {q['v']:.0f} km/s; {sum(x['word'] == 'SHUT' for x in v)} of {len(v)} SHUT"
P("least misfit of each setting. SHUT from 34.6 with a mass part of 11.8 or more, WINDOW below 16.3 with less, else CANNOT TELL")
for (kind, foot, th, mu), v in sorted(B.items(), key=lambda z: (z[0][0] != "soft", z[0][1] != "canonical", z[0][2], z[0][3])):
    P("\n" + (f"{foot}, theta {th:g}, {mu:g} per Mpc" if kind == "soft" else f"form B's own clock, n = 1, halo {mu:g} Mpc"))
    for who, view in (("first", "above"), ("blind", "above"), ("first", "side"), ("blind", "side")):
        a = [x for x in v if x["who"] == who and x["view"] == view and x["b"] <= 300]; w = [x for x in v if x["who"] == who and x["view"] == view and x["b"] > 300]
        if a: P(f"  {who} program, from {'above' if view == 'above' else 'the side'}, up to 300 kpc off: {cell(a)}")
        if w: P(f"  {who} program, from {'above' if view == 'above' else 'the side'}, 450 and 600 kpc off: {cell(w)}")
from scipy.stats import norm, chi2; import math
err = lambda c: float(norm.isf(chi2.sf(c, 4) / 2)) if c < 1300 else math.sqrt(c); T = json.load(open(HERE + "/cxc4_galaxies.json"))
W3 = {"SHUT": "SHUT", "WINDOW": "WINDOW", "CANNOT TELL": "cannot tell"}; P("\nthe table of the page: least misfit, first program / blind program; theta 0.5")
P("| per Mpc, footing | from above, up to 300 kpc off | from the side, up to 300 kpc off | 450 and 600 kpc off, from above; from the side |\n|---|---|---|---|")
for mu in sorted({k[3] for k in B if k[0] == "soft"}):
    for foot in ("canonical", "alt"):
        def c(view, wide):
            q = [[x for x in B.get(("soft", foot, .5, mu), []) if x["who"] == who and x["view"] == view and (x["b"] > 300) == wide] for who in ("first", "blind")]; return " / ".join((lambda z: "%.*f %s" % (0 if z["c"] >= 20 else 1, z["c"], W3[z["word"]]))(min(v, key=lambda x: x["c"])) if v else "-" for v in (q if not wide else q[:1]))
        P(f"| {mu:g}, {foot} | {c('above', False)} | {c('side', False)} | {c('above', True)}; {c('side', True)} |")
P("\nWith the lone galaxies (page, section 4; theta 0.5, no vote): light and lone pairs in the kindest sky (Simba's speeds), the Bullet's least misfit of both programs and all views up to 300 kpc off turned into errors, and both added in squares")
for foot in ("canonical", "alt"):
    for mu in (3.5, 5., 6.3, 8., 10.):
        c = min(x["c"] for x in B[("soft", foot, .5, mu)] if x["b"] <= 300); g = T[foot]["Simba's speeds"]["%g" % mu]; P(f"  {foot}, {mu:g} per Mpc: galaxies {g:.1f}, the Bullet {c:.1f} = {err(c):.1f} errors, together {math.hypot(g, err(c)):.1f}")
P("\nCXC4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_table.out", "w").write("\n".join(L) + "\n")
