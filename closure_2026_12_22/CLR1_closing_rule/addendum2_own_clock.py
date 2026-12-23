"""CLR1 addendum 2, after the fact, no vote: form B's own clock (n = 1, equally stiff everywhere), asked by clusters, heavy galaxies and the Bullet together, size by size. No lone pair.
  python3 -W ignore -B addendum2_own_clock.py
Clusters and heavy galaxies: OFC2's squared errors along the stiffness (ofc2_count.json, "profile"), read between its points on a line in the logarithm. The Bullet: the least misfit of every reading of that halo size, from above and from the side: CXC2's list (starts 0 to 300 kpc off centre), its four wide runs, CXC4's wide passes (450 and 600 kpc) and its side views, and the blind program's side views if they are there; then the same for starts up to 300 kpc off only. The size of a halo and its stiffness belong together through CXC2's halo with 17 per cent gas.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob, math; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); sys.path.insert(0, UP + "/CXC4_soft_clock_in_the_bullet"); import cxc4 as Q; X = Q.X
import numpy as np; from scipy.stats import norm, chi2
L = []; P = lambda s="": (print(s), L.append(s)); D = json.load(open(UP + "/OFC2_one_clock_joint_count/ofc2_count.json"))
err = lambda c: float(norm.isf(chi2.sf(c, 4) / 2)) if c < 1300 else math.sqrt(c)
def mu(R): return np.mean([math.sqrt(2 * math.pi * Q.G / Q.L.halo_lens(1., R, m, rc, fgas=.17)["K"]) for m, rc in zip(Q.ML, (.15, .10))])
B = {}; view = lambda b, side: "%g kpc off at the start, seen from %s" % (b, "the side" if side else "above")
for p in glob.glob(UP + "/CXC2_bullet_scene/cases/clock_n1_*.json") + glob.glob(UP + "/CXC2_bullet_scene/wide_R*.json"):
    o = json.load(open(p)); s = o.get("set", {})
    if not o.get("scene"): continue
    z = X.score(o, "50"); R = float(os.path.basename(p).split("_R")[1].split("_")[0]); b = float(os.path.basename(p).split("_b")[1].split("_")[0].split(".")[0])
    if z: B.setdefault(R, []).append((z["c"], z["word"], 1000 * o["near"] if o["near"] < 10 else o["near"], view(b, False), b, z["mass"]))
for p in glob.glob(Q.BIG + "/wide/cases/local_*.json") + glob.glob(Q.BIG + "/cases/local_R*.json"):
    o = json.load(open(p)); s = o["set"]
    for r in o["reads"]:
        z = r["score"]["main"]
        if z: B.setdefault(s["R"], []).append((z["c"], z["word"], r["near"], view(1000 * s["b"], s.get("view") == "side"), 1000 * s["b"], z["mass"]))
p = UP + "/CXC4B_blind_soft_clock/runs_side.jsonl"; nb = 0
for r in ([json.loads(q) for q in open(p)] if os.path.exists(p) else []):
    R = {8.77: .35, 6.09: .5}.get(r["mu"])      # the blind plan side: these two stiffnesses are halos of 0.35 and 0.5 Mpc
    if r.get("scene") and r["mode"] == "plain" and r["counts"] and R and (r["gas"], r["lens"], r["res"], r["dx"], r["mg"]) == (.17, 1., 1., .032, 1.5): m = r["read"]["map50"]; B.setdefault(float(R), []).append((m["chi2"], m["word"], 1000 * r["smin"], view(r["b"], bool(r["side"])) + ", blind program", r["b"], m["mass"])); nb += 1
P("form B's own clock, one stiffness everywhere, in errors; no lone pair. SHUT is 5. %s\ncolumns: clusters | heavy galaxies | both (root of the summed squares) | the Bullet at its kindest | all three | heavy galaxies and the Bullet, no cluster at rest" % ("%d readings of the blind program's second list are in" % nb if nb else "The blind program's second list is not in"))
T = {}
for f in ("canonical", "alt"):
    a = np.array(D[f]["profile"]); at = lambda m, c: float(np.exp(np.interp(math.log(m), np.log(a[:, 0]), np.log(np.maximum(a[:, c], 1e-6)))))
    for lab, far in (("every pass, 0 to 600 kpc off at the start", 9e9), ("starts up to 300 kpc off only (published: 0 to 256)", 300.)):
        P("\n%s, %s" % (f, lab)); low = []
        for R in sorted(B):
            m = mu(R); v = min(x for x in B[R] if x[4] <= far)
            if not a[0, 0] <= m <= a[-1, 0]: P(f"  halo {R:4g} Mpc = {m:.1f} per Mpc: outside OFC2's list; the Bullet {err(v[0]):.1f} (misfit {v[0]:.0f}, {v[1]})"); continue
            c, h = at(m, 1), at(m, 2); e = err(v[0]); T.setdefault((R, m), {})[(f, far)] = (math.sqrt(c), math.sqrt(h), math.sqrt(c + h), e, math.sqrt(c + h + e * e)); low.append((math.sqrt(c + h + e * e), math.sqrt(h + e * e), R)); P(f"  halo {R:4g} Mpc = {m:.1f} per Mpc: {math.sqrt(c):.1f} | {math.sqrt(h):.1f} | {math.sqrt(c + h):.1f} | {e:.1f} (misfit {v[0]:.1f}, mass part {v[5]:.1f}, {v[1]}; passes at {v[2]:.0f} kpc, {v[3]}) | {low[-1][0]:.1f} | {low[-1][1]:.1f}")
        P("  LEAST: all three %.1f at %g Mpc; without clusters at rest %.1f at %g Mpc" % (*[min(low)[i] for i in (0, 2)], *[min(low, key=lambda x: x[1])[i] for i in (1, 2)]))
P("\nthe table of the page: errors, canonical / alt; the Bullet and the sum: every pass (starts up to 300 kpc off)\n| its halo ends at | clusters | light of heavy lone galaxies | the Bullet, kindest pass | all three |\n|---|---|---|---|---|")
for (R, m), z in sorted(T.items()): w = lambda i, far: " / ".join("%.1f" % z[(f, far)][i] for f in ("canonical", "alt")); P(f"| {R:g} Mpc ({m:.1f} per Mpc) | {w(0, 9e9)} | {w(1, 9e9)} | {z[('canonical', 9e9)][3]:.1f} ({z[('canonical', 300.)][3]:.1f}) | {w(4, 9e9)} ({w(4, 300.)}) |")
P("\nCLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_own_clock.out", "w").write("\n".join(L) + "\n")
