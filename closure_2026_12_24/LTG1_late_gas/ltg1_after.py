"""LTG1 after the word, no votes: odd discs, other clocks, and whether star masses wrong by colour make the star-age slopes that are seen.
python3 -W ignore -B ltg1_after.py canonical|alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import numpy as np, ltg1 as M; S, L10 = M.S, M.L10; ft = sys.argv[1]; a0 = M.A0[ft]; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
W, D = M.skies(), M.get(); h, g, B = M.weights(W, ft, "ALL"); f3 = lambda c, e: " / ".join(f"{a:+.3f} +- {b:.3f}" for a, b in zip(c, e))
def show(name, G, n=100, **kw):
    o = M.read(G, a0, ft, **kw); e, eA = M.boot(G, a0, ft, h, g, n, **kw); A = M.number(o, h, g); P(f"{name:52s} {len(G['ms']):3d} | A = {A:+.2f} +- {eA:.2f} | edge {f3(o['edge'], e['edge'])} | inside {f3(o['inside'], e['inside'])}"); return o, e
P(f"{ft}: gas share alone / gas share beside colour / colour beside gas share"); o, e = show("all 288", D)
good = D["last"] >= 2 * D["Rd"]; E, I, _ = M.misses(D, a0, ft); m, x = M.mx(D); q = np.isfinite(I)
def rest(y): k = np.isfinite(y); X = np.c_[S.design(m[k], x[k], x[k], D["src"][k], False), D["gr"][k]]; r = np.zeros(len(y)); r[k] = S.robust(X, y[k])[1]; return abs(r)
odd = np.maximum(rest(E) / np.median(rest(E)), rest(np.where(q, I, np.nan)) / np.median(rest(I)[q])); show("without the oddest 5 per cent", S.sub(D, odd < np.percentile(odd, 95))); G = S.sub(D, good & (odd < np.percentile(odd, 95))); show("the same, and last ring from 2 disc lengths", G)
top = np.argsort(-odd)[:6]; P("oddest: " + ", ".join(f"{D['name'][i]} (last ring at {D['last'][i] / D['Rd'][i]:.1f} disc lengths)" for i in top))
k = np.isfinite(D["outer"]); show("colour of the whole disc, where images are", S.sub(D, k)); F = S.sub(D, k); show("colour of the OUTER disc instead (0.6 to 1 of 26 mag axis)", F, col="outer"); show("colour of the INNER disc instead", F, col="inner")
k = np.isfinite(D["d4"]); F = S.sub(D, k); show("where the 4000 Angstrom break is known, by colour", F); F2 = dict(F, d4=F["d4"] * .5); show("the same by the break (slopes per 2 units)", F2, col="d4")
# thirds in colour, at one mass and gas share
X = S.design(m, x, x, D["src"], False); c = D["gr"] - X @ np.linalg.lstsq(X, D["gr"], rcond=None)[0]; lo, hi = c < np.percentile(c, 33.3), c > np.percentile(c, 66.7); yE = E - X @ S.robust(X, E)[0]; yI = np.full(len(I), np.nan); yI[q] = I[q] - X[q] @ S.robust(X[q], I[q])[0]
P(f"young third less old third at one mass and gas share (colour differs by {np.median(c[hi]) - np.median(c[lo]):.2f} mag): edge {np.median(yE[lo]) - np.median(yE[hi]):+.3f}, inside {np.nanmedian(yI[lo]) - np.nanmedian(yI[hi]):+.3f} dex of speed")
# star masses wrong by colour: which strength k (dex per mag) makes the colour slopes seen, at the edge and inside
P("strength of 'red stars heavier than listed' (dex of star mass per mag) that makes each colour slope seen, by made-up skies of the gas trend, 0 and 0.3")
for lab in ("edge", "inside"):
    z = {t: M.tab(W, ft, t, "ALL", lab, 2).mean() for t in ("LAW", "RED", "BLUE", "GAS", "STEP2")}; per = (z["RED"] - z["BLUE"]) / (2 * M.REDK); P(f"   {lab:7s} colour slope seen {o[lab][2]:+.3f} +- {e[lab][2]:.3f}; law {z['LAW']:+.3f}, full late gas {z['STEP2']:+.3f}; wanted k = {(o[lab][2] - z['LAW']) / per:+.2f} +- {e[lab][2] / abs(per):.2f}")
for red in (0., .3, .6, .9): H, kr = M.way(D, red=red); show(f"red stars heavier by {red:.1f} dex per mag", H, 60)
P(M.END); open(os.path.join(HERE, f"ltg1_after_{ft}.out"), "w").write("\n".join(OUT) + "\n")
