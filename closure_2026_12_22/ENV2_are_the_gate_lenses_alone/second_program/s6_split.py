#!/usr/bin/env python3
"""ENV2 second program, step 6: the split.   s6_split.py lot: power at the real sizes, company labels drawn by lot inside the cells (no real split read) -> s6_lot.out
   s6_split.py real: the real split, words and rows -> s6_split.out / .json. No theory loaded; information only."""
from est2 import *
import json
OUT = []; RES = {}
def P(x=""): print(x, flush=True); OUT.append(str(x))
mode = sys.argv[1]; T = template(); N = np.load(os.path.join(C, "company.npz")); assert (N["row"] == row).all(); zs, ls, zp, lm = c["zs"][row], c["ls"][row], c["zp"][row], c["lm"][row]
bV = np.where(c["V8"][row] == 1, bins(lm), -1); bW = np.where(c["W"][row] == 1, bins(c["lw"][row]), -1); S, Rn = per("spec"), per("rand", 4); cV = cells(bV, ls, zs, bV >= 0); none = N["500"] == 0
if mode == "lot":
    o = []
    for k in range(40):
        rng = np.random.default_rng(k); lab = none.copy(); u = np.lexsort((rng.random(len(cV)), cV)); v = np.lexsort((np.arange(len(cV)), cV)); lab[v] = none[u]; o.append([q[:2] for q in Split(S, Rn, bV, cV, lab, T).run().values()])
    o = np.array(o); P("company labels shuffled inside the cells, real numbers: error of R " + "; ".join(f"{k} {o[:, i, 1].mean():.3f} (scatter {o[:, i, 0].std(ddof=1):.3f}, mean R {o[:, i, 0].mean():.3f})" for i, k in enumerate(RNG)))
    P("within 2 errors of 1: " + " ".join(f"{(abs(o[:, i, 0] - 1) < 2 * o[:, i, 1]).sum()}/40" for i in range(3)) + "; SAME is possible only where the error is at most 0.10"); open(os.path.join(H, "s6_lot.out"), "w").write("\n".join(OUT) + "\n"); sys.exit()
MZ, ML = survey_limit(c); deep = ls - 1 > np.interp(zs, MZ, ML)
def show(nm, sp, vote=True, use=None):
    r = sp.run(use); RES[nm] = {k: dict(R=v[0], e=v[1], word=word(*v[:4]), all=v[2:4], none=v[4:6], diff=v[6:8]) for k, v in r.items()} | dict(n=[sp.nA, sp.nN], lost=sp.lost, vote=vote); P(f"{nm:44s} " + "   ".join(f"{v[0]:.3f}+-{v[1]:.3f} {word(*v[:4]):11s}" for v in r.values()) + "   none - all, V8 units: " + " ".join(f"{v[6]:+.2f}+-{v[7]:.2f}" for v in r.values()) + f"   lenses {sp.nA:,} / none seen {sp.nN:,}"); return r
P("R = none seen over all" + " " * 24 + "   ".join(f"{k:25s}" for k in RNG)); sp = Split(S, Rn, bV, cV, none, T); m = show("MAIN", sp); p0 = sp
co = Split(S, Rn, bV, cV, ~none, T); hc = co.run()
P("levels in units of the whole list V8: all " + "; ".join(f"{v[2]:.3f}+-{v[3]:.3f}" for v in m.values()) + " | none seen " + "; ".join(f"{v[4]:.3f}+-{v[5]:.3f}" for v in m.values()) + " | company seen " + "; ".join(f"{v[4]:.3f}+-{v[5]:.3f}" for v in hc.values())); RES["company_over_all"] = {k: v[:2] for k, v in hc.items()}
P("company seen over all: " + "; ".join(f"{v[0]:.3f}+-{v[1]:.3f}" for v in hc.values()))
P("\nrows that vote on FRAGILE")
for k, t in (("1000", "1000 km/s"), ("300", "300 km/s"), ("third", "neighbours above a third")): show(t, Split(S, Rn, bV, cV, N[k] == 0, T))
b = np.where(deep, bV, -1); show("tenth-mass neighbours above the limit", Split(S, Rn, b, cells(b, ls, zs, b >= 0, 3, 3), none, T))
show("the other lens list", Split(S, Rn, bW, cells(bW, ls, zs, bW >= 0), none, T)); L = per("leg"); show("KiDS-Legacy shapes (no random points)", Split(L, Rn, bV, cV, none, T, rand=False)); F = per("phot"); show("photometric distances kept", Split(F, Rn, bV, cells(bV, lm, zp, bV >= 0), none, T))
show("lighter half (bins 1, 2)", p0, use=[0, 1]); show("heavier half (bins 3, 4)", p0, use=[2, 3])
frag = {k: [r for r, v in RES.items() if r not in ("MAIN", "company_over_all") and v[k]["word"] != RES["MAIN"][k]["word"]] for k in RNG}
P("\nWORDS"); [P(f"  {k} Mpc: {RES['MAIN'][k]['word']}{' [FRAGILE: ' + ', '.join(f) + ']' if f else ''}") for k, f in frag.items()]; RES["fragile"] = frag
P("\nrows for information, no vote"); show("no random points taken off", Split(S, Rn, bV, cV, none, T, rand=False), False); show("plain 1/sigma^2 weights", Split(S, Rn, bV, cV, none, T, plain=True), False); show("neighbours judged by the gate's masses", Split(S, Rn, bV, cV, N["gatemass"] == 0, T), False)
one = np.where(bV >= 0, bV, -1); show("no weighting in mass and redshift", Split(S, Rn, bV, one, none, T), False)
iw = np.load(os.path.join(C, "iw.npy")); show("lenses weighted by 1/(chance of a DESI redshift)", Split(S, Rn, bV, cV, none, T, iw=iw), False)
for a, z_ in ((.05, .2), (.2, .3), (.3, .5)): b = np.where((zs >= a) & (zs < z_), bV, -1); show(f"real redshift {a} to {z_}", Split(S, Rn, b, cells(b, ls, zs, b >= 0, 3, 3), none, T), False)
for x in range(4): show(f"mass bin {x + 1}", p0, False, use=[x])
X = Split(S, Rn, bV, cV, none, T, comp=1); r = X.run(); W = 1 / X.sig ** 2; X.pB = np.array([X.prof(X.N, X.rN, m) for m in BOOT]); P("cross shear of the lenses with none seen, Msun/pc^2, patch error: " + "; ".join(f"{k} {(W * X.pN)[:, i].sum() / W[:, i].sum():+.3f}+-{((W * X.pB)[:, :, i].sum((1, 2)) / W[:, i].sum()).std():.3f}" for k, i in RI.items()))
sA, sN = p0.A[..., 1].sum(1) / p0.nA, p0.N[..., 1].sum(1) / p0.nA; P("pair weight per lens, none seen over all, by ring (mean of bins): " + " ".join(f"{v:.3f}" for v in (sN / sA).mean(0)))
P("\nprofiles, Msun/pc^2, random points off; rings " + " ".join(f"{x:.2f}" for x in RC))
for x in range(4): [P(f"  bin {x + 1} {nm:12s} " + " ".join(f"{v:7.2f}" for v in y[x])) for nm, y in (("all", p0.pA), ("none seen", p0.pN), ("its error", p0.eN), ("company seen", co.pN))]
json.dump(RES, open(os.path.join(H, "s6_split.json"), "w"), indent=1); open(os.path.join(H, "s6_split.out"), "w").write("\n".join(OUT) + "\n")
