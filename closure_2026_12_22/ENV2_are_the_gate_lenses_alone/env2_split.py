#!/usr/bin/env python3
"""ENV2 step 7, section 5: light bending of the lenses with NONE SEEN over all lenses with a real redshift, three ranges, words and rows. Run only after the controls are committed.
nice -n 10 python3 -B env2_split.py -> env2_split.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_stack import *
P = Out("env2_split"); P(__doc__.split("\n")[0]); F = load("flags"); RES = {}; KN = list(RANGES)
def go(nm, D, col=0, sel=None, bins=None, RES=RES):
    al = np.ones(len(D["b"]), bool) if sel is None else sel; fl = F["flag"][D["row"], col]; y = ratio(D, al & ~fl, al, bins); w = [word(r, e) for r, e in zip(y["R"], y["e"])]; k = ratio(D, al & fl, al, bins); RES[nm] = dict(R=y["R"], e=y["e"], word=w, n=y["n"], nall=int(al.sum()), S_none=y["S"], eS_none=y["eS"], S_all=y["Sref"], eS_all=y["eref"], S_comp=k["S"], eS_comp=k["eS"], R_comp=k["R"], eR_comp=k["e"])
    P(f"{nm:44s} none seen {y['n']:6,} of {y['nref']:6,} | " + " | ".join(f"{r:.3f} +- {e:.3f} {q:11s}" for r, e, q in zip(y["R"], y["e"], w))); return y, k
D = setup(); P(f"R = none seen over all; ranges {', '.join(f'{k} {v[0]} to {v[1]} Mpc' for k, v in RANGES.items())}"); y, k = go("MAIN", D); go("1000 km/s", D, 1); go("300 km/s", D, 2); go("neighbours above a third", D, 3); go("tenth-mass neighbours above the limit", D, 0, F["full"][D["row"]])
G = setup(lst="G"); go("the gate's own list", G); go("KiDS-Legacy shapes", setup("legacy")); go("photometric distances kept", setup("phot", dist="phot")); go("heavier half (bins 3, 4)", D, bins=[2, 3]); go("lighter half (bins 1, 2)", D, bins=[0, 1])
W_ = {}; Q_ = setup(ipw=True); P("\nThe same, both samples weighted for the lenses DESI misses (DEPARTURES D17; beside the frozen words, not in their place)"); go("MAIN, weighted", Q_, RES=W_); go("1000 km/s", Q_, 1, RES=W_); go("300 km/s", Q_, 2, RES=W_); go("neighbours above a third", Q_, 3, RES=W_); go("the gate's own list", setup(lst="G", ipw=True), RES=W_); go("KiDS-Legacy shapes", setup("legacy", ipw=True), RES=W_); go("photometric distances kept", setup("phot", dist="phot", ipw=True), RES=W_)
M = W_["MAIN, weighted"]; P("signal, weighted: " + "; ".join(f"{k} all {a:.2f} +- {b:.2f}, none {c:.2f} +- {d:.2f}, company {e:.2f} +- {f:.2f}" for k, a, b, c, d, e, f in zip(KN, M["S_all"], M["eS_all"], M["S_none"], M["eS_none"], M["S_comp"], M["eS_comp"])))
M = RES["MAIN"]; P("\nsignal, Msun/pc^2       " + " | ".join(KN))
for a, b in (("S_all", "eS_all"), ("S_none", "eS_none"), ("S_comp", "eS_comp")): P(f"   {dict(S_all='all', S_none='none seen', S_comp='seen company')[a]:14s} " + " | ".join(f"{v:.3f} +- {e:.3f}" for v, e in zip(M[a], M[b])))
P("   company over all " + " | ".join(f"{v:.3f} +- {e:.3f}" for v, e in zip(M["R_comp"], M["eR_comp"]))); P("\nprofiles, radius, then per bin all / none seen / company (Msun/pc^2, equal mass and redshift)")
for i in range(NR): P(f"   {RC[i]:.3f}  " + "   ".join(f"{y['pb'][b, i]:7.2f} {y['pa'][b, i]:7.2f} {k['pa'][b, i]:7.2f}" for b in range(4)))
P("\nWORDS"); low = {}
for i, r in enumerate(KN): t = [n for n, v in RES.items() if n != "MAIN" and v["word"][i] != M["word"][i]]; low[r] = t; P(f"   {r:7s} {M['word'][i]}  R {M['R'][i]:.3f} +- {M['e'][i]:.3f}" + (f"  [FRAGILE: {'; '.join(f'{n} gives {RES[n][chr(119) + chr(111) + chr(114) + chr(100)][i]}' for n in t)}]" if t else ""))
RES["fragile"] = low; RES["weighted"] = W_; P.save(RES)
