"""LHL2, after the words, no vote. (1) The page let one galaxy in five go without a redshift; the blind program found 16, 13, 11 and 11 per cent for these companions. The same reading with a box that misses one in eight, and none. (2) Near and far halves against each other. (3) DESI against the gas simulation by the same measure.
  python3 -W ignore -B lhl2_after.py -> lhl2_after.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, math, numpy as np; sys.dont_write_bytecode = True; sys.argv = ["x"]; import lhl2_core as L, lhl2_crowds as C; LG = []; P = lambda s: (print(s, flush=True), LG.append(s)); CL = C.CL; HP = lambda T: L.hist(T, 40); T = L.desi(); DP = HP(T); ST = L.ST
P("(1) share of the box's galaxies with a redshift, t, distance from t 0 and t 1, word it would give")
for m in (.804, .87, 1.):
    L.ST = ST if m == .804 else ST + "/meas%g" % m; os.makedirs(L.ST, exist_ok=True)
    if m != .804: B = L.bank("main", 96, m)
    b = C.Box(); r = C.reading(DP, b, cls=CL); P(f"   {m:.2f}: t {r['t']:.2f} ({r['lo']:.2f} to {r['hi']:.2f}); {r['n0']:+.1f} from 0, {r['n1']:+.1f} from 1, {r['nS']:+.1f} from 1.56: {C.wordA(r)}")
L.ST = ST; b = C.Box(); sub = lambda k: {a: (x[k] if len(x) == len(k) else x) for a, x in T.items()}
z = [C.reading(HP(sub(k)), b, cls=CL) for k in (T["z"] < .12, T["z"] >= .12)]; h = [.5 * (r["hi"] - r["lo"]) for r in z]; P(f"(2) z below 0.12: t {z[0]['t']:.2f} ({z[0]['lo']:.2f} to {z[0]['hi']:.2f}); above: {z[1]['t']:.2f} ({z[1]['lo']:.2f} to {z[1]['hi']:.2f}); apart by {(z[0]['t'] - z[1]['t']) / math.hypot(*h):.1f} errors")
S_ = L.bank(S_=L.simba())[0].sum(0).astype(float) / 96; r = C.reading(S_, b, cls=CL); a = C.reading(DP, b, cls=CL); P(f"(3) the gas simulation's crowds: t {r['t']:.2f} ({r['lo']:.2f} to {r['hi']:.2f}); DESI {a['t']:.2f}; apart by {(r['t'] - a['t']) / math.hypot(r['t'] - r['lo'], a['hi'] - a['t']):.1f} errors")
P("LHL2 after; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(C.L.HERE + "/lhl2_after.out", "w").write("\n".join(LG) + "\n")
