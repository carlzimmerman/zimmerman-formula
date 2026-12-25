"""usage: twin_step5_raise_pairs.py cls.  (a) factor on every dwarf's ordinary mass for the chance to reach 1 in 20; (b) ten dearest pairs; (c) the strict one-pair bound."""
import sys, os, json, math, numpy as np, twin_common as t
from math import erfc
cls = int(sys.argv[1]); out = os.path.join(t.HERE, f"twin_step5_c{cls}.jsonl")
D = t.load_dwarfs(); C, _ = t.load_clusters(); S = t.Set(C+D); n = len(S.y); w = 1/S.e**2
done = {(r["room"], round(r["lgf"], 4)): r for r in map(json.loads, open(out))} if os.path.exists(out) else {}
def p(rname, lgf):
    key = (rname, round(lgf, 4))
    if key not in done:
        rm = t.room(dict(none=(0, 0, 0), half=t.HALF, full=t.FULL)[rname]); c = t.cost(S.lM+np.where(S.d, lgf*t.LN10, 0), S.lr, S.lR, cls, rm)
        T, A, _, _ = t.three(S.y, w, c, S.d); k, m, Ts, v, g = t.chance(A["x"], S.e, c, S.d, T)
        done[key] = r = dict(room=rname, lgf=round(lgf, 4), T=T, k=k, n=m, viol=v); open(out, "a").write(json.dumps(r)+"\n")
    return done[key]["k"]/done[key]["n"]
if __name__ == "__main__":
    rows = []
    for rname in ("full", "half"):
        rm = t.room(dict(half=t.HALF, full=t.FULL)[rname]); c = t.cost(S.lM, S.lr, S.lR, cls, rm)
        A = t.solve(S.y, w, c, want_lam=True); x = A["x"]
        ex = S.y[:, None]-S.y[None, :]-c; z = ex/np.sqrt(S.e[:, None]**2+S.e[None, :]**2); np.fill_diagonal(z, -9)
        cross = S.d[:, None] != S.d[None, :]; z2 = np.where(cross, z, -9); ncross = int(cross.sum())
        print(f"\nclass {cls} {rname} room: ten dearest dwarf-cluster pairs, each pair alone (price = chi2 of that pair alone)")
        for q in np.argsort(-z2, axis=None)[:10]:
            i, j = divmod(q, n); a, b = S.b[i], S.b[j]
            print(f"  fast {a['name']:14s} logM {np.log10(a['M']):5.2f} r {a['r']:6.1f} R {a['R']:5.0f} S {a['S']:5.2f} | slow {b['name']:14s} logM {np.log10(b['M']):5.2f} r {b['r']:6.1f} R {b['R']:5.0f} S {b['S']:5.2f} | speed ratio {a['S']/b['S']:5.2f} allowed {math.exp(c[i, j]):5.2f} | price {z2[i, j]**2:5.1f}")
        zm = z2.max(); one = 0.5*erfc(zm/math.sqrt(2)); print(f"  strict bound, any law of the class, any truth: dearest pair at {zm:.2f} errors, one-sided {one:.1e}, times {ncross} pairs = {min(1, one*ncross):.2g}")
        print("  broken pairs: dwarf too fast against cluster", int(((ex > 0) & S.d[:, None] & ~S.d[None, :]).sum()), "; cluster too fast against dwarf", int(((ex > 0) & ~S.d[:, None] & S.d[None, :]).sum()), "; cluster-cluster", int(((ex > 0) & ~S.d[:, None] & ~S.d[None, :]).sum()), "; dwarf-dwarf", int(((ex > 0) & S.d[:, None] & S.d[None, :]).sum()))
        lam = A["lam"]; s = lam.sum()
        print("  largest multipliers in the joint fit:", "; ".join(f"{S.name[i]}/{S.name[j]} {lam[i, j]/s:.2f}" for i, j in (divmod(q, n) for q in np.argsort(-lam, axis=None)[:10])))
    print(flush=True)
    for rname in ("none", "full", "half"):
        grid = [0.0, .2, .4, .6, .8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]; ps = []
        for g in grid: ps.append(p(rname, g))
        print(f"class {cls} room {rname}: chance against lg(factor)", " ".join(f"{g}:{q:.3f}" for g, q in zip(grid, ps)), flush=True)
        i = next((i for i, q in enumerate(ps) if q >= .05), None)
        if i is None: print("   never reaches 1 in 20 up to a factor 1000"); continue
        if i == 0: print("   no raise needed"); continue
        lo, hi = grid[i-1], grid[i]
        for _ in range(6):
            m = .5*(lo+hi)
            if p(rname, m) >= .05: hi = m
            else: lo = m
        print(f"   chance reaches 1 in 20 at a factor {10**hi:.1f}  (mass-to-light {2*10**hi:.0f}); chance there {p(rname, hi):.3f}; largest T-chance on the grid {max(ps):.3f}", flush=True)
