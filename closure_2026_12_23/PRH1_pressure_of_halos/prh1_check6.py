"""PRH1 check 6 of the frozen page (companions per host, sky against boxes) and, after the fact, the share of companions round false centres in the boxes, with S0 of true centres alone.
python3 -B -W ignore prh1_check6.py -> prh1_check6.out"""
from prh1_after2 import *
def cj(a):
    D = load(*a); o = []; cen = None
    if a[0] == "box": d = np.load(os.path.join(W, f"box_{a[1]}_{a[2]}_1.6.npz")); cen = np.concatenate([np.tile(d[f"cen{ax}"], 5) for ax in range(3)]).astype(bool)
    for c in (1, 2, 3):
        n = company(D, c); h = D["c"] == c; per = [n[h & (D["q"] == q)].mean() for q in range(5)]; lm = [D["lm"][h & (D["q"] == q)].mean() for q in range(5)]; w = n * D["wz"]; x = None
        if cen is not None: e = np.array(NE[c]["e"]); f = lambda s: float(np.exp(solve(reduce(D, c, sel=s), None, MAIN, e=e)["lnS"])); x = (w[h & ~cen].sum() / w[h].sum(), f(cen), f(~cen))
        o.append((per, lm, x))
    return a, o
if __name__ == "__main__":
    L = []; say = lambda s: (P(s), L.append(s)); J = [("sky", "both", 0)] + [("box", n, x) for n in ("um", "tng") for x in (.12, .4)]
    with ProcessPoolExecutor(4) as e: R = dict(e.map(cj, J))
    for i, c in enumerate((1, 2, 3)):
        s = R[J[0]][i]; say(f"class {EB[c]} to {EB[c + 1]}: companions per host by redshift shell, sky {np.round(s[0], 2).tolist()} (mean log star mass {np.round(s[1], 2).tolist()})")
        for a in J[1:]: b = R[a][i]; say(f"   {a[1]} noise {a[2]}: {np.round(b[0], 2).tolist()} (star mass {b[1][0]:.2f}); sky over box {np.round(np.array(s[0]) / np.array(b[0]), 2).tolist()}; companions round false centres {b[2][0]:.2f}; S0 true centres {b[2][1]:.2f}, false {b[2][2]:.2f}")
    open(HERE + "/prh1_check6.out", "w").write("\n".join(L) + "\n")
