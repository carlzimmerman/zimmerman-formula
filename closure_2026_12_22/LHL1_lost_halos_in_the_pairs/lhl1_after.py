"""LHL1, after both sources were read (no vote): 1. Simba's companions read exactly as DESI's (source C's method on source S's galaxies). 2. UM's lost galaxies' factor measured on pair-like galaxies instead of WFI15's table. 3. the same slope for UM without any lost galaxy.
python3 -W ignore -B lhl1_after.py -> lhl1_after.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = ["x"]; from lhl1_sky import *
def main():
    np.seterr(all="ignore"); H = sky("desi"); d, J = slope(H); v = jv(J); W = 1 / v; W /= W.sum(); sh = json.load(open(HERE + "/lhl1_sky_checks.json"))["shape"]; B = box("desi"); o = opt("desi")
    ys = float((W * d).sum()); P(f"ln speed at 50 to 120 kpc less that at 200 to 400 kpc, DESI's weights for the nine cells: DESI {ys:+.3f} +- {math.sqrt(jv((W * J).reshape(40, 9).sum(1))):.3f}")
    um = lambda q, t: float(np.nansum(W * np.mean([slope0(B[q, t, e]) for e in (1, 2, 3)], 0))); P("UM: " + ", ".join(f"q {q} t {t:g} {um(q, t):+.3f}" for q in ("one", "main") for t in (0., 1., 1.5)) + f"; with gas and stars add {sh:+.3f}")
    G_, g = catalogue("simbaN", 1); den = grid("desi", o); hh = np.zeros((2, 3, 3, 27, nb))
    for dr in (1, 2, 3):
        TB = pairs(G_, g, den, o, dr); rg = np.random.default_rng(1000 + dr)
        for si, s in enumerate(SM):
            for T in TB:
                Q = prep(T, s, o, F.see(T, s, o, rg)); k = Q["k"]; h = T["I"][k]; R = T["R"][k]
                for ri, (a, z) in enumerate(RN): u = (R > a) & (R < z); np.add.at(hh[ri, si], (Q["ib"][h][u], T["blk"][h][u], Q["b"][u]), 1.)
    d, J = slope(hh); w = np.where(np.isfinite(d) & np.isfinite(J).all(0), W, 0); w = w / w.sum(); P(f"Simba, read as DESI is: {np.nansum(w * d):+.3f} +- {math.sqrt(jv(np.array([np.nansum(w * j) for j in J]))):.3f} (companions near and far in three draws {int(hh[0].sum())}, {int(hh[1].sum())}; one room in sixteen of UM)")
    sp = lambda H_: np.exp(np.array([np.nansum(w * x) for x in speeds(H_.sum(3))])); P("   ln-mean speeds near, far, km/s: DESI " + S.f2(sp(H), 0) + "; UM t 0 " + S.f2(sp(np.mean([B["one", 0., e] for e in (1, 2, 3)], 0)), 0) + "; UM t 1 " + S.f2(sp(np.mean([B["one", 1., e] for e in (1, 2, 3)], 0)), 0) + "; UM q main t 1 " + S.f2(sp(np.mean([B["main", 1., e] for e in (1, 2, 3)], 0)), 0) + "; Simba " + S.f2(sp(hh), 0))
    U = S.um()
    for c in ("P", "A"): k = S.cls(U, c); b = np.digitize(U["x"][k], S.XB) - 1; o_ = U["orp"][k]; r = [math.sqrt(U["u2"][k][~o_ & (b == j)].mean() / U["u2"][k][o_ & (b == j)].mean()) for j in range(4)]; f = [float((1 + S.fac(U)[k][o_ & (b == j)]).mean()) for j in range(4)]; P(f"class {c}: others over lost, measured by bin " + S.f2(r, 2) + "; the table's factor there " + S.f2(f, 2))
if __name__ == "__main__": main(); P("LHL1, after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_after.out", "w").write("\n".join(LG) + "\n")
