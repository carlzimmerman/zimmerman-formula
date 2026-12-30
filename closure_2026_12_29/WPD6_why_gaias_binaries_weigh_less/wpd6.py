"""WPD6. argv: split | 32|33 FOOT | sum
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; import numpy as np
E = np.array([[1.8, -.020, .010], [3.5, -.020, .010], [4.5, -.037, .012], [5.5, -.040, .021], [6.5, .008, .042], [7.5, .079, .021], [8.5, .075, .008]])      # WPD5 B; level below the first bin


def split():
    sys.path.insert(0, str(REPO / "closure_2026_12_02/BMS1_binary_mass_scale_and_veto")); import bms1_mass_scale as S; from astropy.table import Table
    t = Table.read(S.HERE / "data" / "bms1_dr4_masses.fits"); d, flow, _ = S.select(t); MG, lr, sg, ix = S.per_component(d); how = dict(zip(np.array(t["source_id"]).astype(np.int64), [S.s(v) for v in t["combination_method"]])); met = np.array([how[k] for k in d["sid"]])[ix]
    near = [np.argmin([abs(m - np.log(d[c][i] / S.mass_of_MG(g)) - 0) for c in ("m1", "m2")]) for m, i, g in zip(lr, ix, MG)]; sl = np.array([d[("sl1", "sl2")[j]][i] for j, i in zip(near, ix)])
    q = (MG >= 3.5) & (MG <= 7); y = lr - E[1:, 1][np.clip(MG.astype(int) - 3, 0, 5)]; good = sl <= .03; ec = np.char.find(met, "ECLIPSING") >= 0; rng = np.random.default_rng(6); R = {}
    print("%d systems, %d stars at M_G 3.5 to 7; y = ln(Gaia mass / formula) - eclipsing binaries' middle" % (len(d["m1"]), q.sum()))
    def show(nm, k):
        k = q & k; u = np.unique(ix[k]); b = [np.median(np.concatenate([y[k][ix[k] == j] for j in rng.choice(u, len(u))])) for _ in range(1000)] if len(u) > 2 else [np.nan]; R[nm] = (k.sum(), np.median(y[k]) if k.any() else np.nan, np.std(b)); print("%-44s %3d stars  middle %+.3f +- %.3f   half of them within %.3f to %.3f" % (nm, *R[nm], *(np.quantile(y[k], [.25, .75]) if k.any() else (np.nan,) * 2)))
    show("all", q); show("good", good); show("rest", ~good); show("eclipses", ec); show("orbits seen by Gaia", np.char.find(met, "ORBITAL_SB2") >= 0); show("good, eclipses", good & ec); show("good, no eclipses", good & ~ec)
    for a, b in ((0, .015), (.015, .03), (.03, .06), (.06, .12), (.12, .31)): show("stated error %.3f to %.3f" % (a, b), (sl > a) & (sl <= b))
    n, m, e = R["good"]; print("WORD:", "CANNOT TELL" if n < 15 else "BAD MEASUREMENTS" if abs(m) <= .03 and R["rest"][1] <= m - .04 else "REAL DIFFERENCE" if m < -.03 and m <= -2 * e else "CANNOT TELL")


if __name__ == "__main__":
    if sys.argv[1] == "split": split()
    else:
        sys.path.insert(0, str(HERE.parent / "WPD4_the_fresh_samples_with_binary_masses")); import wpd4 as F; F.B = E; F.VAR = ("old", "ecl", "ecl2"); F.EX = REPO / "_external_data" / "wpd6"; F.EX.mkdir(exist_ok=True)      # ecl2 is ecl again with other draws: wpd4 wants two
        F.total() if sys.argv[1] == "sum" else F.go(*sys.argv[1:])
