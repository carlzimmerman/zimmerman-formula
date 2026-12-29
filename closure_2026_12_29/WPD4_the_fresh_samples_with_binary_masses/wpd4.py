"""WPD4: WBM32 and WBM33 read again with BMS1's scale of Gaia's double-lined binaries. argv: 32|33 FOOT | sum
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json; from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; C28 = HERE.parents[1] / "closure_2026_12_28"; EX = HERE.parents[1] / "_external_data" / "wpd4"; EX.mkdir(exist_ok=True); import numpy as np
B = np.array([[1.8, -.098, .062], [3.5, -.143, .039], [4.5, -.118, .021], [5.5, -.077, .019], [6.5, -.098, .027], [7.5, -.001, .026], [8.5, .090, .024]]); VAR = ("old", "main", "faint")
def f_of(MG, M, wd, lr, var):
    if var == "old": return np.ones(len(MG))
    r = np.exp(np.interp(MG, B[:, 0], lr)); r = np.where(MG > 7.5, 1., r) if var == "faint" else r; r = np.where(wd, 1., r); return (r * M).sum(1) / M.sum(1)
def draws(): return B[:, 1] + B[:, 2] * np.random.default_rng(44).standard_normal((40, 7))


def go(which, foot):
    sys.path.insert(0, str(next(C28.glob("WBM%s_*" % which))))
    if which == "33":
        import wbm33_read as R; D = R.D; v = np.load(R.OUT / "locked_motion.npz")["dv"]; y0 = R.y_of; col = lambda k: D[k]; f = [None]
        R.y_of = lambda *a, **k: (lambda q: (q[0] / f[0], q[1] / np.sqrt(f[0]), q[2]))(y0(*a, **k)); one = lambda: float(R.fit(R.y_of(D, v, R.kC()), R.tab(foot))[0][0])
    else:
        import wbm32_read as R; v = [R.motion(0), R.motion(1)]; y0 = R.yu; col = lambda k: np.concatenate([d[k] for d in R.D2]); f = [None]
        R.yu = lambda *a, **k: (lambda q: [q[0] / f[0], q[1] / np.sqrt(f[0])])(y0(*a, **k)); Bs, NL = R.stat(foot); T = R.tab("main", foot); one = lambda: float(R.fit32(*R.yu(v), Bs, T, NL)[0][0])
    MG, wd, M = col("MG"), col("wd").astype(bool), np.stack([col("M1"), col("M2")], 1)
    for var in VAR: f[0] = f_of(MG, M, wd, B[:, 1], var); (EX / ("%s_%s_%s.json" % (which, var, foot))).write_text(json.dumps(dict(rows=R.rows(v, foot), f=[float(f[0].mean())] + np.quantile(f[0], [.1, .9]).tolist())))
    q = []
    for var in VAR[1:]:
        for lr in draws(): f[0] = f_of(MG, M, wd, lr, var); q.append(one())
    np.save(EX / ("draws_%s_%s.npy" % (which, foot)), np.array(q).reshape(2, 40))


def total():
    E = {}
    for which in ("32", "33"):
        sys.path.insert(0, str(next(C28.glob("WBM%s_*" % which)))); R = __import__("wbm%s_read" % which)
        for var in VAR:
            print("\n######## WBM%s, masses: %s" % (which, var))
            for foot in ("can", "alt"):
                z = json.loads((EX / ("%s_%s_%s.json" % (which, var, foot))).read_text()); box = R.OUT if which == "33" else R.BASE; (box / ("wpd4%s_%s.json" % (var, foot))).write_text(json.dumps(z["rows"])); e = R.errors(z["rows"], foot); q = np.load(EX / ("draws_%s_%s.npy" % (which, foot))); x = 0 if var == "old" else float(q[VAR.index(var) - 1].std(ddof=1)); E[which, var, foot] = (z["rows"]["main"]["beta"], e["stat"], np.sqrt(e["total"] ** 2 + x * x)); print("%s mass factor mean %.3f, 10 to 90 per cent %.3f to %.3f; scatter over the binaries' errors %.3f; error with it %.3f; from Newton %.1f, from the law %.1f" % (foot, *z["f"], x, E[which, var, foot][2], E[which, var, foot][0] / E[which, var, foot][2], (1 - E[which, var, foot][0]) / E[which, var, foot][2]))
            R.word("wpd4" + var)
    print("\n######## joined")
    OLD = dict(can=(.30, .11, .25), alt=(.24, .11, .22))
    for var in VAR:
        for foot in ("can", "alt"):
            for nm, L in (("two fresh samples", [E["32", var, foot], E["33", var, foot]]), ("with the older line, not redone", [E["32", var, foot], E["33", var, foot], OLD[foot]])):
                b, st, t = np.array(L).T; w = t ** -2 / (t ** -2).sum(); m = w @ b; e = np.sqrt(((w * st) ** 2).sum() + (w @ np.sqrt(t * t - st * st)) ** 2); print("%-6s %s %-32s %.2f +- %.2f, from Newton %.1f, from the law %.1f" % (var, foot, nm, m, e, m / e, (1 - m) / e))


if __name__ == "__main__": total() if sys.argv[1] == "sum" else go(*sys.argv[1:])
