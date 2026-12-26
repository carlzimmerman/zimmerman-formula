"""WBM19: the reading. argv: `read` the real motions, both footings, all rows, checks and the word -> wbm19_read.json, wbm19_read.out; `dry TRUTH SEED` the same on made-up skies.
Runs on real motions only when FROZEN_CRITERIA.md is committed. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm19_known import *
import subprocess
from scipy.stats import chi2
FEET = ("can", "alt"); EDGE = np.array([0, .4, 1, 2.5, 6, 1e9])


def side(b, t, cap):
    """WBM1's words; capped at LEANS if the two laws lie under 3.5 errors apart"""
    zN, zL = {f: b[f] / t[f] for f in b}, {f: (b[f] - 1) / t[f] for f in b}
    for need, w in ((3, "FAVOURS "), (2, "LEANS ")):
        w = "LEANS " if cap else w
        if all(abs(zN[f]) < 2 and zL[f] <= -need for f in b): return w + "NEWTON"
        if all(abs(zL[f]) < 2 and zN[f] >= need for f in b): return w + ("THE BOOST" if w == "FAVOURS " else "TO THE BOOST")
    return "CANNOT TELL"


def rows(D, v, foot, A0):
    N = counts9(); K = {uc: [kicks9(D, x, foot, uc) for x in ("published", "slow")] for uc in (UC, 1.5, 2.0)}; R = {}
    P_ = {**PRIOR, 3: (A0, .05)}; go = lambda tag, uc=UC, prior=P_, **kw: R.__setitem__(tag, read(D, v, foot, K[uc], uc=uc, prior=prior, **kw)); go("main")
    for s in ("published", "round", "long"): go("shapes " + s, shape=s)
    for s in ("steep", "flat"): go("sizes " + s, size=s)
    for k in (1., 1.68): go("errors squared times %.2f" % k, k2=k)
    for uc in (1.5, 2.0): go("cut at %.1f" % uc, uc=uc)
    for t, q in {"expected error under 0.10": D["err"] < .10, "inner pair over 2 arcsec": D["ti"] > 2, "inner pair under 2 arcsec": D["ti"] <= 2, "inner under a tenth of outer": D["s"] > 10 * D["si"], "under 15 kAU": D["s"] < 15}.items(): go(t, use=q)
    go("further hidden stars told as 0.10", prior={**P_, 4: (.10, .05)}); go("further hidden stars told as 0.40", prior={**P_, 4: (.40, .05)}); go("mass scale free", prior={k: x for k, x in P_.items() if k != 3}); return R


def checks(D, v, foot, A0):
    N = counts9(); y, u = y_of(D, v, N); B, NL = boost(D, foot); pull = D["gN"] / W.A0[foot]; o = {}
    for x in ("published", "slow"):
        H, t = kicks9(D, x, foot); p, e, _, q, z, sd = fit(D, y, u, B, H, NL, t, prior={**PRIOR, 3: (A0, .05)}, free_c=False, full=True); z = z / z.std(); b = np.digitize(pull[q], EDGE) - 1; n = np.bincount(b, minlength=5); m = np.array([z[b == i].mean() * np.sqrt(n[i]) for i in range(5)]); o[x] = dict(n=n.tolist(), pulls=np.round(m, 2).tolist(), prob=float(chi2.sf((m ** 2).sum(), 2)), p=np.round(p, 3).tolist(), fast=int(((u >= UL) & (u < UT)).sum()))
    return o


if __name__ == "__main__":
    if sys.argv[1] == "read":
        g = lambda *a: subprocess.run(["git", "-C", str(HERE), *a, "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); assert g("log", "--oneline", "-1") and not g("status", "--porcelain"), "rules not committed"
        D = sample(motion=True); V_ = {f: D["dv"] for f in FEET}; out = HERE / "wbm19_read.json"
    else: D = sample(); V_ = {f: made(D, f, float(sys.argv[2]), np.random.default_rng([19, 99, int(sys.argv[3])])) for f in FEET}; out = OUT9 / ("dry_%s_%s.json" % (sys.argv[2], sys.argv[3]))
    M_ = {f: HERE.parent / "WBM20_companion_census" / ("wbm20_read_%s.json" % f) for f in FEET}; assert sys.argv[1] != "read" or all(x.exists() for x in M_.values()), "WBM20 has not been read"
    old = {f: float(np.mean(json.loads(M_[f].read_text())["main"]["p"][3:5])) if sys.argv[1] == "read" else 1. for f in FEET}; print("mass scale told from WBM20's old pairs", old)
    R = {f: rows(D, V_[f], f, old[f]) for f in FEET}; C = {f: checks(D, V_[f], f, old[f]) for f in FEET}; b, t, bad = {}, {}, []
    for f in FEET:
        r = R[f]; m = {k: float(x[:, 0].mean()) for k, x in r.items()}; Z = [np.load(x) for x in sorted(OUT9.glob("known_%s_main_*.npz" % f))]; n, l = np.concatenate([z["N"][:, 0] for z in Z]), np.concatenate([z["L"][:, 0] for z in Z])
        e = dict(stat=max(np.sqrt(.5 * (n.var(ddof=1) + l.var(ddof=1))), r["main"][:, 5].mean()), kind=abs(np.diff(r["main"][:, 0])[0]) / 2, sizes=abs(m["sizes steep"] - m["sizes flat"]) / 2, errors=abs(m["errors squared times 1.68"] - m["errors squared times 1.00"]) / 2, cut=abs(m["cut at 1.5"] - m["cut at 2.0"]) / 2, shapes=np.ptp([m["main"]] + [m["shapes " + s] for s in ("published", "round", "long")]) / 2, known=max(abs(n.mean()), abs(l.mean() - 1)), floor=.05); b[f], t[f] = m["main"], float(np.sqrt(sum(x * x for x in e.values())))
        print("%-3s %d systems, %d under a0: share of the boost %.2f +- %.2f: %.1f errors from Newton, %.1f from the law; the two lie %.1f errors apart | pieces" % (f, len(D["s"]), (D["gN"] < W.A0[f]).sum(), b[f], t[f], b[f] / t[f], (b[f] - 1) / t[f], 1 / t[f]), {k: round(float(x), 3) for k, x in e.items()}, "| mass slope, scale, hidden", np.round(r["main"][:, [1, 3, 4]].mean(0), 3)); print("    ", C[f])
        i, j = r["inner pair over 2 arcsec"].mean(0), r["inner pair under 2 arcsec"].mean(0); g3 = (i[0] - j[0]) / np.hypot(i[5], j[5]); A = r["mass scale free"][:, 3].mean()
        for nm, ok in (("G1 known answers", e["known"] < .15), ("G2 the fit describes the systems", max(x["prob"] for x in C[f].values()) > .003), ("G3 inner pairs near and far apart agree (%.1f errors)" % g3, abs(g3) < 2.5), ("G4 mass scale %.2f" % A, .8 < A < 1.3)): print("    %-60s %s" % (nm, "pass" if ok else "FAIL")); bad += [] if ok else [nm]
    cap = max(t.values()) > 1 / 3.5; w = side(b, t, cap); rw = [(k, side({f: R[f][k][:, 0].mean() for f in FEET}, t, cap)) for k in R["can"] if k not in ("main", "inner pair under 2 arcsec")] + [(x + " kicks only", side({f: R[f]["main"][i, 0] for f in FEET}, t, cap)) for i, x in enumerate(("published", "slow"))]
    for k, x in rw: print("    %-42s %-16s %s" % (k, x, "" if "kicks" in k else " / ".join("%.2f" % R[f][k][:, 0].mean() for f in FEET)))
    other = [k for k, x in rw if x != w]; print("WORD:", "CANNOT TELL (checks: %s)" % ", ".join(bad) if bad else w + (", FRAGILE" if other and w != "CANNOT TELL" else ""), "| by distance alone:", w, "| rows that say otherwise:", other)
    out.write_text(json.dumps(dict(rows={f: {k: np.round(x, 4).tolist() for k, x in R[f].items()} for f in FEET}, checks=C, total=t), indent=1))
