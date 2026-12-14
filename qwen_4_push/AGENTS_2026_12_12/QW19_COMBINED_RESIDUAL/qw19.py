#!/usr/bin/env python3
"""QW19_COMBINED_RESIDUAL: grade QW18's combined-model transfer after removing the clipped-gapper N-bias
(Gaussian mocks) and the nuisance features. Implements FROZEN_CRITERIA.md literally; open readings in
DEPARTURES.md.
  nice -n 17 python3 -I -B -W ignore qw19.py            -> qw19_results.json/.out
  nice -n 17 python3 -I -B -W ignore qw19.py --inject   -> qw19_k2_injection.json/.out (K2 twin)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
QW18 = os.path.join(HERE, "..", "QW18_RESIDUAL_FEATURES", "qw18.py")
INJECT = "--inject" in sys.argv
src = open(QW18).read()
src = src[:src.index("# ------------------------------------------------------------------ per footing")]
NS = {"__file__": os.path.abspath(QW18), "__name__": "qw18_defs"}
argv = sys.argv; sys.argv = [QW18]                    # QW18's own --inject switch stays off
exec(compile(src, "qw18.py[defs]", "exec"), NS)
sys.argv = argv
np = NS["np"]; R = NS["R"]; X_all = NS["X_all"]; half = NS["half"]; pix = NS["pix"]; FN = NS["FNAMES"]
gapper = NS["gapper"]; ols = NS["ols"]
from sklearn.linear_model import Lasso, lasso_path
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingRegressor
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
t0 = time.time()
P(f"QW19_COMBINED_RESIDUAL{' [K2 INJECTION TWIN]' if INJECT else ''}; sample from qw18.py (definitions only): {len(R['sig'])} groups")

# ---------------------------------------------------------------- step 1 bias mocks
N0 = NS["nspec_all"][R["gi"]]
rng = np.random.default_rng(19)
bias = np.full(len(N0), np.nan); nskip = np.zeros(len(N0), int)
for i in range(len(N0)):
    vals = []
    for _ in range(50):
        v = rng.normal(0.0, R["sig"][i], N0[i]); keep = np.ones(len(v), bool)
        for _ in range(3):
            if keep.sum() < 2: break
            keep = np.abs(v) <= 3 * gapper(v[keep])
        if keep.sum() < 5: nskip[i] += 1; continue
        vals.append(np.log10(gapper(v[keep])))
    if nskip[i] <= 10: bias[i] = np.mean(vals) - np.log10(R["sig"][i])
mok = np.isfinite(bias)
P(f"mocks: 50 per group (seed 19); groups dropped (> 10 of 50 mocks below 5 members) {int((~mok).sum())}; "
  f"bias median {np.median(bias[mok]):+.4f} dex, 5-95% {np.percentile(bias[mok],5):+.4f}..{np.percentile(bias[mok],95):+.4f} "
  f"({time.time()-t0:.0f} s)")

NUIS = ["F2_Nspec", "F3_logNall", "F13_assigned_frac"]
PHYS = ["F4_quiescent_frac", "F5_mean_gr", "F6_central_dominance", "F7_mag_gap", "F8_z", "F9_logRrms",
        "F10_local_density", "F11_log_dist_larger", "F12_vcen_over_sigma"]
assert not set(NUIS) & set(PHYS)
iN = [FN.index(f) for f in NUIS]; iP = [FN.index(f) for f in PHYS]


def jk_rho(p, y, groups):
    ug = np.unique(groups); th = []
    for g in ug:
        k = groups != g; th.append(np.corrcoef(p[k], y[k])[0, 1])
    th = np.array(th); G = len(ug)
    return float(np.sqrt((G - 1) / G * np.sum((th - th.mean()) ** 2)))


def lasso_1se(X, y, groups):
    alphas, _, _ = lasso_path(X, y - y.mean(), n_alphas=100, eps=1e-3)
    folds = list(GroupKFold(5).split(X, y, groups))
    mse = np.zeros((len(folds), len(alphas)))
    for fi, (tr, te) in enumerate(folds):
        for ai, al in enumerate(alphas):
            m = Lasso(alpha=al, max_iter=20000).fit(X[tr], y[tr])
            mse[fi, ai] = np.mean((y[te] - m.predict(X[te])) ** 2)
    mm, se = mse.mean(0), mse.std(0, ddof=1) / np.sqrt(len(folds))
    im = int(np.argmin(mm)); return float(alphas[np.where(mm <= mm[im] + se[im])[0]].max())


results = {}
for foot, a0 in NS["FOOTINGS"].items():
    P(f"\n=== footing {foot} (a0 = {a0:.4e}) ===")
    Mkg = R["Mb"] * NS["MSUN"]; rr = R["rrms"] * NS["KPC"]
    regime = NS["G_SI"] * Mkg / rr ** 2 < 0.5 * a0
    r = np.log10(R["sig"]) - np.log10((4 / 81 * NS["G_SI"] * Mkg * a0) ** 0.25 / 1e3)
    F1 = np.log10(R["Mb"])
    sel = regime & NS["finite"] & mok
    A = sel & (half == "A"); B = sel & (half == "B")
    if INJECT:
        j6 = FN.index("F6_central_dominance")
        r = r + 0.05 * (X_all[:, j6] - X_all[A, j6].mean()) / X_all[A, j6].std()
    rc = r - bias
    nA, nB = int(A.sum()), int(B.sum())
    out = dict(footing=foot, a0=a0, nA=nA, nB=nB, nuisance=NUIS, physics=PHYS, inject=INJECT)
    P(f"half A {nA}, half B {nB}")
    if nA < 1000 or nB < 1000:
        out["word"] = "NO-DATA"; results[foot] = out; continue
    # K4 printed: slope of r_c (and of r) vs F2 on B
    j2 = FN.index("F2_Nspec")
    for lab, y in (("r", r), ("r_c", rc)):
        s, se, _ = NS["slope_test"](y[B], X_all[B, j2][:, None], pix[B])
        out[f"K4_{lab}"] = dict(slope_per_member=s, z=s / se)
        P(f"K4 (printed): slope of {lab} vs F2 on B {s:+.5f} dex per member, z {s/se:+.2f}")
    # step 2 nuisance removal on A
    Z = lambda m: np.column_stack([F1[m], F1[m] ** 2, X_all[m][:, iN]])
    bn, _ = ols(rc[A], Z(A))
    fit = lambda m: bn[0] + Z(m) @ bn[1:]
    yA, yB = rc[A] - fit(A), rc[B] - fit(B)
    out["nuisance_coef"] = bn.tolist()
    mu, sd = X_all[A][:, iP].mean(0), X_all[A][:, iP].std(0)
    XA, XB = (X_all[A][:, iP] - mu) / sd, (X_all[B][:, iP] - mu) / sd
    gA, gB = pix[A], pix[B]
    # step 3 primary Lasso
    al = lasso_1se(XA, yA, gA)
    las = Lasso(alpha=al, max_iter=20000).fit(XA, yA)
    cA = las.coef_
    out["lasso_A"] = dict(alpha=al, coef=dict(zip(PHYS, cA.tolist())))
    P(f"Lasso on A (1-SE alpha {al:.3e}): " + (", ".join(f"{n} {c:+.4f}" for n, c in zip(PHYS, cA) if c != 0) or "none"))
    hgb = HistGradientBoostingRegressor(max_depth=3, max_iter=300, learning_rate=0.05, random_state=19).fit(XA, yA)
    r2 = lambda y, p: float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2))
    out["boosting_R2"] = dict(A=r2(yA, hgb.predict(XA)), B=r2(yB, hgb.predict(XB)))
    P(f"secondary boosting (printed): R2 on A {out['boosting_R2']['A']:.4f}, on B {out['boosting_R2']['B']:.4f}")
    if np.all(cA == 0):
        out["word"] = "COMBINED-NONE"; P("word COMBINED-NONE (Lasso selects no physics feature)"); results[foot] = out; continue
    # step 4 grade on B
    pB = las.predict(XB)
    rho = float(np.corrcoef(pB, yB)[0, 1]); se = jk_rho(pB, yB, gB); z = rho / se; R2B = r2(yB, pB)
    lasB = Lasso(alpha=al, max_iter=20000).fit(XB, yB); cB = lasB.coef_
    stable = [n for n, a, b in zip(PHYS, cA, cB) if a != 0 and b != 0 and np.sign(a) == np.sign(b)
              and abs(a) >= 0.01 and abs(b) >= 0.01]
    out["B"] = dict(rho=rho, se_jk=se, z=z, R2=R2B, coef_B=dict(zip(PHYS, cB.tolist())), stable=stable,
                    R2_A_insample=r2(yA, las.predict(XA)))
    if z >= 5 and R2B >= 0.03 and stable: w = "COMBINED-FOUND"
    elif (3 <= z < 5) or (z >= 5 and (R2B < 0.03 or not stable)): w = "COMBINED-WEAK"
    else: w = "COMBINED-NONE"
    out["word"] = w
    P(f"B: rho {rho:+.4f}, jackknife SE {se:.4f}, z {z:+.2f}, R2_B {R2B:.4f} (A in-sample {out['B']['R2_A_insample']:.4f}); "
      f"stable features {stable or 'none'}  ->  word {w}")
    P("   B-only Lasso coefficients: " + ", ".join(f"{n} {c:+.4f}" for n, c in zip(PHYS, cB) if c != 0))
    if not INJECT:
        rngk = np.random.default_rng(19); n5 = n3 = 0
        for _ in range(200):
            yp = rngk.permutation(yB); rp = np.corrcoef(pB, yp)[0, 1]; zp = rp / jk_rho(pB, yp, gB)
            n5 += zp >= 5; n3 += zp >= 3
        out["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), n=200, pass_=bool(n5 == 0 and n3 <= 10))
        P(f"K1 null: z >= 5 in {n5}/200, z >= 3 in {n3}/200 -> {'PASS' if out['K1']['pass_'] else 'FAIL'}")
    results[foot] = out

words = {f: results[f]["word"] for f in results}
if INJECT:
    ok = all(words[f] == "COMBINED-FOUND" and "F6_central_dominance" in results[f]["B"]["stable"] for f in words)
    lane = "K2 PASS" if ok else "K2 FAIL"
else:
    shared = set.intersection(*[set(results[f].get("B", {}).get("stable", [])) for f in words])
    lane = ("COMBINED-FOUND" if all(w == "COMBINED-FOUND" for w in words.values()) and shared
            else " / ".join(words[f] for f in ("canonical", "alt")))
    if not all(results[f].get("K1", {"pass_": True})["pass_"] for f in words): lane = "NO VERDICT (K1 null fired)"
P(f"\nLANE: {lane}   ({', '.join(f'{f} {w}' for f, w in words.items())})")
P(f"runtime {time.time()-t0:.0f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
tag = "qw19_k2_injection" if INJECT else "qw19_results"
json.dump(dict(lane=lane, footings=results, qw18_commit="71dbdeb102"), open(os.path.join(HERE, tag + ".json"), "w"),
          indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n")
