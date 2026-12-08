#!/usr/bin/env python3
"""ARM2: counted spiral arms (Savchenko+2020) vs the law's boost, X-free fit log N = alpha + beta log m_H + s log b.
Criteria ARM2_CRITERIA.md (frozen, 0aa383653b). Stage 1 (power) and the controls run before table 2 is opened.
--mutate: b = nu (1 - L); K2's law case must miss -1 by > 0.3 (exit 1). kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, math, json, itertools
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "real_research", "data", "savchenko2020")
MUT = "--mutate" in sys.argv; TAG = "arm2_MUTATE" if MUT else "arm2"
GK = 4.30091e-6                         # kpc (km/s)^2 / Msun
KPC = 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MSUN_R = 4.65; RF = 2.2; SEED = 20261208; SIG0 = 0.20
PRIM = {"fd": 0.85, "fg": 0.25, "dU": 0.0}
BR = {"fd": (0.85, 0.7, 1.0), "fg": (0.25, 0.1, 0.5), "dU": (0.0, -0.15, 0.15)}
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def Lg(y): s = np.sqrt(0.25 + 1.0 / y); return -1.0 / (2 * s * y * nu(y))
def boost(y, mode="radial"):
    if mode == "across": return nu(y)
    return nu(y) * ((1 - Lg(y)) if MUT else (1 + Lg(y)))

def read(fn):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, fn)) if not l.startswith("#") and l.strip()]
    h = [c.strip() for c in rows[0]]
    return [dict(zip(h, [c.strip() for c in r])) for r in rows[3:] if len(r) == len(h)]

def solve_Rd(rmag, r25_as):
    f = lambda R: 25 - 1.0857 * r25_as / R - 2.5 * math.log10(2 * math.pi * R * R) - rmag
    Rs = 0.5 * r25_as
    if f(Rs) <= 0: return None
    return brentq(f, 1e-4 * r25_as, Rs, xtol=1e-12, rtol=1e-12)

def inputs(g, fd, fg, dU):
    """m_H and g_N at 2.2 R_d for one galaxy, or None."""
    try:
        rmag, rMAG, gr, r25, scale = (float(g[k]) for k in ("rmag", "rMAG", "g-r", "r25", "Scale"))
    except ValueError:
        return None
    Rd_as = solve_Rd(rmag, r25 * 60.0)
    if Rd_as is None: return None
    Rd = Rd_as * scale                          # kpc (Scale in kpc/arcsec)
    Lr = 10 ** (-0.4 * (rMAG - MSUN_R)); Ms = 10 ** (-0.306 + 1.097 * gr + dU) * Lr
    Md = fd * Ms; V = (Ms * (1 + fg) / 47.0) ** 0.25
    R = RF * Rd; S0 = Md / (2 * math.pi * Rd * Rd); Sig = S0 * math.exp(-RF)
    mH = 2 * V * V / (R * 2 * math.pi * GK * Sig)
    yy = R / (2 * Rd); Vd2 = 4 * math.pi * GK * S0 * Rd * yy * yy * (i0(yy) * k0(yy) - i1(yy) * k1(yy))
    gN = (Vd2 / R + GK * (1 - fd) * Ms / R ** 2) * 1e6 / KPC
    return {"Rd": Rd, "V": V, "mH": mH, "gN": gN, "Ms": Ms}

def design(gals, a0, mode, fd, fg, dU):
    rows, names = [], []
    for g in gals:
        d = inputs(g, fd, fg, dU)
        if d is None: continue
        rows.append([1.0, math.log10(d["mH"]), math.log10(boost(d["gN"] / a0, mode))]); names.append(g["Name"])
    return np.array(rows), names

def fit(X, y): return np.linalg.lstsq(X, y, rcond=None)[0]

def boot(X, y, B=10000, seed=SEED):
    rng = np.random.default_rng(seed); idx = rng.integers(0, len(y), (B, len(y)))
    Xb, yb = X[idx], y[idx]
    XtX = np.einsum("bni,bnj->bij", Xb, Xb); Xty = np.einsum("bni,bn->bi", Xb, yb)
    c = np.linalg.solve(XtX, Xty[..., None])[..., 0]
    return np.percentile(c, [2.5, 97.5], axis=0)

def main():
    J = {"mutate": MUT}; P(f"ARM2 {'MUTATE ' if MUT else ''}run")
    # K1
    mu0, Rd0 = 20.0, 10.0; r25 = (25 - mu0) * Rd0 / 1.0857; rm = mu0 - 2.5 * math.log10(2 * math.pi * Rd0 ** 2)
    e1 = abs(solve_Rd(rm, r25) - Rd0) / Rd0; J["K1"] = e1
    P(f"K1 R_d solver: rel err {e1:.1e} (line 1e-6) -> {'PASS' if e1 <= 1e-6 else 'FAIL'}")
    gals = read("savchenko2020_table1.tsv"); J["n_table1"] = len(gals)
    X, names = design(gals, A0["canonical"], "radial", **PRIM)
    # K2 synthetic recovery on the real design
    rng = np.random.default_rng(1); k2 = {}
    for case, sl in (("law", -1.0), ("halo", 0.0)):
        mt = X[:, 1] + sl * X[:, 2]; c = math.log10(3.0) - np.median(mt)
        N = np.clip(np.round(10 ** (c + mt + rng.normal(0, SIG0, len(mt)))), 1, None)
        k2[case] = float(fit(X, np.log10(N))[2])
    okl, okh = abs(k2["law"] + 1) <= 0.3, abs(k2["halo"]) <= 0.3; J["K2"] = k2
    P(f"K2 synthetic recovery: law s {k2['law']:+.3f} (target -1), halo s {k2['halo']:+.3f} (target 0) -> "
      f"{'PASS' if okl and okh else 'FAIL'}")
    if MUT:
        caught = not okl
        P(f"MUTANT: law case {'misses -1 by > 0.3: CAUGHT' if caught else 'within 0.3 of -1: NOT CAUGHT'}")
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n"); sys.exit(1 if caught else 0)
    # Stage 1: power (table 2 unopened)
    P(f"\n== Stage 1: power (Narms unread); {len(gals)} galaxies in table 1 ==")
    pw = {}
    for f, a0 in A0.items():
        X, nm = design(gals, a0, "radial", **PRIM)
        ss = SIG0 * math.sqrt(np.linalg.inv(X.T @ X)[2, 2]); cr = np.corrcoef(X[:, 1], X[:, 2])[0, 1]
        b = 10 ** X[:, 2]
        pw[f] = {"n": len(nm), "sigma_s": ss, "corr": cr, "sd_logb": float(np.std(X[:, 2])), "b_range": [float(b.min()), float(b.max())]}
        P(f"  {f}: n {len(nm)}, sd(log b) {np.std(X[:, 2]):.4f}, b {b.min():.3f}-{b.max():.3f}, corr(log m_H, log b) {cr:+.3f}; "
          f"forecast sigma_s {ss:.3f} (line 0.35)")
    J["power"] = pw; powered = all(v["sigma_s"] <= 0.35 for v in pw.values())
    P(f"  -> {'POWERED' if powered else 'UNPOWERED (Narms read below as information only)'}")
    J["n_dropped_no_Rd"] = len(gals) - pw["canonical"]["n"]
    # read Narms
    t2 = {r["Name"]: r for r in read("savchenko2020_table2.tsv")}
    nlim = sum(1 for n in t2 if t2[n]["l_Narms"]); J["n_lower_limit"] = nlim
    def yvec(nm):
        keep = [i for i, n in enumerate(nm) if n in t2 and not t2[n]["l_Narms"] and t2[n]["Narms"]]
        return keep, np.log10([float(t2[nm[i]]["Narms"]) for i in keep])
    res = {}; allw = {"law": True, "halo": True}
    for f, a0 in A0.items():
        for mode in ("radial", "across"):
            for fd, fg, dU in itertools.product(BR["fd"], BR["fg"], BR["dU"]):
                X, nm = design(gals, a0, mode, fd, fg, dU); keep, y = yvec(nm); Xk = X[keep]
                c = fit(Xk, y); lo, hi = boot(Xk, y); rs = float(np.std(y - Xk @ c, ddof=3))
                ss = rs * math.sqrt(np.linalg.inv(Xk.T @ Xk)[2, 2])
                key = f"{f}|{mode}|{fd}|{fg}|{dU}"
                r = {"n": len(y), "beta": c[1], "s": c[2], "beta_ci": [lo[1], hi[1]], "s_ci": [lo[2], hi[2]], "resid": rs, "sigma_s": ss}
                if mode == "radial":
                    law = lo[2] <= -1 <= hi[2] and hi[2] < 0 and lo[1] > 0
                    halo = lo[2] <= 0 <= hi[2] and lo[2] > -1 and lo[1] > 0
                    allw["law"] &= law; allw["halo"] &= halo; r.update(law=law, halo=halo)
                res[key] = r
                if (fd, fg, dU) == (0.85, 0.25, 0.0) or mode == "radial" and (fd, fg, dU) in ((0.7, 0.1, -0.15), (1.0, 0.5, 0.15)):
                    P(f"  {f:9s} {mode:6s} fd {fd} fg {fg} dU {dU:+.2f}: n {len(y)}; beta {c[1]:+.3f} [{lo[1]:+.3f}, {hi[1]:+.3f}]; "
                      f"s {c[2]:+.3f} [{lo[2]:+.3f}, {hi[2]:+.3f}]; resid {rs:.3f} dex, sigma_s {ss:.3f}")
    J["res"] = res
    srange = [min(r["s"] for k, r in res.items() if "|radial|" in k), max(r["s"] for k, r in res.items() if "|radial|" in k)]
    P(f"\n  radial, all 54 bracket fits: s from {srange[0]:+.3f} to {srange[1]:+.3f}; LAW conditions in all: {allw['law']}; "
      f"HALO conditions in all: {allw['halo']}")
    # one-variable fit and medians (information)
    X, nm = design(gals, A0["canonical"], "radial", **PRIM); keep, y = yvec(nm); Xk = X[keep]
    c1 = fit(Xk[:, [0, 2]], y - Xk[:, 1]); J["one_var_s"] = float(c1[1])
    P(f"  one-variable fit log(N/m_H) on log b (canonical primary): slope {c1[1]:+.3f}; median N {np.median(10 ** y):.1f}, "
      f"m_H {np.median(10 ** Xk[:, 1]):.2f}, m_L {np.median(10 ** (Xk[:, 1] - Xk[:, 2])):.2f}")
    for cl in "GMF":
        ii = [j for j, i in enumerate(keep) if t2[nm[i]]["Typearms"] == cl]
        if ii:
            P(f"  class {cl} ({len(ii)}): median N {np.median(10 ** y[ii]):.1f}, m_H {np.median(10 ** Xk[ii, 1]):.2f}, "
              f"m_L {np.median(10 ** (Xk[ii, 1] - Xk[ii, 2])):.2f}")
    n_fit = len(y); J["K3"] = n_fit
    P(f"\nK3: {n_fit} galaxies in the fit (line 60) -> {'PASS' if n_fit >= 60 else 'FAIL -> NOT EVALUABLE'}; "
      f"lower limits dropped {nlim}; no R_d solution {J['n_dropped_no_Rd']}")
    if n_fit < 60 or not (J["K1"] <= 1e-6 and okl and okh): word = "NOT EVALUABLE"
    elif not powered: word = "UNPOWERED"
    elif allw["law"]: word = "LAW PREFERRED"
    elif allw["halo"]: word = "HALO PREFERRED"
    else: word = "NO WORD"
    J["word"] = word; P(f"\nWORD: {word}")
    json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
