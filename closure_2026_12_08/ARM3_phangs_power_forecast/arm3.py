#!/usr/bin/env python3
"""ARM3: power forecast for a counted-arm test of the law on PHANGS galaxies (measured CO rotation curves). Criteria
ARM3_CRITERIA.md (frozen, 486d633d0c). No arm counts are used. --mutate: b = nu(1 - L); must FAIL K2 (exit 1).
kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, re, math, json
import numpy as np
from scipy.special import i0, i1, k0, k1
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "real_research", "data", "phangs_arm3")
MUT = "--mutate" in sys.argv; TAG = "arm3_MUTATE" if MUT else "arm3"
GK = 4.30091e-6; KPC = 3.0857e19; RF = 2.2; SEED = 20261208; LINE = 0.35
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
SIGS = (0.11, 0.20)
QUEREJETA = ["IC1954", "NGC628", "NGC1097", "NGC1300", "NGC1365", "NGC1385", "NGC1512", "NGC1566", "NGC1637", "NGC1672",
             "NGC2090", "NGC2283", "NGC2566", "NGC2835", "NGC2997", "NGC3507", "NGC3627", "NGC4254", "NGC4303", "NGC4321",
             "NGC4535", "NGC4536", "NGC4548", "NGC4579", "NGC4731", "NGC5248", "NGC5643", "NGC6744"]
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def Lg(y): s = np.sqrt(0.25 + 1.0 / y); return -1.0 / (2 * s * y * nu(y))
def boost(y, mode="radial"):
    if mode == "across": return nu(y)
    return nu(y) * ((1 - Lg(y)) if MUT else (1 + Lg(y)))
def y_from_g(x): return x * x / (1 + x)          # inverts y nu(y) = x exactly

def norm(n):
    n = n.upper().replace(" ", "").replace("-", "")
    m = re.match(r"([A-Z]+)0*(\d.*)", n); return (m.group(1) + m.group(2)) if m else n

def read(fn):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, fn)) if not l.startswith("#") and l.strip()]
    h = [c.strip() for c in rows[0]]
    return [dict(zip(h, [c.strip() for c in r])) for r in rows[3:] if len(r) == len(h)]

def fl(s):
    try: return float(s)
    except ValueError: return None

def kappa2(r, v, R):
    i = np.argsort(np.abs(r - R))[:3]; b, a = np.polyfit(r[i], v[i], 1); V = a + b * R
    return (2 * V / R) * (V / R + b), V

def build():
    gal = {norm(g["Name"]): g for g in read("leroy2021_galaxies.tsv")}
    rc = {}
    for r in read("lang2020_tabled1.tsv"):
        rc.setdefault(norm(r["ID"]), []).append((float(r["Rad"]), float(r["VRot"])))
    rows, drop = {}, {"no_leroy": 0, "short_curve": 0, "no_lstar": 0}
    for n, pts in rc.items():
        if n not in gal: drop["no_leroy"] += 1; continue
        g = gal[n]; ls, lm, r25 = fl(g["lstar"]), fl(g["logMstar"]), fl(g["r25"])
        if not ls or lm is None: drop["no_lstar"] += 1; continue
        pts = sorted(pts); r = np.array([p[0] for p in pts]); v = np.array([p[1] for p in pts]); R = RF * ls
        if r.max() < R or len(r) < 3: drop["short_curve"] += 1; continue
        k2, V = kappa2(r, v, R)
        Ms = 10 ** lm; lco = fl(g["logLCO"]); corr = fl(g["Corr"]) or 1.0
        MH2 = 4.35 * 10 ** lco * corr if (lco is not None and not g["l_logLCO"]) else 0.0
        lhi = fl(g["logMHI"]); MHI = 1.33 * 10 ** lhi if lhi is not None else 0.0; RHI = 1.5 * (r25 or 3 * ls)
        e = math.exp(-RF)
        Ss = Ms / (2 * math.pi * ls ** 2) * e; Sm = MH2 / (2 * math.pi * ls ** 2) * e; Sh = MHI / (math.pi * RHI ** 2)
        yy = R / (2 * ls); S0 = (Ms + MH2) / (2 * math.pi * ls ** 2)
        Vd2 = 4 * math.pi * GK * S0 * ls * yy * yy * (i0(yy) * k0(yy) - i1(yy) * k1(yy))
        gNb = (Vd2 / R + GK * MHI * min(1.0, (R / RHI) ** 2) / R ** 2) * 1e6 / KPC
        gobs = V * V / R * 1e6 / KPC
        rows[n] = {"R": R, "V": V, "k2": k2, "S_all": Ss + Sm + Sh, "S_star": Ss, "gobs": gobs, "gNb": gNb, "hi0": lhi is None}
    return rows, drop

def design(rows, names, a0, bsrc="field", mode="radial", sig="S_all"):
    X = []
    for n in names:
        d = rows[n]; mH = d["k2"] * d["R"] / (2 * math.pi * GK * d[sig])   # Sigma in Msun/kpc^2, GK in kpc (km/s)^2/Msun: dimensionless
        y = y_from_g(d["gobs"] / a0) if bsrc == "field" else d["gNb"] / a0
        X.append([1.0, math.log10(mH), math.log10(boost(y, mode))])
    return np.array(X)

def sig_s(X, s0): return s0 * math.sqrt(np.linalg.inv(X.T @ X)[2, 2])

def main():
    J = {"mutate": MUT}; P(f"ARM3 {'MUTATE ' if MUT else ''}run (no arm counts used)")
    rr = np.linspace(1, 10, 10); k2, V = kappa2(rr, np.full(10, 200.0), 4.4)
    e1 = abs(k2 / (2 * 200.0 ** 2 / 4.4 ** 2) - 1); J["K1"] = e1
    P(f"K1 flat-curve kappa: rel err {e1:.1e} (line 1e-6) -> {'PASS' if e1 <= 1e-6 else 'FAIL'}")
    e2 = max(abs(y * nu(y) - x) / x for x in (1e-3, 0.3, 1, 30, 1e4) for y in [y_from_g(x)])
    e3 = []
    for y in (1e-3, 0.1, 1.0, 10.0, 1e3):
        h = 1e-6; Lfd = (math.log(nu(y * (1 + h))) - math.log(nu(y * (1 - h)))) / (math.log(1 + h) - math.log(1 - h))
        e3.append(abs(boost(y) - nu(y) * (1 + Lfd)) / nu(y))
    k2ok = e2 <= 1e-10 and max(e3) <= 1e-6; J["K2"] = {"inv": e2, "fd": max(e3)}
    P(f"K2 inversion {e2:.1e} (1e-10), nu(1+L) vs finite difference {max(e3):.1e} (1e-6) -> {'PASS' if k2ok else 'FAIL'}")
    if MUT:
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n"); sys.exit(1 if not k2ok else 0)
    rows, drop = build(); J["drop"] = drop
    B = sorted(rows); A = [n for n in B if n in {norm(q) for q in QUEREJETA}]
    P(f"\nSample B (Leroy + Lang, curve reaches 2.2 lstar): {len(B)}; dropped {drop}; HI set to 0 in {sum(rows[n]['hi0'] for n in B)}")
    P(f"Sample A (Querejeta spiral masks within B): {len(A)}: {', '.join(A)}")
    J["A"], J["B"] = A, B
    res = {}; words = {}
    for lab, S in (("A", A), ("B", B)):
        P(f"\n== Sample {lab} (n {len(S)}) ==")
        for f, a0 in A0.items():
            for bsrc, mode, sg in (("field", "radial", "S_all"), ("field", "radial", "S_star"), ("baryon", "radial", "S_all"), ("field", "across", "S_all")):
                X = design(rows, S, a0, bsrc, mode, sg); b = 10 ** X[:, 2]
                ss = {s0: sig_s(X, s0) for s0 in SIGS}; cr = float(np.corrcoef(X[:, 1], X[:, 2])[0, 1])
                need = int(math.ceil(len(S) * (ss[0.11] / LINE) ** 2))
                res[f"{lab}|{f}|{bsrc}|{mode}|{sg}"] = {"n": len(S), "sigma_s": ss, "corr": cr, "sd_logb": float(np.std(X[:, 2])),
                                                        "b": [float(b.min()), float(b.max())], "n_needed": need}
                P(f"  {f:9s} b:{bsrc:6s} {mode:6s} Sigma:{sg:6s}: sd(log b) {np.std(X[:, 2]):.4f}, b {b.min():.2f}-{b.max():.2f}, "
                  f"corr {cr:+.3f}; sigma_s {ss[0.11]:.3f} (0.11 dex) / {ss[0.20]:.3f} (0.20); n for 0.35: {need}")
            words[f"{lab}|{f}"] = res[f"{lab}|{f}|field|radial|S_all"]["sigma_s"][0.11] <= LINE
        w = "POWERED" if words[f"{lab}|canonical"] and words[f"{lab}|alt"] else "UNPOWERED"
        J[f"word_{lab}"] = w; P(f"  -> sample {lab}: {w}")
    # K3 on B (and A for information)
    rng = np.random.default_rng(SEED); k3 = {}
    for lab, S in (("B", B), ("A", A)):
        X = design(rows, S, A0["canonical"])
        for case, sl in (("law", -1.0), ("halo", 0.0)):
            mt = X[:, 1] + sl * X[:, 2]; c = math.log10(3.0) - np.median(mt); sv = []
            for _ in range(200):
                N = np.clip(np.round(10 ** (c + mt + rng.normal(0, 0.11, len(mt)))), 1, None)
                sv.append(np.linalg.lstsq(X, np.log10(N), rcond=None)[0][2])
            k3[f"{lab}|{case}"] = (float(np.mean(sv)), float(np.std(sv)))
        P(f"K3 sample {lab}: law-made counts s {k3[lab + '|law'][0]:+.3f} (sd {k3[lab + '|law'][1]:.3f}), "
          f"halo-made s {k3[lab + '|halo'][0]:+.3f} (sd {k3[lab + '|halo'][1]:.3f})")
    J["K3"] = k3; k3ok = abs(k3["B|law"][0] + 1) <= 0.3 and abs(k3["B|halo"][0]) <= 0.3
    P(f"K3 (on B): {'PASS' if k3ok else 'FAIL -> NOT EVALUABLE'}")
    if not (k3ok and e1 <= 1e-6 and k2ok):
        J["word_A"] = J["word_B"] = "NOT EVALUABLE"
    J["res"] = res
    P(f"\nWORDS: sample A {J['word_A']}; sample B {J['word_B']}")
    json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
