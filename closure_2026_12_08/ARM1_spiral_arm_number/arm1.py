#!/usr/bin/env python3
"""ARM1: swing-amplified arm number under the law (QUMOND, nu = 1/2 + sqrt(1/4 + 1/y)) vs a dark halo, on SPARC mass
models, against S4G arm classes. Criteria ARM1_CRITERIA.md (frozen, 243e2b0e0c). Stage 1 (power) runs before any
arm class value is read. --mutate: (1 - L) in place of (1 + L); must FAIL K2 (exit 1), outputs arm1_MUTATE.*.
kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, re, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "real_research", "data")
MUT = "--mutate" in sys.argv; TAG = "arm1_MUTATE" if MUT else "arm1"
GPC = 4.30091e-3                       # pc Msun^-1 (km/s)^2
KPC = 3.0857e19                        # m
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
UPS_D, UPS_B = 0.5, 0.7; XS = (1.0, 1.5, 2.0); RF = 2.2; SEED = 20261208
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
def L(y):
    s = math.sqrt(0.25 + 1.0 / y); return -1.0 / (2 * s * y * nu(y))
def boost(y, mode):
    if mode == "across": return nu(y)
    return nu(y) * ((1 - L(y)) if MUT else (1 + L(y)))

def norm(n):
    n = n.upper().replace(" ", "").replace("-", "")
    m = re.match(r"([A-Z]+)0*(\d.*)", n); return (m.group(1) + m.group(2)) if m else n

def read_mrt():
    T = {}
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        t = l.split()   # data rows: Galaxy T D e_D f_D Inc e_Inc L e_L Reff SBeff Rdisk SBdisk MHI RHI Vflat e_Vflat Q Ref
        if len(t) < 18 or not re.fullmatch(r"\d+", t[1]) or not re.fullmatch(r"\d+", t[17]): continue
        try:
            T[t[0]] = {"inc": float(t[5]), "Rd": float(t[11]), "Q": int(t[17])}
        except ValueError:
            pass
    return T

def read_rotmod(name):
    a = np.loadtxt(os.path.join(DATA, "sparc_data", f"{name}_rotmod.dat"))
    return {k: a[:, i] for i, k in enumerate(("R", "V", "eV", "Vgas", "Vdisk", "Vbul", "SBd", "SBb"))}

def at_R(c, R):
    """kappa^2 [(km/s/kpc)^2], Sigma_d [Msun/pc^2], g_N [m/s^2] at R; None if R is outside the curve."""
    r = c["R"]
    if not (r[0] < R < r[-1]): return None
    i = np.argsort(np.abs(r - R))[:3]
    b, a = np.polyfit(r[i], c["V"][i], 1); V = a + b * R; dV = b
    k2 = (2 * V / R) * (V / R + dV)
    sb = c["SBd"]
    if np.any(sb[i] <= 0): return None
    Sig = UPS_D * math.exp(np.interp(R, r, np.log(np.maximum(sb, 1e-30))))
    vb2 = np.interp(R, r, c["Vgas"] * np.abs(c["Vgas"]) + UPS_D * c["Vdisk"] ** 2 + UPS_B * c["Vbul"] ** 2)
    gN = vb2 / R * 1e6 / KPC
    return k2, Sig, gN

def m_halo(k2, R, Sig, X): return k2 * R / (2 * math.pi * GPC * Sig * X) * 1e-3

def bins(m): return 0 if m < 2.5 else (1 if m <= 6 else 2)

def main():
    J = {"mutate": MUT}
    P(f"ARM1 {'MUTATE ' if MUT else ''}run")
    # K1: exponential disc, flat curve
    V0, Rd, S0 = 150.0, 3.0, 500.0; R = RF * Rd
    rr = np.linspace(0.5, 20, 60)
    c = {"R": rr, "V": np.full_like(rr, V0), "SBd": S0 / UPS_D * np.exp(-rr / Rd), "Vgas": 0 * rr, "Vdisk": 0 * rr + 100, "Vbul": 0 * rr}
    k2, Sig, _ = at_R(c, R)
    ana = (2 * V0 ** 2 / R ** 2) * R / (2 * math.pi * GPC * S0 * math.exp(-RF) * 1.5) * 1e-3
    J["K1"] = abs(m_halo(k2, R, Sig, 1.5) / ana - 1); P(f"K1 analytic disc: rel err {J['K1']:.2e} (line 1e-3) -> {'PASS' if J['K1'] <= 1e-3 else 'FAIL'}")
    # K2: nu(1+L) vs finite difference; deep limit nu/2
    e = []
    for y in (1e-3, 0.1, 1.0, 10.0, 1e3):
        h = 1e-6; Lfd = (math.log(nu(y * (1 + h))) - math.log(nu(y * (1 - h)))) / (math.log(1 + h) - math.log(1 - h))
        e.append(abs(boost(y, "radial") - nu(y) * (1 + Lfd)) / nu(y))
    yd = 1e-8; deep = abs(boost(yd, "radial") / (nu(yd) / 2) - 1)
    J["K2"] = {"fd": max(e), "deep": deep}; k2ok = max(e) <= 1e-6 and deep <= 0.01
    P(f"K2 nu(1+L): finite-difference max {max(e):.2e} (1e-6), deep limit {deep:.2e} (0.01) -> {'PASS' if k2ok else 'FAIL'}")
    if MUT:
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n"); sys.exit(1 if not k2ok else 0)
    # sample: cuts, AC presence only
    T = read_mrt()
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "s4g_morph_buta2015_cvrhs.tsv")) if not l.startswith("#") and l.strip()]
    hdr = rows[0]; s4g = {norm(r[0]): r[hdr.index("AC")].strip() for r in rows[3:] if len(r) == len(hdr)}
    gal = []
    for name, t in T.items():
        n = norm(name)
        if n not in s4g or not s4g[n]: continue
        if t["Q"] > 2 or not (30 <= t["inc"] <= 80) or t["Rd"] <= 0: continue
        c = read_rotmod(name); a = at_R(c, RF * t["Rd"])
        if a is None: continue
        gal.append((name, n, t, a))
    J["n_cut"] = len(gal); P(f"\nSample after cuts (AC present, values unread): {len(gal)} galaxies (of {len(T)} SPARC)")
    pred = {}
    for name, n, t, (k2, Sig, gN) in gal:
        R = RF * t["Rd"]; d = {"R": R, "Sigma": Sig, "kappa2": k2}
        for X in XS:
            mh = m_halo(k2, R, Sig, X); d[f"H|{X}"] = mh
            for f, a0 in A0.items():
                y = gN / a0; d[f"y|{f}"] = y
                for mode in ("radial", "across"):
                    d[f"L|{f}|{mode}|{X}"] = mh / boost(y, mode)
        pred[name] = d
    J["pred"] = pred
    # Stage 1: power
    P("\n== Stage 1: power (classes unread) ==")
    Pw = {}
    for f in A0:
        diff = [bins(pred[g][f"H|1.5"]) != bins(pred[g][f"L|{f}|radial|1.5"]) for g in pred]
        Pw[f] = float(np.mean(diff)) if diff else 0.0
        med = np.median([pred[g][f"H|1.5"] for g in pred]); medl = np.median([pred[g][f"L|{f}|radial|1.5"] for g in pred])
        P(f"  {f}: P = {Pw[f]:.3f} (line 0.3); median m_H {med:.2f}, m_L {medl:.2f}; median y {np.median([pred[g][f'y|{f}'] for g in pred]):.2f}")
    J["power"] = Pw; powered = all(v >= 0.3 for v in Pw.values())
    P(f"  -> {'POWERED' if powered else 'UNPOWERED (classes read below as information only)'}")
    # read classes now
    cls = {name: s4g[n] for name, n, t, a in gal}; J["classes"] = cls
    from collections import Counter
    K3n = sum(1 for g in cls if cls[g] in "GM"); J["K3"] = K3n
    P(f"\nClasses: {dict(Counter(cls.values()))}; K3 G+M = {K3n} (line 15) -> {'PASS' if K3n >= 15 else 'FAIL -> NOT EVALUABLE'}")
    BIN = {"G": (1.5, 2.5), "M": (2.5, 6.0)}; MID = {"G": 2.0, "M": 4.0}
    gm = [g for g in cls if cls[g] in "GM"]
    rng = np.random.default_rng(SEED); res = {}
    for f in A0:
        for X in XS:
            for mode in ("radial", "across"):
                hl = np.array([BIN[cls[g]][0] <= pred[g][f"L|{f}|{mode}|{X}"] <= BIN[cls[g]][1] for g in gm], float)
                hh = np.array([BIN[cls[g]][0] <= pred[g][f"H|{X}"] <= BIN[cls[g]][1] for g in gm], float)
                Dv = hl.mean() - hh.mean(); idx = rng.integers(0, len(gm), (10000, len(gm)))
                bs = hl[idx].mean(1) - hh[idx].mean(1); lo, hi = np.percentile(bs, [2.5, 97.5])
                lrL = np.median([math.log10(pred[g][f"L|{f}|{mode}|{X}"] / MID[cls[g]]) for g in gm])
                lrH = np.median([math.log10(pred[g][f"H|{X}"] / MID[cls[g]]) for g in gm])
                res[f"{f}|{X}|{mode}"] = {"hL": hl.mean(), "hH": hh.mean(), "D": Dv, "lo": lo, "hi": hi, "medlog_L": lrL, "medlog_H": lrH,
                                         "nL": int(hl.sum()), "nH": int(hh.sum()), "n": len(gm)}
                P(f"  {f:9s} X {X} {mode:6s}: hits law {int(hl.sum())}/{len(gm)}, halo {int(hh.sum())}/{len(gm)}; D {Dv:+.3f} [{lo:+.3f}, {hi:+.3f}]; "
                  f"median log(m/m_mid) law {lrL:+.3f}, halo {lrH:+.3f}")
    J["res"] = res
    prim = [res[f"{f}|{X}|radial"] for f in A0 for X in XS]
    if K3n < 15: word = "NOT EVALUABLE"
    elif not powered: word = "UNPOWERED"
    elif all(r["D"] >= 0.25 and r["lo"] > 0 for r in prim): word = "LAW PREFERRED"
    elif all(r["D"] <= -0.25 and r["hi"] < 0 for r in prim): word = "HALO PREFERRED"
    else: word = "NO WORD"
    J["word"] = word
    for c_ in "GMF":
        gs = [g for g in cls if cls[g] == c_]
        if gs:
            P(f"  class {c_} ({len(gs)}): median m_H {np.median([pred[g]['H|1.5'] for g in gs]):.2f}, m_L(canonical, radial) "
              f"{np.median([pred[g]['L|canonical|radial|1.5'] for g in gs]):.2f}")
    P(f"\nWORD: {word}")
    json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
