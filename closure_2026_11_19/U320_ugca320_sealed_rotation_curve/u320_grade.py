#!/usr/bin/env python3
"""U320 frozen grading rule (sealed with the prediction; see PREDICTION.md 'Grading rule'). Reads observed_curve.csv
(R_kpc at 6.03 Mpc, V_kms = the paper's pressure-corrected circular speed, err_kms, tracer, read_method) and grades the
sealed prediction of u320.py per footing, with the Newton twin and the FRAGILE variants. Optional reported cross-check:
SPARC DDO 161 rotmod (V_obs, errV), radii rescaled to 6.03 Mpc.
  python3 u320_grade.py [sparc_rotmod_path]
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, csv, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import u320 as M

RWIN = 5.0             # outer window starts at 5 kpc (~2.5 R_e; g_N <= 0.06 a0)
FLOOR = 0.05           # floor on every sigma (ln units)
DIG = 0.5              # digitisation error floor [km/s], added in quadrature per point
COTSI = 1 / math.tan(math.radians(M.INC)) * math.radians(M.EINC)

def load_obs(path):
    r = list(csv.DictReader(open(path)))
    return (np.array([float(x["R_kpc"]) for x in r]), np.array([float(x["V_kms"]) for x in r]),
            np.array([float(x["err_kms"]) for x in r]), [x["tracer"] for x in r])

def grade(R, V, E, ft, newton=False, var=None, Vscale=1.0):
    """returns dict with lnQ, sigma, z, per-point arrays and the word."""
    var = var or {}
    V = V * Vscale
    vl, vn = M.predict(R, ft, **var)
    vp = vn if newton else vl
    lo, hi = M.bracket(R, ft)
    if newton:   # Newton twin's bracket: Upsilon x D only (no field)
        vs = [M.predict(R, ft, u, "none", "actual", D)[1] for u in M.UPS for D in (M.DLO, M.D0, M.DHI)]
        lo, hi = np.min(vs, 0), np.max(vs, 0)
    sp_i = 0.5 * np.log(hi / lo)
    ri = np.log(V / vp)
    si = np.maximum(np.sqrt((np.hypot(E, DIG) / V) ** 2 + COTSI ** 2 + sp_i ** 2), FLOOR)
    zi = ri / si
    w = R >= RWIN - 1e-9
    out = dict(n_window=int(w.sum()), per_point=[dict(R=float(a), Vobs=float(b), Vpred=float(c), ln=float(d), z=float(e)) for a, b, c, d, e in zip(R, V, vp, ri, zi)])
    if w.sum() < 3:
        out.update(word="NO VERDICT", why="fewer than 3 points at R >= 5 kpc"); return out
    Q = V[w].mean() / vp[w].mean(); lnQ = math.log(Q)
    sp = 0.5 * math.log(hi[w].mean() / lo[w].mean())
    smean = np.hypot(E[w], DIG).mean() / V[w].mean()          # correlated: no 1/sqrt(n)
    sig = max(math.sqrt(COTSI ** 2 + smean ** 2 + sp ** 2), FLOOR); z = lnQ / sig
    slope = float(np.polyfit(R[w], ri[w], 1)[0]) if w.sum() >= 3 else float("nan")
    nbad = int(np.sum(np.abs(zi[w]) > 3)); nlow = int(np.sum(zi[w] < -3)); nhigh = int(np.sum(zi[w] > 3))
    if abs(z) <= 2:
        word = "PASSES"
        if max(nlow, nhigh) > w.sum() / 3: word = "NO VERDICT"; out["why"] = "outer mean agrees but > 1/3 of window points off by > 3 sigma one way (shape)"
    elif z < -3: word = "STILL FAILS LOW"
    elif z > 3: word = "STILL FAILS HIGH"
    else: word = "NO VERDICT"; out["why"] = "2 < |z| <= 3"
    out.update(lnQ=lnQ, Q=Q, sigma=sig, z=z, slope_ln_per_kpc=slope, n_bad=nbad, word=word, Vobs_mean=float(V[w].mean()), Vpred_mean=float(vp[w].mean()))
    return out

VARIANTS = [("i -4 deg", None, math.sin(math.radians(M.INC)) / math.sin(math.radians(M.INC - M.EINC))),
            ("i +4 deg", None, math.sin(math.radians(M.INC)) / math.sin(math.radians(M.INC + M.EINC))),
            ("Upsilon 0.2", dict(ups="low"), 1), ("Upsilon 0.8", dict(ups="high"), 1),
            ("e_act 0", dict(eact="none"), 1), ("e_act 0.05", dict(eact="high"), 1), ("helium 1.36", dict(he=1.36), 1),
            ("D -1 sigma", dict(D=M.DLO), 1), ("D +1 sigma", dict(D=M.DHI), 1), ("h 0.1", dict(h=0.1), 1), ("h 0.5", dict(h=0.5), 1),
            ("gas tail extrapolated", dict(extrap=True), 1), ("gas scaled to M_HI", "GNORM", 1), ("RCF1 kernel", dict(kernel="rcf1"), 1)]

def head(w): return w.split()[0] + (" " + w.split()[2] if w.startswith("STILL") else "")

def run(R, V, E, label, out):
    rr = np.concatenate([[0.0], M.GR]); ss = np.concatenate([[M.GS[0]], M.GS]); mg = float(M.TRAPZ(2 * math.pi * rr * ss, rr)) * 1e6
    res = {}
    def P(s): print(s); out.append(s)
    P(f"\n=== {label}: {len(R)} points, {int((R >= RWIN).sum())} in the outer window (R >= {RWIN} kpc) ===")
    tw = grade(R, V, E, "canonical", newton=True)
    P(f"  Newton twin: lnQ {tw.get('lnQ', float('nan')):+.3f} (Q {tw.get('Q', float('nan')):.3f}), z {tw.get('z', float('nan')):+.2f} -> {tw['word']}")
    res["newton"] = tw
    for ft in M.FOOTS:
        g = grade(R, V, E, ft)
        if tw["word"] == "PASSES" and g["word"] == "PASSES": g["word"] = "NO VERDICT"; g["why"] = "Newton twin also passes (no power)"
        frag = []
        for lab, var, vs in VARIANTS:
            if var == "GNORM": var = dict(he=M.HE * M.HE_PAPER * 10 ** M.LOGMHI / mg)
            gv = grade(R, V, E, ft, var=var, Vscale=vs)
            if head(gv["word"]) != head(g["word"]): frag.append(f"{lab}: {gv['word']} (z {gv.get('z', float('nan')):+.2f})")
        word = g["word"] + (" FRAGILE (" + "; ".join(frag) + ")" if frag else "")
        g["word_full"] = word; g["fragile"] = frag; res[ft] = g
        P(f"  {ft}: outer mean V_obs {g.get('Vobs_mean', float('nan')):.2f} vs V_pred {g.get('Vpred_mean', float('nan')):.2f} km/s; lnQ {g.get('lnQ', float('nan')):+.3f} "
          f"(Q {g.get('Q', float('nan')):.3f}), sigma {g.get('sigma', float('nan')):.3f}, z {g.get('z', float('nan')):+.2f}; slope of ln residual {g.get('slope_ln_per_kpc', float('nan')):+.4f} /kpc; "
          f"window points |z| > 3: {g.get('n_bad', 0)} -> {word}")
    P("  per point (canonical | alt): R, V_obs, V_pred, ln(V_obs/V_pred), z")
    for a, b in zip(res["canonical"]["per_point"], res["alt"]["per_point"]):
        P(f"    {a['R']:6.2f} {a['Vobs']:6.2f} | {a['Vpred']:6.2f} {a['ln']:+.3f} {a['z']:+5.2f} | {b['Vpred']:6.2f} {b['ln']:+.3f} {b['z']:+5.2f}")
    return res

if __name__ == "__main__":
    out = ["U320 GRADE (frozen rule; sealed with the prediction). Adopts nothing. kappa = 1/2 FITTED; not theory closed."]
    R, V, E, T = load_obs(os.environ.get("OBS", os.path.join(HERE, "observed_curve.csv")))
    RES = dict(graded=run(R, V, E, "GRADED: paper's Fig. 9 circular speed (HI + H-alpha)", out))
    if len(sys.argv) > 1:
        a = np.loadtxt(sys.argv[1]); Ds = float([l for l in open(sys.argv[1]) if "Distance" in l][0].split("=")[1].split()[0])
        RES["sparc_reported"] = run(a[:, 0] * M.D0 / Ds, a[:, 1], a[:, 2], f"REPORTED ONLY: SPARC DDO 161 (VLA; D_SPARC {Ds} Mpc, radii rescaled to 6.03; already in the record's SPARC sample)", out)
    json.dump(RES, open(os.path.join(HERE, "u320_grade.json"), "w"), indent=1, default=float)
    out.append("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "u320_grade.out"), "w").write("\n".join(out) + "\n")
