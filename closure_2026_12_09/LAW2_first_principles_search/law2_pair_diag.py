"""LAW2 diagnostic (DEPARTURES D2, sets no word): the separating pair V4 x V7 on the measured rows, and its
Sigma_b analogue.  Writes law2_pair_diag.json."""
import json, math
import numpy as np
import law2_core as C, law2_rule0 as R0
O = C.build(); out = {}
for foot in ("canonical", "alt"):
    a0 = C.A0[foot]; r0 = json.load(open("law2_rule0.json"))[foot]["pairs"]["V4xV7"]
    w = np.array(r0["w"]); t = r0["t_star"]; sgn = 1 if r0["sense"] == "higher" else -1
    lx = lambda x: np.log10(np.clip(x, 1e-300, None))
    def f(o): return float(w @ lx(np.array([C.var(o, "V4", a0), C.var(o, "V7", a0)])))
    res = {}
    for grp in ("HUD", "FRIDA", "AGC114905", "SPARC", "COMA"):
        rows = [o for o in O if o["group"] == grp]
        if grp == "COMA":
            lift = [sgn * f(o) >= sgn * t for o in rows]; res[grp] = dict(n=len(rows), frac_switched=float(np.mean(lift))); continue
        D = np.array([o["D"][foot] for o in rows]); y = np.array([o["gbar"] / a0 for o in rows]); nu = C.nu_B(y)
        lift = np.array([sgn * f(o) >= sgn * t for o in rows])
        Dp = D + np.where(lift, np.log10(nu), 0.0)                     # boost off (S = 0) on the lift side
        res[grp] = dict(n=len(rows), frac_switched=float(lift.mean()), D_median=float(np.median(D)), D_after_median=float(np.median(Dp)),
                        rms_injected=float(np.sqrt(np.mean(np.where(lift, np.log10(nu), 0.0) ** 2))))
    # Sigma_b analogue: V7 with M_b in place of M_star
    def v7b(o, a):
        Gs = C.G; rh = o["rh"] * C.KPC; return (o["Mb"] * C.MSUN / (2 * math.pi * rh * rh)) / (a / (2 * math.pi * Gs))
    def pair_b(o, a):
        return float(np.array(r0["w"]) @ lx(np.array([C.var(o, "V4", a), v7b(o, a)])))
    # refit the discriminant for the Sigma_b pair on HUD vs SPARC, then the frozen test
    H = np.array([[lx(C.var(o, "V4", a0)), lx(v7b(o, a0))] for o in O if o["group"] == "HUD"])
    S = np.array([[lx(C.var(o, "V4", a0)), lx(v7b(o, a0))] for o in O if o["group"] == "SPARC"])
    wb = np.linalg.solve(np.cov(H.T) + np.cov(S.T), H.mean(0) - S.mean(0))
    tb = R0.test(O, lambda o, a, wb=wb: float(wb @ lx(np.array([C.var(o, "V4", a), v7b(o, a)]))), a0)
    tb7 = R0.test(O, lambda o, a: v7b(o, a), a0)
    res["Sigma_b_single"] = {k: tb7[k] for k in ("AUC_HUD", "AUC_FRIDA", "SPARC_leak_frac", "COMA_sparc_side", "word")}
    res["V4_x_Sigma_b"] = {k: tb[k] for k in ("AUC_HUD", "AUC_FRIDA", "SPARC_leak_frac", "HUD_lift_frac", "AGC_lift", "COMA_sparc_side", "R2_held", "word")}
    out[foot] = res; print(foot, json.dumps(res))
json.dump(out, open("law2_pair_diag.json", "w"), indent=1, default=float)
