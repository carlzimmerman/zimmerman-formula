#!/usr/bin/env python3
"""MUT2 charge GA: the chameleon/symmetron sector on the winning screen, scanned over
(beta^2, m, rho_c, p_s) with the derived Yukawa ESD, the fifth-force bounds imposed, and the
full 17-row card for the best points.  Writes charge_ga.json.  No gate word."""
import os, sys, json, math, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
import mut2_charge as CH
P = M.M1.P
BEST = json.load(open(os.path.join(HERE, "cand_cham.json")))
m13 = CH._load13()
P("MUT2 charge GA; kappa = 1/2 and 5.41 FITTED; footings never pooled; no network")
P(f"rho_gal {CH.RHO_GAL:.2g}, rho_sun {CH.RHO_SUN:.2g}, rho_cl {CH.RHO_CL:.2g}")

def margin(beta2, m, rho_c, ps):
    """max(|Z_OUTER|,|Z_MID|)/2 on both h cells, and the health words."""
    eps_gal = min(1.0, (rho_c / CH.RHO_GAL) ** ps)
    eps_cl = min(1.0, (rho_c / CH.RHO_CL) ** ps)
    eps_sun = min(1.0, (rho_c / CH.RHO_SUN) ** ps)
    law_ok = 2.0 * beta2 * eps_gal <= 1e-3
    sun_ok = beta2 * eps_sun <= 1.15e-5
    co = CH.yukawa_g13(beta2, m, eps_cl)
    Z, Zm = CH.grade_yukawa_g13(co)
    zmax = max(max(abs(z) for z in Z.values()), max(abs(z) for z in Zm.values()))
    return dict(beta2=beta2, m=m, rho_c=rho_c, p_s=ps, eps_gal=eps_gal, eps_cl=eps_cl,
                law_ok=bool(law_ok), sun_ok=bool(sun_ok), Z=Z, Zmid=Zm, margin=zmax / 2.0,
                g13_pass=bool(all(abs(z) <= 2 for z in Z.values()) and all(abs(z) <= 2 for z in Zm.values())))

rows = []
for beta2 in (1.05, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5):
    for m in (0.4, 0.7, 1.0, 1.5, 2.0, 3.0):
        for rho_c in (1e-24, 3e-24, 1e-23, 3e-23, 1e-22):
            for ps in (1.0, 2.0):
                rows.append(margin(beta2, m, rho_c, ps))
ok = [r for r in rows if r["law_ok"] and r["sun_ok"] and r["g13_pass"]]
P(f"points {len(rows)}; health+G13a pass {len(ok)}")
ok.sort(key=lambda r: r["margin"])
for r in ok[:12]:
    P("  b2 %.2f m %.1f rc %.1e ps %.0f | eps_gal %.2e eps_cl %.2f | Zout %+.2f/%+.2f Zmid %+.2f/%+.2f margin %.3f" % (
        r["beta2"], r["m"], r["rho_c"], r["p_s"], r["eps_gal"], r["eps_cl"],
        r["Z"]["h0672"], r["Z"]["h0686"], r["Zmid"]["h0672"], r["Zmid"]["h0686"], r["margin"]))
best = ok[0] if ok else None
json.dump(dict(points=len(rows), passing=len(ok), best=best, top=ok[:40],
               note="margins are max|Z|/2; the G13a line is 1.0"), open(os.path.join(HERE, "charge_ga.json"), "w"),
          indent=1, default=float)
if best:
    # the full card at the best point
    g = json.loads(json.dumps(BEST))
    g["charge"].update(sector="chameleon", profile="yukawa", beta=math.sqrt(best["beta2"]),
                       m=best["m"], rho_c=best["rho_c"], p_s=best["p_s"])
    for f in M.FOOT:
        r = M.evaluate(g, f)
        P(f"[{f}] {r['stage']} {r.get('tally')} N_fit {M.n_fit(g)}")
        if r["stage"] == "card":
            cc = r["num"].get("charge", {})
            P("  Zout " + json.dumps({k: round(v, 3) for k, v in cc.get("Z", {}).items()})
              + " Zmid " + json.dumps({k: round(v, 3) for k, v in cc.get("Zmid", {}).items()}))
            P("  row " + json.dumps(r["row"]))
            P("  ladder " + json.dumps(r["ladder"]))
    json.dump(g, open(os.path.join(HERE, "member_chameleon_best.json"), "w"), indent=1)
    P("written charge_ga.json, member_chameleon_best.json")
