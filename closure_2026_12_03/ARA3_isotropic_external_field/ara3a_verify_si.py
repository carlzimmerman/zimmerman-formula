#!/usr/bin/env python3
"""ARA3 family A -- independent SI re-checks (mpmath, closed forms; a different route from the lane scripts).
The DR4 fit carried no registered label. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, os
import mpmath as mp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
G, MSUN, AU = mp.mpf("6.67430e-11"), mp.mpf("1.98892e30"), mp.mpf("1.495978707e11")
GM = G * MSUN
A0 = {"canonical": mp.mpf("9.36e-11"), "alt": mp.mpf("1.13e-10")}
GE = mp.mpf("1.778e-10")
nu = lambda y: 1 / (1 - mp.e ** (-mp.sqrt(y)))
out, ok = {}, True
for f, a0 in A0.items():
    yE = mp.findroot(lambda y: y * nu(y) - GE / a0, 1.0)        # closure inversion by root finding (lane: table)
    asym = mp.sqrt(nu(yE))                                        # deep-EFE isotropic velocity boost
    rM = mp.sqrt(GM / a0) / AU
    # A-i / A-iii planetary monopole (ell -> infinity): (nu(sqrt(y^2 + yE^2)) - 1) g_N at Mars and Saturn, log10 in SI
    tails = {}
    for name, r in (("Mars", mp.mpf("1.5237")), ("Saturn", mp.mpf("9.5826"))):
        gN = GM / (r * AU) ** 2
        y = gN / a0
        sA = mp.sqrt(mp.sqrt(y ** 2 + yE ** 2))
        dg = mp.e ** (-sA) / (1 - mp.e ** (-sA)) * gN   # nu - 1 without cancellation
        tails[name] = float(mp.log10(dg))
    out[f] = dict(y_eN=float(yE), asymptote=float(asym), r_M_AU=float(rM), log10_tail=tails)
    print(f"{f}: y_eN = {float(yE):.5f}; isotropic deep boost sqrt(nu(y_eN)) = {float(asym):.4f} "
          f"(Amendment 9 registered 1.2139 / 1.2592); r_M = {float(rM):.0f} AU; "
          f"A-i tail log10 dg = {tails['Mars']:.0f} (Mars), {tails['Saturn']:.0f} (Saturn) m/s^2")
ok &= abs(out["canonical"]["asymptote"] - 1.2139) < 5e-4 and abs(out["alt"]["asymptote"] - 1.2592) < 5e-3
# distances of the battery centres to the band and to tonight's fit, recomputed from the lane's json
wb = json.load(open(os.path.join(HERE, "ara3a_wb.json")))
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
FIT = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
for f in BAND:
    for key in ("iQ_totalmass", "iQ_corrected", "iA_totalmass", "iA_corrected", "iP1_totalmass", "iP1_corrected"):
        vals = [r[key][0] for r in wb["seeds"][f]]
        c = sum(vals) / len(vals)
        d = (c - FIT[f][0]) / FIT[f][1]
        lane = wb["summary"][f][key]
        same = abs(c - lane["centre"]) < 1e-9 and abs(d - lane["dist_fit_sigma"]) < 1e-9
        ok &= same and c > BAND[f][1]
        print(f"  {f} {key}: centre {c:.4f} > band top {BAND[f][1]} by {c - BAND[f][1]:+.4f}; "
              f"(centre - fit)/sigma_fit {d:+.2f}  [{'matches lane' if same else 'MISMATCH'}]")
out["all_ok"] = bool(ok)
json.dump(out, open(os.path.join(HERE, "ara3a_verify_si.json"), "w"), indent=1)
print("RESULT:", "every re-check agrees" if ok else "A RE-CHECK DISAGREES")
