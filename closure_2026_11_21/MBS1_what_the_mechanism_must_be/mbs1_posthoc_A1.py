"""MBS1 POST HOC A1 (after the main and MUTATE numbers): epoch sensitivity of tier T0 and the vacuum-payer background
number for the settled-dust bill. Reported only; sets no word."""
import sys, json, math, importlib.util, os
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "mbs1_screen.json")))
src = open(os.path.join(HERE, "mbs1_screen.py")).read()
ns = {"__file__": os.path.join(HERE, "mbs1_screen.py")}
exec(src.split("out = {")[0], ns)          # constants and closed forms only
D_ta, D_vir, scales, CL = ns["D_ta"], ns["D_vir"], ns["scales"], ns["CL"]
res = {"note": "POST HOC, reported only. Adopts nothing. kappa = 1/2 FITTED; not theory closed.", "rows": []}
for fo, P in d["main"]["per_footing"].items():
    for t in P["cells"]:
        Q, lM = t["Q"], t["logMb"]
        d26 = D_ta(Q, lM, fo, 2.6)
        tstar = brentq(lambda tg: D_ta(Q, lM, fo, tg), 0.05, 13.8)
        Mb, rM, vf = scales(lM, fo)
        res["rows"].append(dict(footing=fo, logMb=lM, z=t["z"], k=t["k"], Q=Q, Dta_2p6=d26, t_star_gyr=tstar,
                                Dvir=t["bill"], frac_of_595=Q / 59.5, dOmega_vac=0.006 * t["bill"] * (vf / CL) ** 2))
for fo in ("canonical", "alt"):
    r = [x for x in res["rows"] if x["footing"] == fo]
    s = dict(Dta_2p6=[min(x["Dta_2p6"] for x in r), max(x["Dta_2p6"] for x in r)],
             t_star=[min(x["t_star_gyr"] for x in r), max(x["t_star_gyr"] for x in r)],
             n_T0_at_2p6=sum(x["Dta_2p6"] <= 0 for x in r),
             dOmega_vac_max=max(x["dOmega_vac"] for x in r))
    s["xi_equiv_max"] = s["dOmega_vac_max"] / 0.26
    res[fo] = s
    print(fo, json.dumps(s))
for x in res["rows"]:
    print("%s lM %5.2f z %.1f k %d Q %6.3f (%.3f of 59.5) Dta(2.6) %+7.3f t* %5.2f Gyr  Dvir %.3f dOm_vac %.2e" % (
        x["footing"], x["logMb"], x["z"], x["k"], x["Q"], x["frac_of_595"], x["Dta_2p6"], x["t_star_gyr"], x["Dvir"], x["dOmega_vac"]))
json.dump(res, open(os.path.join(HERE, "mbs1_posthoc_A1.json"), "w"), indent=1)
print(res["note"])
