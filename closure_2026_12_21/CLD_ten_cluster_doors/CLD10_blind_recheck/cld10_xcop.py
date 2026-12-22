#!/usr/bin/env python3
"""CLD10: X-COP's hydrostatic mass over form B at six radii, 12 clusters, record's frame (no h scaling) and h 0.672.   python3 -I -B cld10_xcop.py -> xcop.json, xcop.out"""
import os, sys, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np, cld10_model as M
from astropy.io import fits; NS = M.NS; F = M.F; D = os.path.join(M.REPO, "real_research", "data", "xcop"); X = json.load(open(os.path.join(M.NOV, "SBC1_cluster_stellar_budget", "sbc1_stars.json")))["xcop"]["per"]; XS = np.array([.1, .2, .3, .5, .7, 1.0]); OUT = []; RES = {}
li = lambda r, y, t: float(np.exp(np.interp(math.log(t), np.log(r), np.log(y)))); M.gas_mode("M1"); V = {"record's frame": [], "h 0.672": [], "h 0.686": []}; INFO = json.load(open(os.path.join(M.NOV, "GLC3_where_the_gas_went", "cache_jobs", "R2M1_0.10.json")))["xcop_info"]["canonical"]; IN7 = np.array([n in INFO for n in X])
for n, c in X.items():
    p = os.path.join(D, n, n); h = fits.open(p + "_hydro_mass.fits")[1]; g = fits.open(p + "_fgas_profile.fits")[1]; r5 = float(h.header["R500"]) / 1e3; z = float(h.header["REDSHIFT"]); rr = XS * r5
    mh = np.array([li(h.data["RADIUS"] / 1e3, h.data["M_NFW"], r) for r in rr]); mg = li(g.data["RADIUS"] * float(g.header["R500"]) / 1e3, g.data["MGAS"], r5); fs = c["fs_primary"]
    for t, q in (("record's frame", 1.0), ("h 0.672", F.qd(z, .672)), ("h 0.686", F.qd(z, .686))):
        NS["FSTAR_INJ"] = fs; m = mg * q ** 2.5; Mb, Mbt = NS["_gc2_ext"](m, r5 * q, z, m * M.MSUN * (1 + fs) * 3.0); f = F.NZ["zn1_fn"]("canonical", "A_c2b_refit", dict(Mb=Mb, rta=NS["r_ta_com"](Mbt) / (1 + z), Mfair=NS["NAT_RRAT"] * Mbt, R500=r5 * q), z)
        V[t].append(np.log10(mh / (np.interp(rr * q * 3.0857e22, M.RM, Mb + f(M.RM)) / M.MSUN / q)))
def P(s): print(s, flush=True); OUT.append(s)
P(f"log10(hydrostatic mass / form B), {len(X)} clusters, mean +- scatter / sqrt(n), at r / R500 = " + " ".join(f"{x:g}" for x in XS) + "; stored row: mean over 0.1 to 0.7 = -0.015, rms 0.075")
P(f"clusters behind the stored row: {len(INFO)} ({', '.join(sorted(INFO))}); matched here {int(IN7.sum())}")
for t, v in V.items():
    for l, k in (("all 12", np.ones(len(X), bool)), ("those of the stored row", IN7)):
        u = np.array(v)[k]; e = u.std(0, ddof=1) / len(u) ** .5; RES[t + "|" + l] = dict(mean=u.mean(0).tolist(), err=e.tolist(), to07=float(u[:, :5].mean())); P(f"   {t:15s} {l:24s} " + " ".join(f"{a:+.3f}+-{b:.3f}" for a, b in zip(u.mean(0), e)) + f" | mean 0.1 to 0.7 {u[:, :5].mean():+.3f}, rms {np.sqrt((u[:, :5] ** 2).mean()):.3f}")
json.dump(RES, open(os.path.join(HERE, "xcop.json"), "w"), indent=1); open(os.path.join(HERE, "xcop.out"), "w").write("\n".join(OUT) + "\n")
