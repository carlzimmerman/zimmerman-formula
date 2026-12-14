"""X-COP radial-profile rows for the action monkeys (same files and r_ta rule as MMR1's X-COP rows, f97f4708a3).
Per cluster, 10 log-spaced radii in [0.1, 1.0] R500. R = M_hydro / (nu(y) M_b), M_b = M_gas + M_star (measured).
Adds s = log10(M_gas/M_star)(<r), a composition variable that never uses the hydrostatic mass."""
import json, math, os
import numpy as np
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, '..', '..', '..'))
G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; LN10 = math.log(10.0); C = 299792458.0
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
nu = lambda y: 0.5 + math.sqrt(0.25 + 1 / y)
LT = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LFO, LVA, LMG, LZG = list(LT["foots"]), list(LT["variants"]), LT["LMG"], LT["ZG"]
def r_ta_mpc(f, Mb, z):                                   # MMR1 mmr1_main.py lines 40-52, verbatim rule
    zi = int(np.argmin(np.abs(LZG - z))); y = np.log10(LT["xta"][LFO.index(f), LVA.index("c"), :, zi]); b, a = np.polyfit(LMG, y, 1)
    return 10 ** (a + b * math.log10(Mb)) * math.sqrt(G * Mb * MSUN / A0[f]) / MPC
XD = os.path.join(REPO, "real_research", "data", "xcop"); XJ = json.load(open(os.path.join(XD, "xcop_r500_ettori2019.json")))
out = {}
for f in A0:
    rows = []
    for n, v in sorted(XJ.items()):
        ph, pg, ps = (os.path.join(XD, n, f"{n}_{s}.fits") for s in ("hydro_mass", "fgas_profile", "mstar"))
        if not all(os.path.exists(p) for p in (ph, pg, ps)): continue
        r5 = v["R500"] * 1e3
        h = fits.open(ph)[1].data
        with fits.open(pg) as hh: g = hh[1].data; rg = hh[1].header["R500"]
        with fits.open(ps) as hs: s = hs[1].data; rs = hs[1].header["R500"]
        Mb5 = float(np.interp(r5, g["RADIUS"] * rg, g["MGAS"])) + float(np.interp(r5 / rs, s["RADIUS"], s["MSTAR"]))
        rta = r_ta_mpc(f, Mb5, v["z"])
        for x in np.logspace(-1, 0, 10):
            r = x * r5; M = float(np.interp(r, h["RADIUS"], h["M_FORW"])); eM = float(np.interp(r, h["RADIUS"], h["EM_FORW"]))
            Mg = float(np.interp(r, g["RADIUS"] * rg, g["MGAS"])); Ms = float(np.interp(r / rs, s["RADIUS"], s["MSTAR"])); Mb = Mg + Ms
            rm = r * KPC; y = G * Mb * MSUN / rm ** 2 / A0[f]; Vb = math.sqrt(G * Mb * MSUN / rm)
            rows.append(dict(set="XCOP-P", group=n, name=f"{n}@{x:.3f}", R=M / (nu(y) * Mb), sig=eM / M / LN10, yN=y,
                             q=(rta * MPC / rm) ** 3, depth=-2 * math.log10(Vb / C), comp=math.log10(Mg / Ms), x500=x, z=v["z"]))
    out[f] = rows
json.dump(dict(_source="real_research/data/xcop profiles (hydro_mass M_FORW, fgas_profile MGAS, mstar MSTAR); r_ta rule of MMR1", **out),
          open(os.path.join(H, "data_xcop_profiles.json"), "w"), indent=0)
for f in A0:
    lr = np.log10([r["R"] for r in out[f]]); c = [r["comp"] for r in out[f]]
    at1 = np.log10([r["R"] for r in out[f] if abs(r["x500"] - 1) < 1e-9])
    print(f, len(out[f]), "rows; mean log R", round(float(lr.mean()), 3), "at R500", round(float(at1.mean()), 3),
          "| log R range", round(float(lr.min()), 2), round(float(lr.max()), 2), "| comp range", round(min(c), 2), round(max(c), 2),
          "| log q range", round(float(np.log10(min(r['q'] for r in out[f]))), 2), round(float(np.log10(max(r['q'] for r in out[f]))), 2))
