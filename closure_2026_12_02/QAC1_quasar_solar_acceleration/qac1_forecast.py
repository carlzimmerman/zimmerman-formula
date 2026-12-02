"""QAC1 forecast separation (amendment A1), before any DR4 or DR3 quasar data is read: |pred_B - pred_LCDM| / (expected
DR4 error) for each component, at matched baryon scale s and over LCDM's four masses. Reads only frozen record code.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way"))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_24", "MWB1_milky_way_dr4_scorer"))
import lfl1_score as L
MW = L.MW
KPC = 3.0856775814913673e19; R0 = 8.122; C = 299792458.0; YR = 365.25 * 86400; UAS = 180 / np.pi * 3600e6
S = MW.Sealed(MW.load_sealed()); H = L.Halo(S)
g = lambda V: (V * 1e3) ** 2 / (R0 * KPC)
# expected DR4 error: Klioner+21 EDR3 total 0.35 uas/yr on 34 months; proper-motion errors scale as T^-1.5; DR4 = 66 months
sA = 0.35 * (34 / 66) ** 1.5; s_stat = sA / UAS / YR * C
s_floor = 0.04 * 2.2e-10
s_tot = float(np.hypot(s_stat, s_floor))
print(f"expected DR4 sigma(g_R): stat {s_stat*1e10:.3f}e-10 ({sA:.3f} uas/yr), frozen 4 % floor {s_floor*1e10:.3f}e-10, total {s_tot*1e10:.3f}e-10")
out = {"sigma_stat_expected": s_stat, "sigma_total_expected": s_tot, "rows": {}}
# per s variant: form B RM-v V_c(R0) (CFG553 at_s) and LCDM halo V_c(R0) per mass; baryonic g_N from LFL1's baryon profile
for foot in ("canonical", "alt"):
    VB = np.array(S.d["bands"][foot]["RMv"]["P2_Vc_R0"]["at_s"])
    rows = []
    for k, var in enumerate(MW.VAR):
        Mb = L.baryon_profile(S.d, var)(R0); gN = L.G * Mb / R0  # (km/s)^2 / kpc units as LFL1's G
        VL = [float(np.interp(R0, H.Rc, H.tab[i][k])) for i in H.tab]
        gB = g(VB[k]); gL = [g(v) for v in VL]
        d = [abs(gB - x) / s_tot for x in gL]; d0 = [abs(gB - x) / s_stat for x in gL]
        rows.append(dict(s=S.d["settings"]["s_labels"][k], VB=VB[k], VL=VL, gB=gB, gL=gL, sep=d, sep_stat_only=d0,
                         ratio_B=VB[k] ** 2 / gN, ratio_L=[v ** 2 / gN for v in VL]))
        print(f"[{foot}] s {rows[-1]['s']:5s}: V_B {VB[k]:6.1f}, V_L {' '.join(f'{v:6.1f}' for v in VL)} km/s; g/g_N B {rows[-1]['ratio_B']:.3f}, "
              f"L {' '.join(f'{x:.3f}' for x in rows[-1]['ratio_L'])}; |dg|/sigma {' '.join(f'{x:.2f}' for x in d)} (stat only {' '.join(f'{x:.2f}' for x in d0)})")
    out["rows"][foot] = rows
    allsep = [x for r in rows for x in r["sep"]]
    print(f"[{foot}] matched-s separation over s and the four masses: min {min(allsep):.2f}, max {max(allsep):.2f} sigma; band gap 0 (bands overlap)")
json.dump(out, open(os.path.join(HERE, "qac1_forecast.json"), "w"), indent=1, default=float)
