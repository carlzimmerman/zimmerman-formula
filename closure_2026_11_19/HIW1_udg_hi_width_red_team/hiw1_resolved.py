#!/usr/bin/env python3
"""HIW1 resolved-curve check (reported, not in the word): route M's width-based V at the papers' own HI inclinations
against the published resolved circular speeds of gas-rich UDGs with a Leisman+2017 W50.
Literature values (transcribed; arXiv sources in _external_data/hiw1/):
  Mancera Pina+2019 (arXiv 1909.01363, Table 1): i (HI moment-0 fit, +-5 deg), V_circ (mean of rings).
  Mancera Pina+2024 via UD1: AGC 114905 i 31, outer V_c 26.9.   Shi+2021 (arXiv 2101.01282): AGC 242019 i ~72, V_c(8.75 kpc) 40.9.
Then: the form B residual those resolved speeds give with UDP1's HUD prediction code (point mass at 3 r_h)."""
import math, sys, os
import numpy as np
sys.argv = [sys.argv[0]]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import hiw1 as H

LIT = [("AGC 114905", 33, 19.0, "MP2019"), ("AGC 122966", 34, 37.0, "MP2019"), ("AGC 219533", 42, 37.0, "MP2019"),
       ("AGC 248945", 66, 27.0, "MP2019"), ("AGC 334315", 52, 26.0, "MP2019"), ("AGC 749290", 39, 26.0, "MP2019"),
       ("AGC 114905", 31, 26.9, "MP2024 (UD1)"), ("AGC 242019", 72, 40.9, "Shi+2021")]
W = {h["name"]: h for h in H.HUD}
for nm in H.FRL: W.setdefault(nm, dict(H.FRL[nm], name=nm))
LEIS = {}
for r in H.vtab(os.path.join(H.DATA, "alfalfa_huds_leisman2017.tsv")):
    if r["AGC"].isdigit(): LEIS["AGC " + r["AGC"]] = r
print("name        src           i   W50  W50/2sini  routeM(s8)  routeM(s4)  V_res  ratio(s8)  ratio(s4)  Delta_B(res) Delta_B(W, i60)")
rat8, rat4 = [], []
for nm, i, Vr, src in LIT:
    if nm not in LEIS: print(f"{nm}: not in Leisman"); continue
    w = float(LEIS[nm]["W50"]); si = math.sin(math.radians(i))
    v8 = H.solve_vf_fixed(w, si, 8.0, 0.5, True); v4 = H.solve_vf_fixed(w, si, 4.0, 0.5, True)
    rat8.append(v8 / Vr); rat4.append(v4 / Vr)
    # residual with the HUD prediction code (UDP1 point mass at 3 r_h), Leisman masses
    lhi, rh, Mg, Ag = (float(LEIS[nm][k]) for k in ("logMHI", "rh", "gMAG", "Ag"))
    h = dict(MHI=10 ** lhi, Lr=10 ** (-0.4 * (Mg - Ag - H.GR_DEF - H.MSUN_R)), rh=rh)
    g, R, _ = H.hud_pred(h, "B", "canonical", H.CENTRAL)
    dres = math.log10((Vr * 1e3) ** 2 / R / g); dw = math.log10((w / (2 * 0.866) * 1e3) ** 2 / R / g)
    print(f"{nm:11s} {src:13s} {i:3d} {w:5.0f} {w / 2 / si:9.1f} {v8:10.1f} {v4:11.1f} {Vr:6.1f} {v8 / Vr:9.2f} {v4 / Vr:10.2f} {dres:+12.3f} {dw:+12.3f}")
print(f"median width/resolved ratio: sigma 8 {np.median(rat8):.2f}, sigma 4 {np.median(rat4):.2f} (n {len(rat8)})")
