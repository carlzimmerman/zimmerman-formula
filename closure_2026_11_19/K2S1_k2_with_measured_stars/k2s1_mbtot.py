#!/usr/bin/env python3
"""K2S1 definition check (model-internal, no data comparison): how the record's chain, and therefore K2 (NOT ADOPTED), obtains M_b,tot.
Uses CAG3's library (ESH1 definitions, read only). Writes k2s1_mbtot.out / .json.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); C3 = os.path.join(os.path.dirname(HERE), "CAG3_form_b_cluster_amplitude_diagnosis")
sys.path.insert(0, C3); sys.dont_write_bytecode = True
import numpy as np
import cag3_lib as L
NS = L.NS; MSUN = L.MSUN; MPC = L.MPC; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def mbt(mg, R500, z, fs):
    NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](mg, R500, z, mg * MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z)
    return Mbt / MSUN, rta / MPC
rows = []
for c in L.E["A63"]:
    if c["MGAS500"] <= 0: continue
    z = c["cat_z"]; q = L.F.qd(z, 0.672); mg = c["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5; R5 = c["R500_kpc"] / 1e3 * q
    a, ra = mbt(mg, R5, z, 0.034); b, _ = mbt(mg * 1.1, R5, z, 0.034); s, _ = mbt(mg, R5, z, 0.323)
    rows.append(dict(name=c["name"], Mg500=mg, M500cat=c["M500cat"] * 1e13, Mbt=a, Mbt_over_Mg500=a / mg, rta_over_R500=ra / R5,
                     dlnMbt_dlnMg=math.log(b / a) / math.log(1.1), Mbt_fs0323_over_fs0034=s / a))
med = lambda k: float(np.median([r[k] for r in rows]))
P("K2S1 M_b,tot definition check on ESH1's 62 clusters (canonical, h 0.672, f* 0.034; the cluster path takes no a0)")
P("  record chain: M_b,tot = (1 + f*) x M_gas,ext(< r_ta); M_gas,ext = beta model (r_c 0.15 R500, beta 2/3) normalised to the measured")
P("  M_gas500 at R500, density slope -2.777 beyond R500 out to r_ta; r_ta = r_ta_com(M_b,tot) / (1 + z), solved self-consistently.")
for k in ("Mbt_over_Mg500", "rta_over_R500", "dlnMbt_dlnMg", "Mbt_fs0323_over_fs0034"):
    P(f"  median {k}: {med(k):.4f} (16-84 {np.percentile([r[k] for r in rows], 16):.4f}-{np.percentile([r[k] for r in rows], 84):.4f})")
P(f"  median M_b,tot / M500cat: {float(np.median([r['Mbt'] / r['M500cat'] for r in rows])):.4f}")
json.dump(dict(rows=rows), open(os.path.join(HERE, "k2s1_mbtot.json"), "w"), indent=1)
open(os.path.join(HERE, "k2s1_mbtot.out"), "w").write("\n".join(LOG) + "\n")
