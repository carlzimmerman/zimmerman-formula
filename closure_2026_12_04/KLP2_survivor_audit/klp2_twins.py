#!/usr/bin/env python3
"""KLP2 stage 5 twins (FROZEN_CRITERIA section 5), run after calibration and before the audit.
- Question B controls (B canonical B1, B canonical B2) must FAIL G10a.
- nu_RAR (tabulated on KLP1's grid, lane classes) must FAIL G1 (engine read) and G6 (9 of 9; from the calibration run).
- Newton (nu = 1 at every node, lane classes) must PASS G1, G3, G6 and FAIL G10a.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp2_twins.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import klp2_common as K  # noqa: E402
import klp2_g10a as GA  # noqa: E402
import klp2_g6 as G6  # noqa: E402
import klp2_margin as M  # noqa: E402

OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def main():
    cal = json.load(open(os.path.join(K.HERE, "klp2_calibration.json")))
    res = {}
    P(f"KLP2 twins. Scope: {K.SCOPE}.")
    for key, (col, foot) in K.CONTROLS.items():
        nm1 = K.nm1_table(K.column(col))
        s = GA.g10a(lambda y: 1.0 + nm1(y), foot)
        res[key] = dict(G10a=s, bites=s["word"] == "FAILS")
        P(f"  control {key} [{foot}]: G10a rms {s['all']['rms']:.4f} (line {s['line']['rms']:.4f}), mean {s['all']['mean']:+.3f}, massive "
          f"{s['massive']['rms']:.4f} @ U {s['U_median']:.2f} -> {s['word']} ({'bites' if res[key]['bites'] else 'DOES NOT BITE'})")
    for foot in ("canonical", "alt"):
        e = M.engine_read(f"nu_RAR tabulated [{foot}]", K.rar_nodes(), foot)
        g6 = cal["g6"][f"armA_tab_{foot}"]
        b = (not e["G1_pass"]) and g6["word"] == "FAILS"
        res[f"nu_RAR_{foot}"] = dict(Q2_band=e["Q2_band"], G1_pass=e["G1_pass"], G6=g6["word"], bites=b)
        P(f"  nu_RAR [{foot}]: G1 |Q2| band {e['Q2_band']:.3f} x Park -> {'PASSES' if e['G1_pass'] else 'FAILS'}; G6 {g6['word']} "
          f"(calibration run, {g6['range'][0]:.2f}-{g6['range'][1]:.2f}) -> {'bites' if b else 'DOES NOT BITE'}")
        z = K.newton_nodes()
        e = M.engine_read(f"Newton [{foot}]", z, foot)
        Kn = G6.TabKernel(z, "Newton (nu = 1), lane class")
        g = G6.grade(Kn, foot, variants=False)
        nm1 = K.nm1_table(z)
        s = GA.g10a(lambda y: 1.0 + nm1(y), foot)
        b = e["G1_pass"] and e["G3_pass"] and g["word"] == "PASSES" and s["word"] == "FAILS"
        res[f"Newton_{foot}"] = dict(Q2_band=e["Q2_band"], G1_pass=e["G1_pass"], G3=e["G3"], G3_pass=e["G3_pass"], G6=g["word"],
                                     G6_range=g["dchi2_range"], G10a=s["word"], G10a_rms=s["all"]["rms"], bites=b)
        P(f"  Newton [{foot}]: G1 |Q2| {e['Q2_band']:.2e} -> {'PASSES' if e['G1_pass'] else 'FAILS'}; G3 -> {'PASSES' if e['G3_pass'] else 'FAILS'}; "
          f"G6 {g['word']} (dchi2_rec {g['dchi2_range'][0]:.2f}-{g['dchi2_range'][1]:.2f}); G10a rms {s['all']['rms']:.4f} -> {s['word']} "
          f"-> {'bites' if b else 'DOES NOT BITE'}")
    res["ALL_BITE"] = bool(all(v["bites"] for v in res.values() if isinstance(v, dict)))
    P(f"  twins: {'ALL BITE' if res['ALL_BITE'] else 'A TWIN DOES NOT BITE'}")
    json.dump(res, open(os.path.join(K.HERE, "klp2_twins.json"), "w"), indent=1, default=float)
    open(os.path.join(K.HERE, "klp2_twins.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
