#!/usr/bin/env python3
"""RAW13c step C: LSC1's KiDS driver (its text, read only) with the new raw-gas factors. python3 raw13c_kids.py TAG GAS STARS SET -> tmp/grade/TAG.json     GAS from tmp/gas.json or MIC1's names; STARS S0 (0.034) or S1 (measured); SET ONE (shear as in the record) or LEG_bin (the KiDS team's calibration)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys
_MY = os.path.dirname(os.path.abspath(__file__)); _RR = os.path.dirname(os.path.dirname(_MY)); _LS = os.path.join(_RR, "closure_2026_12_21", "LSC1_one_lensing_scale"); _q = open(os.path.join(_LS, "lsc1_kids.py")).read(); _q = _q[:_q.rindex('if __name__ == "__main__":')]
def _w(a, b):
    global _q
    assert _q.count(a) == 1, a; _q = _q.replace(a, b)
_w('os.path.join(_H, "tmp", "set_" + j["set"], os.path.basename(k))', f'os.path.join({_LS!r}, "tmp", "set_" + j["set"], os.path.basename(k))'); _w('CD = os.path.join(_H, "cache")', 'CD = os.path.join(_H, "tmp", "grade")')
exec(compile(_q, "lsc1_kids_ro", "exec"))                       # with --worker this runs the record's worker and exits
if __name__ == "__main__":
    f = os.path.join(_MY, "tmp", "gas_run.json")
    if os.path.exists(f): I.GAS.update({k: (v[0], v[1]) for k, v in json.load(open(f)).items()})
    t, g, s, d = sys.argv[1:5]; j = dict(tag=t, gas=g, set=d, lam=[1.0] * 13); j.update(stars="S0") if s == "S0" else None; O = go(j); print(t, g, s, d, {ft: [round(O["cells"][ft][h]["G-OUT-M3"]["Z"], 3) for h in ("h0672", "h0686")] for ft in ("canonical", "alt")}, flush=True)
