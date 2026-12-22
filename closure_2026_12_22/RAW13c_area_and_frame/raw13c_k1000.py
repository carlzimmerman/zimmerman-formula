#!/usr/bin/env python3
"""RAW13c step C, the 9 December test's own grade: RAW13b's grader (its text, read only) on KiDS-1000 with the new raw gas. python3 raw13c_k1000.py FS -> tmp/k1000/. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys
_MY = os.path.dirname(os.path.abspath(__file__)); _q = open(os.path.join(os.path.dirname(os.path.dirname(_MY)), "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity", "raw13b_grade.py")).read(); _q = _q[:_q.rindex('if __name__ == "__main__":')]; assert _q.count('CJ = os.path.join(HERE, "cache_grade")') == 1; _q = _q.replace('CJ = os.path.join(HERE, "cache_grade")', 'CJ = os.path.join(HERE, "tmp", "k1000")')
exec(compile(_q, "raw13b_grade_ro", "exec"))                    # with --worker this runs the record's worker and exits
if __name__ == "__main__":
    d, s = json.load(open(os.path.join(_MY, "tmp", "gas_run.json")))["NEW"]; O = job(dict(tag="PRIMARY", F=[10 ** x for x in d], s=s, XF=1.0, fs=sys.argv[1])); print(sys.argv[1], {ft: [round(O["cells"][ft][h]["G-OUT-M3"]["Z"], 3) for h in HH] for ft in FEET2}, flush=True)
