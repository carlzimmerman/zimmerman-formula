#!/usr/bin/env python3
"""OVL1 row G13a: NWT33's nwt33_g13a.py (harness of LFX1 / HSX3 / NWT7) exec'd read-only with one line changed: the mass beyond the baryons is max(p r^2/G, M_c'), not their sum. All caches and temporary files stay in this folder.
M_c' = the counted cold mass with the theory's own response, h = 5.41 (y / c - 1), y = the pull cold feels. thr = the threshold s of the second equation (law(b - s a0) in the place of law(b)); resp "std" = the published response, h = 5.41 b / c; law=False = the same halos without the law. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
_ME = os.path.dirname(os.path.abspath(__file__)); _CL = os.path.join(_ME, "..", "..", "..", "closure_2026_12_21"); _N33 = os.path.join(_CL, "NWT_new_ways_to_a_theory", "NWT33_wanted_share")
_t = open(os.path.join(_N33, "nwt33_g13a.py")).read()
def _rep(a, b):
    global _t
    assert _t.count(a) == 1, (a, _t.count(a)); _t = _t.replace(a, b)
_rep('CNT = json.load(open(os.path.join(_HERE, "nwt33_count.json")))', f'CNT = json.load(open({os.path.join(_N33, "nwt33_count.json")!r}))')
_H3 = 'H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a"'; _H3n = f'H3 = os.path.join({_CL!r}, "HSX_healthy_screen_model_a"'
_rep('S7 = os.path.join(_HERE, "..", "NWT7_capped_cold", "nwt7_g13a.py"); t = open(S7).read()', f'S7 = {os.path.join(_CL, "NWT_new_ways_to_a_theory", "NWT7_capped_cold", "nwt7_g13a.py")!r}; t = open(S7).read(); assert t.count({_H3!r}) == 1; t = t.replace({_H3!r}, {_H3n!r})')
_rep("    cold = np.maximum.accumulate(np.maximum(_law - Mb_ + add_, 0.0))\n", r'''    _k = GE / np.maximum(_r, 1e-9) ** 2; _s = _LFX1.get("thr", 0.0) * _a0; _m = np.maximum(Mb_ - _s / _k, 0.0) if _s > 0 and _LFX1["law"] else None
    _p = (_law if _m is None else 0.5 * _m + np.sqrt(0.25 * _m * _m + _a0 * _r ** 2 * _m / GE)) - Mb_; _b, _c0 = _k * Mb_, _k * np.maximum(add_, 0.0); _lk = _c0 >= _k * _p; _c1 = _c0 + _s
    _y = _b + _c0 if _LFX1.get("resp", True) == "std" else np.where(_lk, _b + _c0, _c1 * _a0 / np.maximum(_a0 - np.minimum(_c1, 0.999999 * _a0), 1e-30)); _hr = 5.41 * (_y / np.maximum(_c0, 1e-300) - 1); _rf = np.where(_c0 > 0, 0.45 + 0.38 * (np.maximum(_hr, 0) + 1.16) ** 0.53, 1.0) if _LFX1.get("resp", True) else 1.0
    cold = np.maximum.accumulate(np.maximum(_p, add_ * _rf) if _LFX1.get("rule", "max") == "max" else _p + add_ * _rf)
''')
_rep('def run_table(tab, law=True, cut=2.0, coldf=COLDF, name=None, count=None):', 'def run_table(tab, law=True, cut=2.0, coldf=COLDF, name=None, count=None, resp=True, rule="max", thr=0.0):')
_rep('f = os.path.join(CJ, f"g13a_{name or key}_{\'law\' if law else \'newton\'}.json")', 'f = os.path.join(CJ, f"g13a_{name or key}_{\'law\' if law else \'newton\'}_{rule}_{\'std\' if resp == \'std\' else \'resp\' if resp else \'plain\'}_{cut:g}_{thr:.6f}.json")')
_rep('table=p, law=bool(law), log=lg)', 'table=p, law=bool(law), log=lg, resp=resp if resp == "std" else bool(resp), rule=rule, thr=float(thr))')
_t = _t[:_t.index('if __name__ == "__main__":')]; exec(compile(_t, os.path.join(_N33, "nwt33_g13a.py"), "exec"), globals())
if "--worker" in sys.argv: harness(); sys.exit(0)
if __name__ == "__main__":
    one, zero = puff_table(1.0, 1.0), puff_table(0.0, 1.0)
    for nm, tab, kw in (("count_once", one, {}), ("count_once_plain", one, dict(resp=False)), ("law_alone", zero, {}), ("sum_plain", one, dict(resp=False, rule="sum"))):
        if len(sys.argv) > 1 and nm not in sys.argv[1:]: continue
        O = run_table(tab, True, name=nm, **kw); print(nm, {f: [round(z, 3) for z in Zof(O, f)] for f in FEET}, f"{O['sec']:.0f} s", flush=True)
