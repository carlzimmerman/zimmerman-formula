#!/usr/bin/env python3
"""MIC1 KiDS grades (FROZEN_CRITERIA.md, commit b832a2fdfc): the adopted G13a driver (G13A_LEGACY_RAWGAS/grade.py, exec'd read only) with one
gas x stars factor PER CLUSTER, by name, in place of one per tercile. Writes only cache_grade/ and tmp/ in this folder.
    python3 mic1_kids.py k/n        jobs k, k+n, ... of the list below        kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, os, sys
import numpy as np
_H = os.path.dirname(os.path.abspath(__file__)); _R = os.path.dirname(os.path.dirname(_H))
_G = os.path.join(_R, "deepseek_push", "AGENTS_2026_12_14_CLOSURE", "G13A_LEGACY_RAWGAS", "grade.py"); _t = open(_G).read(); _t = _t[:_t.rindex('if __name__ == "__main__":')]
_a = "REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))"; assert _t.count(_a) == 1; _t = _t.replace(_a, f"REPO = {_R!r}")
exec(compile(_t, "grade_ro", "exec"))                          # with --worker this runs the record's worker and exits
sys.path.insert(0, _H); import mic1_inputs as I; sys.path.pop(0)
X = np.load(os.path.join(X7D, "x7_measure_percluster.npz"), allow_pickle=True); XL = np.load(os.path.join(SET, "x7_measure_percluster.npz"), allow_pickle=True)
NAME = [str(x) for x in X["name"]]; MG = np.asarray(X["Mgas500"], float); M5 = np.asarray(X["M500"], float) * 1e13; ZC = np.asarray(X["z"], float); T3 = np.digitize(MG, np.quantile(MG, [1 / 3, 2 / 3]))
assert NAME == [str(x) for x in XL["name"]] and np.array_equal(MG, np.asarray(XL["Mgas500"], float))
def gasname(fac):
    return f"""_x = '_g = \\'Mg500 = cl["Mgas500"]*qd**2.5;\\'\\nassert codeX.count(_g) == 1; codeX = codeX.replace(_g, \\'Mg500 = cl["Mgas500"]*qd**2.5*LM1F[cl["name"]];\\'); assert codeX.count("PREP = {{}}\\\\n") >= 1; codeX = codeX.replace("PREP = {{}}\\\\n", "PREP = {{}}\\\\nimport json as _jj; LM1F = _jj.load(open(%r))\\\\n", 1)\\n' % {fac!r}
sub('NX = {{"__file__": X30SRC,', _x + 'NX = {{"__file__": X30SRC,')
"""
def factor(star, gas, uniform=None):
    lgF, s = I.GAS[gas]; F, fs = {}, []
    for n, m, M, z, t in zip(NAME, MG, M5, ZC, T3):
        f = uniform if uniform is not None else I.fstar(m, M, z, star, lgF[t]); fs.append(f); F[n] = 10 ** lgF[t] * (1 + f) / (1 + I.FS0)
    return F, s, np.array(fs)
JOBS = [(t, *v) for t, v in I.CELLS.items()] + [("KA3_k1000_uniform", None, "G0", dict(k1000=True, uniform=0.323)), ("MAIN_k1000", "S1", "Gcal", dict(k1000=True)), ("S1_G0_k1000", "S1", "G0", dict(k1000=True))]
def go(tag, star, gas, x):
    f = os.path.join(CJ, f"{tag}.json")
    if os.path.exists(f): return json.load(open(f))
    F, s, fs = factor(star, gas, x.get("uniform")); fac = os.path.join(TMPD, f"factor_{tag}.json"); json.dump(F, open(fac, "w"))
    os.environ["RAW13_SLOPE"] = repr(float(s)); os.environ["KLC1_REDIRECT"] = "{}" if x.get("k1000") else json.dumps(RED); hits = os.path.join(TMPD, f"hits_{tag}.json"); os.environ["KLC1_HITS"] = hits
    R = run("0.034", "fs", gasname(fac), SH); H = json.load(open(hits)) if os.path.exists(hits) else {}
    O = dict(tag=tag, star=star, gas=gas, x=x, redirect_hits={os.path.relpath(k, REPO): v for k, v in H.items()}, fs_median=float(np.median(fs)), fs_terc=[float(np.median(fs[T3 == t])) for t in range(3)],
             cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    k, n = map(int, sys.argv[1].split("/"))
    for tag, star, gas, x in JOBS[k::n]:
        t0 = time.time(); O = go(tag, star, gas, x); c = O["cells"]["canonical"]
        print(f"{tag:18s} f* {O['fs_median']:.3f} ({'/'.join(f'{v:.3f}' for v in O['fs_terc'])}) M3 {c['h0672']['G-OUT-M3']['Z']:+.2f}/{c['h0686']['G-OUT-M3']['Z']:+.2f} over 2: {sorted({q for h in HH for q, v in c[h].items() if abs(v['Z']) > 2})} [{time.time() - t0:.0f} s] {O['redirect_hits']}", flush=True)
