#!/usr/bin/env python3
"""LSC1 KiDS jobs: CFF1's driver (same text) reading a calibrated shear set.
    python3 lsc1_kids.py k/n LIST.json      LIST = [{"tag","lam","gas","set","stars"}]      writes cache/ and tmp/ here only
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys
import numpy as np
_H = os.path.dirname(os.path.abspath(__file__)); _R = os.path.dirname(os.path.dirname(_H)); _M = os.path.join(_R, "closure_2026_12_21", "MIC1_measured_inputs_clusters")
_t = open(os.path.join(_R, "deepseek_push", "AGENTS_2026_12_14_CLOSURE", "G13A_LEGACY_RAWGAS", "grade.py")).read(); _t = _t[:_t.rindex('if __name__ == "__main__":')]
def _p(a, b):
    global _t
    assert _t.count(a) == 1, a; _t = _t.replace(a, b)
_p("REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))", f"REPO = {_R!r}")
_p("K = T3.index('if __name__", "_s('t = os.path.join(CE1, f\"CE1_med_fs{fs}_cf_table.json\")', 't = os.path.join(CE1, \"CE1_med_fs0.034_cf_table.json\")')\n_s('_OUT[\"M_outer\"] = {f\"{f_}|{h_}\"', '_OUT[\"shp20\"] = globals().get(\"CAG_STAT\", [])\\\\n_OUT[\"M_outer\"] = {f\"{f_}|{h_}\"')\nK = T3.index('if __name__")
exec(compile(_t, "grade_ro", "exec"))                          # with --worker this runs the record's worker and exits
sys.path.insert(0, _M); import mic1_inputs as I; sys.path.pop(0)
X = np.load(os.path.join(X7D, "x7_measure_percluster.npz"), allow_pickle=True); NAME = [str(x) for x in X["name"]]; MG = np.asarray(X["Mgas500"], float); M5 = np.asarray(X["M500"], float) * 1e13; ZC = np.asarray(X["z"], float); T3I = np.digitize(MG, np.quantile(MG, [1 / 3, 2 / 3]))
FSX = json.load(open(os.path.join(_R, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_stars.json")))["xcop"]["med"]["fs_primary"][0]; FSJ = f"{FSX:.4f}"
NODES = [round(12.2 + 0.2 * k, 1) for k in range(13)]; RULE = open(os.path.join(_R, "closure_2026_12_21", "CFF1_any_baryon_function", "cff1_rule.py")).read()
def xfile(fac, lam, log, layout=1):
    gas = f"""_x = '_g = \\'Mg500 = cl["Mgas500"]*qd**2.5;\\'\\nassert codeX.count(_g) == 1; codeX = codeX.replace(_g, \\'Mg500 = cl["Mgas500"]*qd**2.5*LM1F[cl["name"]];\\'); assert codeX.count("PREP = {{}}\\\\n") >= 1; codeX = codeX.replace("PREP = {{}}\\\\n", "PREP = {{}}\\\\nimport json as _jj; LM1F = _jj.load(open(%r))\\\\n", 1)\\n' % {fac!r}
sub('NX = {{"__file__": X30SRC,', _x + 'NX = {{"__file__": X30SRC,')
"""
    code = f"CFF = {dict(nodes=NODES, lam=list(map(float, lam)), log=bool(log), layout=layout)!r}\n" + RULE
    return gas + "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
CD = os.path.join(_H, "cache"); os.makedirs(CD, exist_ok=True)
def go(j):
    f = os.path.join(CD, j["tag"] + ".json")
    if os.path.exists(f): return json.load(open(f))
    lgF, s = I.GAS[j.get("gas", "G0")]; S0 = j.get("stars") == "S0"; fsj = "0.034" if S0 else FSJ      # S0: the gate card's own flat star share
    F = {n: 10 ** lgF[t] * (1 if S0 else (1 + I.fstar(m, M, z, "S1", lgF[t])) / (1 + float(FSJ))) for n, m, M, z, t in zip(NAME, MG, M5, ZC, T3I)}
    fac = os.path.join(TMPD, f"factor_{j['tag']}.json"); json.dump(F, open(fac, "w")); os.environ["RAW13_SLOPE"] = repr(float(s)); os.environ["KLC1_REDIRECT"] = json.dumps({k: os.path.join(_H, "tmp", "set_" + j["set"], os.path.basename(k)) for k in RED}); os.environ["KLC1_HITS"] = os.path.join(TMPD, f"hits_{j['tag']}.json")
    R = run(fsj, "fs", xfile(fac, j["lam"], j.get("log"), j.get("layout", 1)), SH); st = R.get("shp20", [])
    O = dict(job=j, fs=fsj, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms", "by_x")} for ft in FEET2}, groups={ft: R["grader"][ft]["groups"]["Z"] for ft in FEET2}, stat=st)
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    k, n = map(int, sys.argv[1].split("/"))
    for j in json.load(open(sys.argv[2]))[k::n]:
        t0 = time.time(); O = go(j); c = O["cells"]["canonical"]; print(f"{j['tag']:14s} M3 {c['h0672']['G-OUT-M3']['Z']:+.3f}/{c['h0686']['G-OUT-M3']['Z']:+.3f} X-COP {O['xcop']['canonical']['mean']:+.4f} groups {O['groups']['canonical']:+.2f} [{time.time() - t0:.0f} s]", flush=True)
