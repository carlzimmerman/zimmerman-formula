#!/usr/bin/env python3
"""CSW: KiDS-Legacy keys and X-COP with the switch at f v*(z) (csw_rule.py, side "auto"), through CFF1's per-cluster driver, read only.
    CSW_TMP=<scratch> python3 -B csw_kids.py <f>      f = 0 is the unchanged cluster rule (control)   -> kids/f<f>.json
Adopts nothing. kappa = 1/2 FITTED; footings never pooled."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); SRC = os.path.join(UP, "CFF1_any_baryon_function", "cff1_kids.py"); T = open(SRC).read(); T = T[:T.rindex('if __name__ == "__main__":')]
os.makedirs(os.path.join(HERE, "kids"), exist_ok=True); arg = sys.argv[1] if len(sys.argv) > 1 else "0"
G = {"__file__": SRC, "__name__": "cff1_kids_ro"}
_a, _b = "_p(\"REPO = ", "exec(compile(_t, \"grade_ro\", \"exec\"))"; assert T.count(_b) == 1
T = T.replace(_b, "_t = _t.replace('TMPD = os.path.join(HERE, \"tmp\")', 'TMPD = os.environ[\"CSW_TMP\"]')\n" + _b, 1)
T = T.replace('CD = os.path.join(_H, "cache"); os.makedirs(CD, exist_ok=True)', "CD = None"); exec(compile(T, "cff1_kids_ro", "exec"), G)
RULE = open(os.path.join(HERE, "csw_rule.py")).read(); SURF = os.path.join(HERE, "csw_surf.json"); assert G["TMPD"] == os.environ["CSW_TMP"]
VCS = dict(CL=dict(canonical=208.06, alt=223.29), CC=dict(canonical=353.16, alt=371.67), CH=dict(canonical=617.16, alt=656.11))   # cooling ceilings (CCF1); "twin": every system on rule 6 with a0 x 10
VC = VCS.get(arg); SIDE = "twin" if arg == "twin" else "auto"; FV = 100.0 if arg == "twin" or VC else float(arg)
def xfile(fac, f):
    base = G["xfile"](fac, [1.0] * 13, False); i = base.index("sub('def grade_clusters("); code = f"import json as _jc\nCSW = dict(side={SIDE!r}, f={FV!r}, vc={VC!r}, surf=_jc.load(open({SURF!r})))\n" + RULE.replace("CSW_LOG = []", "CAG_STAT = []; CSW_LOG = CAG_STAT")
    return base[:i] + "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
I = G["I"]; tag = arg if arg in VCS or arg == "twin" else f"f{FV:.4g}"; lgF, s = I.GAS["G0"]; FSJ = G["FSJ"]
F = {n: 10 ** lgF[t] * (1 + I.fstar(m, M, z, "S1", lgF[t])) / (1 + float(FSJ)) for n, m, M, z, t in zip(G["NAME"], G["MG"], G["M5"], G["ZC"], G["T3I"])}
fac = os.path.join(G["TMPD"], f"factor_{tag}.json"); json.dump(F, open(fac, "w")); os.environ["RAW13_SLOPE"] = repr(float(s)); os.environ["KLC1_REDIRECT"] = json.dumps(G["RED"]); os.environ["KLC1_HITS"] = os.path.join(G["TMPD"], f"hits_{tag}.json")
R = G["run"](FSJ, "fs", xfile(fac, arg), G["SH"]); st = [{k: v for k, v in q.items() if k != "g"} for q in R.get("shp20", [])]
O = dict(f=FV, arg=arg, cells={ft: G["cellsf"](R, ft) for ft in G["FEET2"]}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms", "by_x")} for ft in G["FEET2"]}, stat=st)
json.dump(O, open(os.path.join(HERE, "kids", f"{tag}.json"), "w"), default=float); print(tag, {ft: (round(O["cells"][ft]["h0672"]["G-OUT-M3"]["Z"], 4), O["xcop"][ft]["mean"], sum(q.get("ratio", 9) <= FV for q in st if q["foot"] == ft and not q["xc"]), len([1 for q in st if q["foot"] == ft and not q["xc"]])) for ft in G["FEET2"]})
