#!/usr/bin/env python3
"""MWS1 departure D1 (POST-RESULT, information only): MWR1 re-run with its ln a0 grid widened from 4e-11..3e-10 to
4e-11..1.2e-9 at the same ln step (403 -> 680 points), because the census rows
N1 / N3 touched the 3e-10 edge. No word changes; the frozen words stay those of rows.json.
  python3 -B mws1_mwr1_wide.py <tag>   -> run/<tag>/mwr1_wide.json, mwr1_wide.out"""
import contextlib, io, json, math, os, sys, types
import mws1_common as M
tag = sys.argv[1]; OD = M.outdir(tag)
MWR = os.path.join(M.ROOT, "closure_2026_12_04/MWR1_milky_way_rar_from_dr4")
lo_s, hi_s = M.s_list(tag)[0], M.s_list(tag)[-1]
step = (math.log(3.0e-10) - math.log(4.0e-11)) / 402
n = int(round((math.log(1.2e-9) - math.log(4.0e-11)) / step)) + 1
csrc = M.sub(open(os.path.join(MWR, "mwr1_core.py")).read(), [
    ("S_LO, S_HI = 1 - DS, 1 + DS", f"S_LO, S_HI = {lo_s!r}, {hi_s!r}", 1),
    ("LNA_GRID = np.linspace(math.log(4.0e-11), math.log(3.0e-10), 403)", f"LNA_GRID = np.linspace(math.log(4.0e-11), math.log(4.0e-11) + {step * (n - 1)!r}, {n})", 1)])
core = types.ModuleType("mwr1_core"); core.__file__ = os.path.join(MWR, "mwr1_core.py")
exec(compile(csrc, "mwr1_core[MWS1 D1]", "exec"), core.__dict__); sys.modules["mwr1_core"] = core
rsrc = M.sub(open(os.path.join(MWR, "mwr1_run.py")).read(), [('os.path.join(C.HERE, "mwr1_run.json")', repr(os.path.join(OD, "mwr1_wide.json")), 1)])
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    try:
        exec(compile(rsrc, "mwr1_run[MWS1 D1]", "exec"), {"__file__": os.path.join(MWR, "mwr1_run.py"), "__name__": "__main__"})
    except SystemExit:
        pass
open(os.path.join(OD, "mwr1_wide.out"), "w").write(buf.getvalue())
j = json.load(open(os.path.join(OD, "mwr1_wide.json")))
for k in ("A", "B"):
    v = j["a0"][k]
    print(f"{tag} D1 wide grid ({n} pts to 1.2e-9): reading {k} median {v['a0_med']:.3e}, 68% {v['lo68']:.3e}-{v['hi68']:.3e}, z can {v['z_canonical']:+.2f} alt {v['z_alt']:+.2f}{' EDGE' if v['edge'] else ''}")
print(f"{tag} D1 words: {json.dumps(j['words'])}")
