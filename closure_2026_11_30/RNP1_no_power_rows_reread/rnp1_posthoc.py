#!/usr/bin/env python3
"""RNP1 POST HOC diagnostics, written after every frozen word of rnp1_galaxy.py and rnp1_groups.py was printed. They change
no word and no label. (1) Row 26 / MDZ1: where the window nodes beyond R_3 sit, the signed mass change there, and the
smallest R_3 among them (the radius a MUSE-DARK point would have to reach before rule 6 can act). (2) Row 17: the
share-spread term rem and the junction factor t of each group under the primary layout (why B-REM equals the primary).
  python3 -I -B rnp1_posthoc.py -> rnp1_posthoc.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math, io, contextlib, time
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []; RES = dict(lane="RNP1", part="post hoc", note="POST HOC; changes no word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
# (2) row 17 first: execute rnp1_groups.py up to its runs marker (prefix only: layout, KA1, KA4)
src = open(os.path.join(HERE, "rnp1_groups.py")).read(); cut = src.index("# ---- runs")
NS = {"__file__": os.path.join(HERE, "rnp1_groups.py"), "__name__": "rnp1_groups_lib"}; _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "rnp1_groups_prefix", "exec"), NS)
sys.argv = _a
S, LOG, CFG = NS["S"], NS["LOG"], NS["CFG"]
RES["row17"] = {}
for ft in ("canonical", "alt"):
    LOG.clear(); CFG.update(rule="model", r3fac=1.0, rem_inside=False); S["make_system"] = NS["make_adopted"]; S["gate_c"](ft, 0.0); S["make_system"] = NS["ORIG"]
    rows = [dict(name=x["name"], rem_over_T=x["rem"] / x["T"], t=x["t"], R3_kpc=x["R3"], rta_kpc=x["rta"]) for x in LOG if not x["above"]]
    RES["row17"][ft] = rows
    P(f"POST HOC row 17 [{ft}]: rem / T max {max(r['rem_over_T'] for r in rows):.2e}; junction factor t {min(r['t'] for r in rows):.3f} to {max(r['t'] for r in rows):.3f}; "
      f"R_3 {min(r['R3_kpc'] for r in rows):.0f} to {max(r['R3_kpc'] for r in rows):.0f} kpc")
# (1) row 26
layout, mratio = None, None
src = open(os.path.join(HERE, "rnp1_galaxy.py")).read(); cut = src.index("RES = dict(lane=")
NG = {"__file__": os.path.join(HERE, "rnp1_galaxy.py"), "__name__": "rnp1_galaxy_lib"}; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "rnp1_galaxy_prefix", "exec"), NG)
sys.argv = _a
layout, mratio = NG["layout"], NG["mratio"]
G = json.load(open(os.path.join(HERE, "rnp1_galaxy.json")))
RES["row26"] = {}
for ft in ("canonical", "alt"):
    nodes = G["row26"][ft]["nodes"]; bey = [n for n in nodes if n["0"]["e"] > 1]
    out = []
    for n in bey:
        L = layout(ft, n["logMb"], n["z"]); sg = math.log10(mratio(L, n["r_win"]))
        r02 = None
        for r in np.linspace(L["R3"], n["r_win"], 400):
            if abs(math.log10(mratio(L, r))) > 0.02: r02 = float(r); break
        out.append(dict(logMb=round(n["logMb"], 2), z=n["z"], r_win=n["r_win"], R3=L["R3"], signed_dex=sg, r_at_0p02=r02))
    RES["row26"][ft] = out
    lowM = min(o["logMb"] for o in out)
    P(f"POST HOC row 26 MDZ1 [{ft}]: {len(out)} nodes beyond R_3, log M_b {lowM:.1f} to 11.3 at z >= {min(o['z'] for o in out)}; signed change at r_win "
      f"{min(o['signed_dex'] for o in out):+.4f} to {max(o['signed_dex'] for o in out):+.4f} dex; smallest R_3 among them {min(o['R3'] for o in out):.1f} kpc; "
      f"smallest radius where |change| passes 0.02 dex {min((o['r_at_0p02'] for o in out if o['r_at_0p02']), default=float('nan')):.1f} kpc")
    for o in sorted(out, key=lambda o: -o["signed_dex"])[:4]:
        P(f"    log M_b {o['logMb']:.1f} z {o['z']}: r_win {o['r_win']:.1f} kpc, R_3 {o['R3']:.1f} kpc, change at r_win {o['signed_dex']:+.4f} dex, passes 0.02 dex at {o['r_at_0p02']} kpc")
RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, one process.")
P("POST HOC; changes no word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "rnp1_posthoc.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rnp1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
