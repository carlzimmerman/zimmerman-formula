#!/usr/bin/env python3
"""DR4PG4 known answer for the sky-input file (DEPARTURES.md C2): skies drawn from work/prep/GLs_<t>.pkl reproduce DR4PG2's
PT sky 0 (A = 1; TP6c, BLa), DR4PG1's D sky 0 (A = 0), DR4PG2's T sky 0 (companion node at A = 0; vt, state, RUWE bin)
and DR4PG3's K8f_TP6c sky 0, bit for bit, both samples.  Mock skies only.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
sys.path.pop(0)
R, Q, P = L.R, L.Q, L.P
lines = []


def out(s):
    print(s, flush=True); lines.append(s)


ok = True
res = {}
for t in L.TAGS:
    G = L.gls(t)
    for tm in ("TP6c", "BLa"):
        v, _ = R.node_sky_N(G, t, tm, 1.0, 0)
        same = bool(np.array_equal(v, np.load(os.path.join(Q.SKIES, f"{t}_PT_{tm}_000.npy"))[0]))
        res[f"{t}_PT_{tm}"] = same; ok &= same
        out(f"{t} {tm} A = 1 vs DR4PG2 PT sky 0: {'identical' if same else 'DIFFERENT'}")
    v, _ = R.node_sky_N(G, t, "TP6c", 0.0, 0)
    same = bool(np.array_equal(v, np.load(P.sky_path(t, "D", 0))[0])); res[f"{t}_D"] = same; ok &= same
    out(f"{t} A = 0 vs DR4PG1 D sky 0: {'identical' if same else 'DIFFERENT'}")
    v, c, b, _ = R.node_sky_C(G, t, "BLc", 0.0, 0)
    z = np.load(Q.sky_path(t, "T", 0))
    same = bool(np.array_equal(v, z["vt"][0]) and np.array_equal(c, z["code"][0]) and np.array_equal(b, z["rb"][0]))
    res[f"{t}_T"] = same; ok &= same
    out(f"{t} companion node A = 0 vs DR4PG2 T sky 0: {'identical' if same else 'DIFFERENT'}")
    v, c, b, _ = R.make_sky3(G, t, "K8f_TP6c", 0)
    z = np.load(R.sky3_path(t, "K8f_TP6c", 0))
    same = bool(np.array_equal(v, z["vt"][0]) and np.array_equal(c, z["code"][0]) and np.array_equal(b, z["rb"][0]))
    res[f"{t}_K8f"] = same; ok &= same
    out(f"{t} K8f_TP6c sky 0 vs DR4PG3: {'identical' if same else 'DIFFERENT'}")
res["pass"] = bool(ok); res["peak_resident_GB"] = L.rss_gb()
out(f"sky-input known answer: {'PASS' if ok else 'FAIL'}; peak resident {L.rss_gb():.2f} GB. " + L.HDR)
open(os.path.join(L.HERE, "pg4_skycheck.out"), "w").write("\n".join(lines) + "\n")
json.dump(res, open(os.path.join(L.HERE, "pg4_skycheck.json"), "w"), indent=1)
