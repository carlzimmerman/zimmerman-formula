#!/usr/bin/env python3
"""DR4PG6 prior-draw check (criteria Fix 1, gating): for pairs accepted at the first draw, the prior-draw value equals
sky_cx's output bit for bit: no-companion A = 0 (DR4PG1's D sky 0) and A = 1 (DR4PG2's PT_BLc / PT_BLa sky 0); companion
population A = 0 (DR4PG2's T sky 0) and A = 1 (DR4PG2's TC_BLc / TC_BLa sky 0); both samples.  Also times one draw.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg6_lib as G  # noqa: E402
sys.path.pop(0)
L, Q, P, T = G.L, G.Q, G.P, G.T
lines = []; ok_all = True; res = {}


def cmp(lab, x, vt_ref, code=None, code_ref=None, rb=None, rb_ref=None):
    global ok_all
    acc = np.isfinite(x)
    same = bool(np.array_equal(x[acc].astype(np.float32), vt_ref[acc]))
    if code is not None:
        same = same and np.array_equal(code[acc], code_ref[acc]) and np.array_equal(rb[acc], rb_ref[acc])
    ok_all &= same
    res[lab] = dict(same=bool(same), accepted=int(acc.sum()), n=len(x))
    lines.append(f"  {lab}: {acc.sum():,d} of {len(x):,d} pairs accepted at the first draw; {'identical' if same else 'DIFFERENT'}")


for t in L.TAGS:
    GLs = L.gls(t); n = GLs["n"]; sel = np.arange(n)
    t0 = time.time()
    X, _, _ = G.prior_draw(GLs, t, sel, P.sky_seed(t, "D", 0), None, None, nodes=[0.0, 1.0], as_vt=True)
    tN = time.time() - t0
    cmp(f"{t} no-companion A = 0 vs DR4PG1 D sky 0", X["BLc"][0], np.load(P.sky_path(t, "D", 0))[0])
    for tm in G.TMS:
        cmp(f"{t} no-companion A = 1 vs DR4PG2 PT_{tm} sky 0", X[tm][1], np.load(os.path.join(Q.SKIES, f"{t}_PT_{tm}_000.npy"))[0])
    seed = Q.sky_seed(t, "T", 0)
    t0 = time.time()
    X, code, rb = G.prior_draw(GLs, t, sel, seed, np.random.default_rng([seed, 600 + Q.FAMID["T"]]), Q.family_pop("T"), nodes=[0.0], as_vt=True)
    tC = time.time() - t0
    z = np.load(Q.sky_path(t, "T", 0))
    cmp(f"{t} companion (f = 1.5) A = 0 vs DR4PG2 T sky 0", X["BLc"][0], z["vt"][0], code, z["code"][0], rb, z["rb"][0])
    for tm in G.TMS:
        fam = "TC_" + tm; seed = Q.sky_seed(t, fam, 0)
        X, code, rb = G.prior_draw(GLs, t, sel, seed, np.random.default_rng([seed, 600 + Q.FAMID[fam]]), Q.family_pop(fam), nodes=[1.0], as_vt=True)
        V, C, B = Q.load_family(t, fam, 30)
        cmp(f"{t} companion (central) A = 1 vs DR4PG2 {fam} sky 0", X[tm][0], V[0], code, C[0], rb, B[0])
    lines.append(f"  {t}: one full-sample prior draw takes {tN:.1f} s (no companion, 2 nodes) and {tC:.1f} s (companion, 1 node)")
lines.append(f"PRIOR-DRAW CHECK: {'PASS' if ok_all else 'FAIL'}; peak resident {L.rss_gb():.2f} GB. " + L.HDR)
print("\n".join(lines), flush=True)
open(os.path.join(L.HERE, "pg6_check.out"), "w").write("\n".join(lines) + "\n")
json.dump(dict(res, pass_=bool(ok_all)), open(os.path.join(L.HERE, "pg6_check.json"), "w"), indent=1)
