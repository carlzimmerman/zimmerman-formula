#!/usr/bin/env python3
"""DR4KN1 mock skies (FROZEN_CRITERIA.md sections 3 and 5; criteria a8fa3e3cb7). One sample per call: 64 Newton reference
skies and 40 skies per template, each sky's per-pair (s, vtilde, pipeline M) saved as float32 to
<scr>/skies_<sample>/<name>.npz (reruns skip finished skies). POST HOC, information only.

Machinery imported read-only: DR4ML1's ml1_common (DR4SX1's sx1_run with DR4SR1's and DR4ML1's in-memory wrappers; load with
sha256 check; setup_mocks with DR4UX1's cut_ok_shell for V) and DR4TR1's tr1_rb (cond_sky with the companion population).
In memory only: tr1_rb.mock_c is wrapped to keep its last output (the mock's pipeline mass). No other lane's file is edited.
  caffeinate -i nice -n 17 python3 -I -B kn1_skies.py <U|V> <catalogue csv> <scratch dir> [nproc]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4ML1_mass_scale_self_calibration"))
import ml1_common as C  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model"))
import tr1_rb as TRB  # noqa: E402
sys.path.pop(0)
import json, time  # noqa: E402
import multiprocessing as mp  # noqa: E402
import numpy as np  # noqa: E402

SR = C.SR
assert TRB.SR is SR, "DR4TR1 and DR4ML1 must share the same sx1_run module"
T = TRB.T
BASE = {"U": 20261270000, "V": 20261280000}
TAG = 91
R_REF, N_TPL = 64, 40
TEMPLATES = ["H0tw", "TP6_canonical", "TP6_alt", "H2_canonical", "H2_alt", "COMP", "CC", "CHI"]   # v = 1..8
SX1_NAME = {"H0tw": "H0"}
TR1_POP = {"CC": "C", "CHI": "HI"}
LAST2 = {}
_orig_mock_c = TRB.mock_c


def _mock_c_keep(*a, **k):
    o = _orig_mock_c(*a, **k)
    LAST2["o"] = o
    return o


TRB.mock_c = _mock_c_keep
JOBS = []


def sky(name, seed, vi):
    base = SR.base_draws(seed)
    if name in TR1_POP:
        p = TR1_POP[name]
        srng = np.random.default_rng([seed, 77])
        crng = np.random.default_rng([seed, 500 + T.VID[p]])
        sk, vt, st, info = TRB.cond_sky(base, srng, T.pop_of(p), crng)
        o = LAST2["o"]
    else:
        h = SX1_NAME.get(name, name)
        sk, vt, info = SR.conditioned_sky(h, base, np.random.default_rng([seed, TAG, vi]))
        o = C.LAST["o"]
    assert np.array_equal(o["vt"], vt) and np.array_equal(o["sk"], sk) and len(vt) == SR.GL["n"]
    return sk.astype(np.float32), vt.astype(np.float32), o["Mt"].astype(np.float32), info


def work(j):
    name, seed, vi, path = JOBS[j]
    if os.path.exists(path):
        return j, None
    sk, vt, Mt, info = sky(name, seed, vi)
    tmp = path + ".tmp.npz"
    np.savez(tmp, sk=sk, vt=vt, Mt=Mt, info=json.dumps(info))
    os.replace(tmp, path)
    return j, info


def main():
    sample, cat, scr = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    d = os.path.join(scr, f"skies_{sample}"); os.makedirs(d, exist_ok=True)
    t0 = time.time()
    c, star, extra, gN_d, vt_d = C.load(sample, cat)
    C.setup_mocks(sample, c, star)
    SR.GL["cut_ok"] = SR.cut_ok            # DR4TR1's cond_sky reads the host cut from GL (V: DR4UX1's cut_ok_shell)
    T.model()
    print(f"[kn1_skies] {sample}: {len(vt_d):,d} pairs, sha256 verified; setup {time.time() - t0:.0f} s", flush=True)
    for k in range(R_REF):
        JOBS.append(("H0tw", BASE[sample] + k, 0, os.path.join(d, f"ref_H0_{k:03d}.npz")))
    for v, name in enumerate(TEMPLATES, start=1):
        for k in range(N_TPL):
            JOBS.append((name, BASE[sample] + 1000 * v + k, v, os.path.join(d, f"tpl_{name}_{k:03d}.npz")))
    t1 = time.time()
    with mp.get_context("fork").Pool(nproc) as P:
        for i, (j, info) in enumerate(P.imap_unordered(work, range(len(JOBS)))):
            if (i + 1) % 32 == 0 or i + 1 == len(JOBS):
                print(f"  {i + 1}/{len(JOBS)} skies ({time.time() - t1:.0f} s)" + (f" last {JOBS[j][0]} {info}" if info else ""), flush=True)
    print(f"[kn1_skies] {sample} done ({time.time() - t0:.0f} s). " + C.HDR, flush=True)


if __name__ == "__main__":
    main()
