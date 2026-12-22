#!/usr/bin/env python3
"""MSS1 step 3 (FROZEN_CRITERIA.md): published against corrected, lane by lane, and the extra row (hosts with a DESI redshift only, no word). python3 -W ignore -B mss1_compare.py flag0 | join -> mss1_<mode>.out, mss1_join.json, corrected/. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, shutil; sys.dont_write_bytecode = True; import numpy as np
from mss1_build import REPO, SR, SX, C22, LANES, HERE, DG, FN
RB, LV, KN = LANES; O = []; FT = ("canonical", "alt")
def P(s=""): print(s, flush=True); O.append(s)
def flag0():
    """same code as KND1's row() and RBS1's measure(), corrected masses, only hosts of flag 0"""
    from astropy.io import fits; sys.argv = ["x", "none"]; sys.path.insert(0, os.path.join(SR, C22, KN)); import knd1_real as k; assert k.REPO_ == SR; from rbs1_core import measure, grade, sample, word; from knd1_weigh import weigh
    c, p = k.load(), k.table(); f0 = np.array(fits.open(os.path.join(SX, DG, FN), memmap=True)[1].data["Z_ASSIGNED_FLAG"])[p["h"]] == 0; S = sample(c, p, keep=f0); m = measure(S, 300, np.random.default_rng(1)); o = {}
    for f in FT: a, b, x, _ = grade(m, f); q = np.percentile(x[1:], [2.5, 97.5]); o["RBS1 " + f] = [float(a[0]), float(b[0]), float(x[0]), *map(float, q), word(x)]; P(f"[{f}] RBS1, DESI redshifts only: {int((S['ok'] & S['red']).sum()):,} red and {int((S['ok'] & ~S['red']).sum()):,} blue hosts; N red {a[0]:.2f}, blue {b[0]:.2f}, X {x[0]:.2f} [{q[0]:.2f}, {q[1]:.2f}] ({word(x)})")
    S, M, CW = k.base(keep=f0); S0 = k.zero(S, CW[0]); W = k.widths(S, CW, S0); T = k.tables(S, CW[0]); e = k.peak(W["red"][0] + W["blue"][0]); l0 = k.both(W, T, 0 * e); lS = k.both(W, T, e, k.caldraw(S, CW)); h = CW[0] > 0; host = dict(red=S["red"][h], S=S["S"][h], lm=S["lm"][h], w=CW[0][h])
    for i, f in enumerate(FT):
        x, y = l0["red"] - l0["blue"], lS["red"] - lS["blue"]; g = weigh(f, S0, host, nb=300); r = {q: (float(np.exp(l0[q][0, i]) - g[q]["W"][0]), float(np.hypot(np.exp(l0[q][1:, i]).std(), g[q]["W"][1:].std()))) for q in g}; o["KND1 " + f] = [float(np.exp(x[0, i])), float(np.exp(y[0, i])), r]; P(f"[{f}] KND1, DESI redshifts only: hosts {int((h & S['red']).sum()):,} / {int((h & ~S['red']).sum()):,}; X0 {np.exp(x[0, i]):.2f}, X_S {np.exp(y[0, i]):.2f} +- {np.exp(y[0, i]) * y[1:, i].std():.2f} ({k.words(x[:, i], y[:, i])}); left for gas red {r['red'][0]:.2f} +- {r['red'][1]:.2f}, blue {r['blue'][0]:.2f} +- {r['blue'][1]:.2f}")
    json.dump(o, open(os.path.join(HERE, "mss1_flag0.json"), "w"), indent=1)
def join():
    J = lambda root, lane, n: json.load(open(os.path.join(root, C22, lane, n))); V = {}; os.makedirs(os.path.join(HERE, "corrected"), exist_ok=True); st = lambda a, b: "STANDS" if a == b else f"CHANGED (was {a})"
    for lane, fs in ((RB, ["rbs1.out", "rbs1.json"]), (LV, ["lvm1_light.out", "lvm1_motion.out", "lvm1_controls.out", "lvm1_real.out", "lvm1_real.json"]), (KN, ["knd1_prep.out", "knd1_real.out", "knd1_real.json"])):
        for f in fs: shutil.copy(os.path.join(SR, C22, lane, f), os.path.join(HERE, "corrected", f))
    P("MSS1: published against corrected (all star masses on DESI's scale). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"); a, b = (J(r, RB, "rbs1.json") for r in (REPO, SR)); g3 = lambda v: f"{v[0]:.2f} [{v[1]:.2f}, {v[4]:.2f}]"
    P(f"\nRBS1, hosts red / blue {a['main']['hosts']} -> {b['main']['hosts']}, pairs {a['main']['pairs']} -> {b['main']['pairs']}")
    for f in FT: u, v = a["main"][f], b["main"][f]; fr = [r["name"] for r in b["stress"] if r["w"] and r[f]["word"].split(",")[0] != v["word"].split(",")[0]]; V["RBS1 " + f] = [u["word"], v["word"], u["level"], v["level"]]; P(f"[{f}] N red {g3(u['N_red'])} -> {g3(v['N_red'])}; N blue {g3(u['N_blue'])} -> {g3(v['N_blue'])}; X {g3(u['X'])} -> {g3(v['X'])}\n    WORD {v['word']}: {st(u['word'], v['word'])}; level {v['level']}: {st(u['level'], v['level'])}; FRAGILE: {fr or 'no'}")
    a, b = (J(r, LV, "lvm1_real.json") for r in (REPO, SR)); ck = {k: v for k, v in J(SR, LV, "lvm1_controls.json").items() if "power" not in k}; P(f"\nLVM1, checks on corrected data: {ck}")
    for f in FT: u, v = a[f], b[f]; V["LVM1 " + f] = [u["word"], v["word"]]; P(f"[{f}] f {u['f'][0]:.2f} +- {u['f'][1]:.2f} -> {v['f'][0]:.2f} +- {v['f'][1]:.2f}; WORD {v['word']}: {st(u['word'], v['word'])}; FRAGILE: {v['fragile'] or 'no'} (was {u['fragile'] or 'no'})")
    a, b = (J(r, KN, "knd1_real.json") for r in (REPO, SR)); P("\nKND1"); x2 = lambda v: f"{np.exp(v[0]):.2f} (ln error {v[1]:.2f})"; pm = lambda v: f"{v[0]:.2f} +- {v[1]:.2f}"
    for f in FT:
        u, v = a[f], b[f]; V["KND1 1 " + f] = [u["word1"], v["word1"]]; V["KND1 2 " + f] = [u["word2"], v["word2"]]; P(f"[{f}] X0 {x2(u['X0'])} -> {x2(v['X0'])}; X_S {x2(u['XS'])} -> {x2(v['XS'])}\n    WORD 1 {v['word1']}: {st(u['word1'], v['word1'])}; FRAGILE: {v['fragile1'] or 'no'} (was {u['fragile1'] or 'no'})"); P(f"    stars weighed inside: red {pm(u['W']['red'])} -> {pm(v['W']['red'])}, blue {pm(u['W']['blue'])} -> {pm(v['W']['blue'])}; left for gas: red {pm(u['R_red'])} -> {pm(v['R_red'])}, blue {pm(u['R_blue'])} -> {pm(v['R_blue'])}\n    WORD 2 {v['word2']}: {st(u['word2'], v['word2'])}; FRAGILE: {v['fragile2'] or 'no'} (was {u['fragile2'] or 'no'})")
    json.dump(V, open(os.path.join(HERE, "mss1_join.json"), "w"), indent=1)
if __name__ == "__main__": mode = sys.argv[1]; globals()[mode](); open(os.path.join(HERE, f"mss1_{mode}.out"), "w").write("\n".join(O) + "\n")
