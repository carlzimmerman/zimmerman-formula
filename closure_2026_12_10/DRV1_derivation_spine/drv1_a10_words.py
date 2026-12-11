#!/usr/bin/env python3
"""DRV1 addendum A10: HLZ1's words recomputed on the variational rerun (a10_rerun/hlz1_<stage>.json) by HLZ1's own
hlz1_words.py logic (executed with its folder pointed at a10_rerun/, FRIDA (information only) skipped, the Lean writes
cut), then the shifts against HLZ1's committed numbers and the V1 tally of a10_rerun/v1_log.jsonl.
    python3 drv1_a10_words.py   (writes drv1_a10_words.out)"""
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
HLZ = os.path.join(HERE, "..", "HLZ1_helmholtz_curl_term"); RR = os.path.join(HERE, "a10_rerun")
src = open(os.path.join(HLZ, "hlz1_words.py")).read()
src = src.replace('H = os.path.dirname(os.path.abspath(__file__))', f'H = {RR!r}')
src = src.replace('for tag, need in (("hud", NEED_HUD), ("frida", None)):', 'for tag, need in (("hud", NEED_HUD),):')
src = src[:src.index('open(os.path.join(H, "hlz1_words.out"), "w")')]
ns = {"__file__": os.path.join(RR, "hlz1_words.py"), "__name__": "a10words"}
exec(compile(src, "hlz1_words.py(A10 rerun)", "exec"), ns)
L = ns["L"]; new = ns["out"]
old = json.load(open(os.path.join(HLZ, "hlz1_words.json")))
L.append(""); L.append("== A10: variational rerun against HLZ1 (HLZ1's default Picard AQUAL)")
changed = []
for k, v in new.items():
    if "word" in v:
        w0 = old[k]["word"]; flag = "" if w0 == v["word"] else "  <-- WORD CHANGES"
        if flag: changed.append(k)
        extra = ""
        if "shifts" in v:
            extra = f"; shifts {np.round(v['shifts'], 4).tolist()} vs HLZ1 {np.round(old[k]['shifts'], 4).tolist()}"
        if k.startswith("mw"):
            extra = f"; AQUAL band {np.round(v['bandA'], 2).tolist()} (d {v['dA']:.2f}) vs HLZ1 {np.round(old[k]['bandA'], 2).tolist()} (d {old[k]['dA']:.2f})"
        L.append(f"{k}: word {v['word']} (HLZ1 {w0}){extra}{flag}")
sp_new = json.load(open(os.path.join(RR, "hlz1_sparc.json"))); sp_old = json.load(open(os.path.join(HLZ, "hlz1_sparc.json")))
for f in ("canonical", "alt"):
    d = []
    for key, v in sp_new["k3"].items():
        if not key.startswith(f + "|"): continue
        a = np.array(v["SA"], float); b = np.array(sp_old["k3"][key]["SA"], float); ok = np.isfinite(a) & np.isfinite(b)
        d += list(a[ok] - b[ok])
    d = np.array(d)
    L.append(f"sparc|{f}: per-point S_A shift variational - HLZ1: median {np.median(d):+.4f} dex, max |.| {np.max(np.abs(d)):.4f} over {len(d)} points; "
             f"K3 vs QX8 {sp_new['words'][f]['median_abs_dT']:.4f} (HLZ1 {sp_old['words'][f]['median_abs_dT']:.4f})")
for st in ("hud", "agc"):
    n_ = json.load(open(os.path.join(RR, f"hlz1_{st}.json"))); o_ = json.load(open(os.path.join(HLZ, f"hlz1_{st}.json")))
    for f in ("canonical", "alt"):
        k = f"{f}|primary"
        if st == "hud":
            L.append(f"hud|{f} primary: median S_A {n_[k]['SA_med']:+.4f} vs HLZ1 {o_[k]['SA_med']:+.4f} (shift {n_[k]['SA_med'] - o_[k]['SA_med']:+.4f})")
        else:
            L.append(f"agc|{f} primary: S_A(9.9 kpc) {n_[k]['SA'][3]:+.4f} vs HLZ1 {o_[k]['SA'][3]:+.4f} (shift {n_[k]['SA'][3] - o_[k]['SA'][3]:+.4f})")
recs = [json.loads(x) for x in open(os.path.join(RR, "v1_log.jsonl"))]
miss = [r for r in recs if not r["V1"]]
L.append(f"V1 tally: {len(recs)} solves, {len(recs) - len(miss)} pass, {len(miss)} miss (max ratio {max([r['ratio_max'] for r in recs]):.3g}); "
         f"Poinc {'all True' if all(r['poinc'] for r in recs) else 'NOT all'}")
L.append(f"A10 WORDS: {'no HLZ1 word changes' if not changed else 'WORD CHANGES: ' + ', '.join(changed)}")
print("\n".join(L[-14:]))
open(os.path.join(HERE, "drv1_a10_words.out"), "w").write("\n".join(L) + "\n")
