"""DRV1 A10: apply FROZEN_CRITERIA_A10 V1 rule 'a solve that misses is listed and its row is not used'.
Maps v1_log.jsonl (one record per solve, in run order) to rows: stages run sparc (12 galaxies x 2 footings = 24),
agc (2 footings x 5 variants = 10), mw (10), hud (2 footings x 5 variants x 91 rows = 910) = 954, loop order as in
HLZ1's hlz1_run.py. Recomputes HUD medians and AGC words over the used rows with HLZ1's word_shift / NEED lines."""
import json, numpy as np, os
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "a10_rerun")
L = [json.loads(l) for l in open(os.path.join(H, "v1_log.jsonl"))]
assert len(L) == 954
FOOT = ("canonical", "alt"); VAR = ("primary", "hz0.05", "hz0.3", "Rg0.667", "Rg1.5")
NEED_HUD = {"canonical": 0.407, "alt": 0.445}; NEED_AGC = {"canonical": 0.737, "alt": 0.776}
def word_shift(sh, need):
    if all(abs(s) < 0.02 for s in sh): return "NEGLIGIBLE"
    if any(-s >= need for s in sh): return "MATERIAL"
    return "BOUNDED"
miss = [i for i, r in enumerate(L) if not r["V1"]]
lab = {}
for i in range(24): lab[i] = ("sparc", f"gal{(i // 2) * 15}", FOOT[i % 2])
for i in range(24, 34): j = i - 24; lab[i] = ("agc", FOOT[j // 5], VAR[j % 5])
for i in range(34, 44): lab[i] = ("mw", i - 34)
for i in range(44, 954): h = i - 44; lab[i] = ("hud", FOOT[h // 455], VAR[(h % 455) // 91], h % 91)
print(f"V1 misses: {len(miss)} of {len(L)}")
for i in miss: print("  miss", i, lab[i], f"cells {L[i]['cells']} its {L[i]['its']} ratio {L[i]['ratio_max']:.3g}")
hud = json.load(open(os.path.join(H, "hlz1_hud.json"))); agc = json.load(open(os.path.join(H, "hlz1_agc.json")))
hm = {(lab[i][1], lab[i][2], lab[i][3]) for i in miss if lab[i][0] == "hud"}
am = {(lab[i][1], lab[i][2]) for i in miss if lab[i][0] == "agc"}
assert not any(lab[i][0] in ("sparc", "mw") for i in miss)
out = {}
for f in FOOT:
    sh = []
    for v in VAR:
        sa = [r["SA"] for k, r in enumerate(hud[f"{f}|{v}"]["rows"]) if (f, v, k) not in hm]
        sh.append(float(np.median(sa)))
    w = word_shift(sh, NEED_HUD[f]); out[f"hud|{f}"] = dict(word=w, shifts=sh)
    print(f"hud|{f} used-row medians {np.round(sh, 4).tolist()} -> {w}")
    sh = [agc[f"{f}|{v}"]["SA"][3] for v in VAR if (f, v) not in am]
    w = word_shift(sh, NEED_AGC[f]); out[f"agc|{f}"] = dict(word=w, shifts=sh, dropped=[v for v in VAR if (f, v) in am])
    print(f"agc|{f} used variants S_A(9.9) {np.round(sh, 4).tolist()} -> {w}")
print("SPARC and MW: no V1 miss; words as in drv1_a10_words.out")
print("USED-ROW WORDS: hud BOUNDED/BOUNDED, agc NEGLIGIBLE/NEGLIGIBLE expected (HLZ1)")
json.dump(dict(miss=[[i, list(map(str, lab[i]))] for i in miss], words=out), open(os.path.join(H, "a10_used.json"), "w"), indent=1)
