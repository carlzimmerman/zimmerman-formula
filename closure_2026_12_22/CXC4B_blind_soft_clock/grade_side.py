"""CXC4 blind, side view: table and word per case from runs_side.jsonl."""
import json
R = [json.loads(l) for l in open("runs_side.jsonl")]; rank = {"WINDOW": 0, "CANNOT TELL": 1, "SHUT": 2}; T = []; W = []
name = lambda r: ("plain clock, R 0.35" if r["mu"] == 8.77 else "plain clock, R 0.5") if r["mode"] == "plain" else f"soft clock, mu {r['mu']}"
order = ["plain clock, R 0.35", "plain clock, R 0.5", "soft clock, mu 5", "soft clock, mu 8", "soft clock, mu 6.3", "soft clock, mu 10"]; cases = sorted({(-r["side"], order.index(name(r))) for r in R})
for s, o in cases:
    q = sorted((r for r in R if -r["side"] == s and name(r) == order[o]), key=lambda r: (r["dx"], r["res"], r["speed"])); lab = order[o] + (", from the side" if s else ", from above"); ok = []
    for r in q:
        ex = (f" [cells {1000*r['dx']:.1f} kpc]" if r["dx"] != .032 else "") + (f" [particles x{r['res']:g}]" if r["res"] != 1 else "")
        if not r["scene"]: T.append(f"| {lab}{ex} | {r['x']:.2f} | none | | | | | {1000*r['smin']:.0f} | | {100*r['maxres']:.1f} | no scene: falls back |"); continue
        m = r["read"]["map50"]; w = m["word"].replace("NO SCENE (gas lag)", "no scene: gas lag"); 
        if r["counts"] and w in rank: ok.append(r)
        if not r["counts"]: w += " (speed out of range)"
        T.append(f"| {lab}{ex} | {r['x']:.2f} | {r['speed']:.0f} | {m['chi2']:.1f} = {m['mass']:.1f} + {m['peaks']:.1f} | {m['dS'][0]:+.2f}, {m['dS'][1]:+.2f} | {m['f'][0]:.2f}, {m['f'][1]:.2f} | {m['s'][0]:.0f}, {m['s'][1]:.0f} | {1000*r['smin']:.0f} | {m['half'][0]}, {m['half'][1]} | {100*r['maxres']:.1f} | {w} |")
    if ok: k = min(ok, key=lambda r: (rank[r["read"]["map50"]["word"]], r["read"]["map50"]["chi2"])); m = k["read"]["map50"]; W.append(f"| {lab} | {len(ok)} | {m['chi2']:.1f} ({m['mass']:.1f}) at {k['speed']:.0f} km/s | {', '.join(k['read'][a]['word'] + ' %.0f' % k['read'][a]['chi2'] for a in ('map0', 'map100', 'fixedgas'))} | **{m['word']}** |")
    else: W.append(f"| {lab} | 0 | | | no reading |")
a = "| case | readings | least misfit (mass part) | same scene: map unsmoothed, 100 kpc, gas at 209/194 | word |\n|---|---|---|---|---|\n" + "\n".join(W)
b = "| case, 300 kpc off | start / free fall | sky speed | chi2 = mass + peaks | galaxy minus gas, main, small | lag main, small | gas behind, kpc | closest, kpc | lens peaks per half, main, small | residue, per cent | word |\n|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join(T)
print(a + "\n\n" + b)
try: open("RESULT_BLIND_SIDE.md", "w").write(open("result_side_text.in").read().replace("@WORDS@", a).replace("@TABLE@", b))
except FileNotFoundError: pass
