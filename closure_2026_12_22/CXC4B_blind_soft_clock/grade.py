"""CXC4 blind: words from runs.jsonl by the page's rules. --sabotage: bodies that pass, graded as the clock, must read WINDOW, exit 1 (own output file)."""
import json, sys
sab = "--sabotage" in sys.argv; f = open("sabotage.txt" if sab else "grade.txt", "w")
def say(*a): print(*a); print(*a, file=f)
R = [json.loads(l) for l in open("tryout.jsonl" if sab else "runs.jsonl")]
if sab: R = [r for r in R if r["mode"] == "twin"]
bad = 0; rank = {"WINDOW": 0, "CANNOT TELL": 1, "SHUT": 2}
for ft in ("canonical", "alt"):
    A = [r for r in R if r["ft"] == ft and r["scene"]]
    if not A: continue
    plain = [r for r in A if (r["gas"], r["lens"], r["res"], r["dx"]) == (.17, 1., 1., .032) and (sab or r["mg"] == 1.5)]; ok = [r for r in plain if r["counts"] and r["read"]["map50"]["word"] in rank]
    say(f"== {ft}: {len(ok)} readings that count"); say("theta mu  b  start/ff  speed  chi2 = mass + peaks | dSigma main small | f main small | closest kpc, km/s | M300 at galaxies | other maps: 0, 100 kpc, gas at 209/194 | momentum, residue | word")
    for r in sorted(A, key=lambda r: (r["th"], r["mu"], -r["b"], r["gas"], r["lens"], r["mg"], r["res"], r["x"])):
        m = r["read"]["map50"]; o = [r["read"][k] for k in ("map0", "map100", "fixedgas")]; ex = "" if r in plain else f" [gas {r['gas']} lens {r['lens']} gal {r['mg']} res {r['res']} dx {r['dx']}]"
        say(f"{r['th']} {r['mu']:<4} {r['b']:<3} {r['x']:.2f} {r['speed']:.0f}{'' if r['counts'] else ' (does not count)'} {m['chi2']:.1f} = {m['mass']:.1f} + {m['peaks']:.1f} | {m['dS'][0]:+.2f} {m['dS'][1]:+.2f} | {m['f'][0]:.2f} {m['f'][1]:.2f} | {1000*r['smin']:.0f} {1000*r['vpass']:.0f} | {r['read']['m300'][0]:.2f} {r['read']['m300'][1]:.2f} | {', '.join('%s %.0f+%.0f' % (q['word'], q['mass'], q['peaks']) for q in o)} | {r['dp_share']:.4f} {r['maxres']:.3f} | {m['word']}{ex}")
    say("least misfit for each setting:")
    for s in sorted({(r["th"], r["mu"]) for r in ok}):
        k = min((r for r in ok if (r["th"], r["mu"]) == s), key=lambda r: (rank[r["read"]["map50"]["word"]], r["read"]["map50"]["chi2"])); m = k["read"]["map50"]; bs = sorted({r["b"] for r in ok if (r["th"], r["mu"]) == s}); say(f"  theta {s[0]} mu {s[1]}: {m['chi2']:.1f} (mass {m['mass']:.1f}; least mass part {min(r['read']['map50']['mass'] for r in ok if (r['th'], r['mu']) == s):.1f}) at b {k['b']}, {k['speed']:.0f} km/s: {m['word']}; offsets read {bs}")
    k = min(ok, key=lambda r: (rank[r["read"]["map50"]["word"]], r["read"]["map50"]["chi2"])); w = k["read"]["map50"]["word"]; say(f"kindest: theta {k['th']} mu {k['mu']} b {k['b']} {k['speed']:.0f} km/s, chi2 {k['read']['map50']['chi2']:.1f}")
    say(f"WORD {ft}: " + dict(SHUT="WINDOW SHUT (all settings made)", WINDOW="a reading WINDOW", **{"CANNOT TELL": "CANNOT TELL"})[w]); bad |= sab and w == "WINDOW"
say("CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); f.close(); sys.exit(int(bad))
