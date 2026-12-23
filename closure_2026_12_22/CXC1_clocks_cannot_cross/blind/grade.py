"""CXC1 blind, part 3: the words after amendments A2 and A3. grade.py writes grade.txt and table.json; grade.py --sabotage grades the
bodies that pass as if they were a clock, writes sabotage_grade.txt and must end with exit 1."""
import json, glob, sys, statistics as st
sab = "--sabotage" in sys.argv; out = open("sabotage_grade.txt" if sab else "grade.txt", "w"); W = ("WINDOW", "CANNOT TELL", "SHUT")
def say(*a): print(*a); print(*a, file=out)
wf = lambda f: 2 if f >= .54 else 0 if f < .37 else 1
wc = lambda c: 2 if c >= 28.7 else 0 if c < 11.8 else 1
R = [json.load(open(f)) for f in sorted(glob.glob("runs/*.json"))]
def usable(r): return [q for q in r["rows"] if q[9] and 500 <= q[1] <= 1000 and min(q[3], q[5]) >= 100]
both = lambda q: max(wf(q[6]), wc(min(q[11:13])))
near = lambda q: (both(q), max(q[6] / .37, min(q[11:13]) / 11.8))
def row(q): return f"t {q[0]:.2f} Gyr, sep {q[1]:.0f}, d/s {q[2]:.0f}/{q[3]:.0f} and {q[4]:.0f}/{q[5]:.0f}, f {q[6]:.2f}, dSigma {q[13]:+.2f} {q[14]:+.2f}, chi2 {min(q[11:13]):.1f}, lens peaks {q[7]}, X-ray {q[8]}"
col = [r for r in R if not r["alone"]]
if not sab:
    json.dump([{k: v for k, v in r.items() if k != "rows"} for r in R], open("table.json", "w"), indent=1)
    say("# every run. f: smallest, median. chi2: smallest over the two units. share: part of usable moments that read WINDOW by f alone / by both. d, s, sep in kpc; dSigma in 1e9 Msun/kpc2")
for r in col:
    u = usable(r); r["u"] = u
    if sab: continue
    say(f"{r['name']}: closest {r['closest_kpc']:.0f}, largest sep after {r['max_sep']:.0f}, usable moments {len(u)}, momentum drift {r['momentum_drift']:.1e}, repeats {r['repeats']}")
    if u:
        say(f"    f {min(q[6] for q in u):.3f} median {st.median(q[6] for q in u):.3f} | chi2 {min(min(q[11:13]) for q in u):.1f} | share {sum(wf(q[6])==0 for q in u)/len(u):.2f} / {sum(both(q)==0 for q in u)/len(u):.2f} | words: f alone {W[min(wf(q[6]) for q in u)]}, both at one moment {W[min(both(q) for q in u)]}")
        say("    smallest f:       ", row(min(u, key=lambda q: q[6]))); say("    nearest to WINDOW:", row(min(u, key=near)))
        say("    near 720 kpc:     ", row(min(u, key=lambda q: abs(q[1] - 720))))
    else: say("    made, no usable time")
if not sab:
    for r in R:
        if r["alone"]: say(f"{r['name']}: central density / start {r['dens_min']:.3f} to {r['dens_max']:.3f}")
plain = lambda r: r["G"] == 1 and not r["heat"] and r["res"] == 1 and r["vf"] in (1, 1.3, 1.6) and not r["nopress"] and r["R"] >= .5 and r["b"] <= .4
def control():
    t = {r["b"]: r for r in col if r["twin"] and r["n"] == 1 and r["R"] == .5 and plain(r)}
    if not {0., .3} <= set(t): return None
    return all(any(both(q) == 0 for q in r["u"]) for r in t.values())
c = control(); say("# control (bodies that pass, n = 1, R = 0.5, b = 300 and 0, WINDOW in both measures at one moment):", c)
bad = 0
for n in sorted({r["n"] for r in col}):
    v = [r for r in col if r["n"] == n and r["twin"] == sab and plain(r)]
    if not v: continue
    line = []
    for nm, g, w in (("frozen (f alone, no galaxy mass)", [r for r in v if not r["mgal"]], lambda q: wf(q[6])), ("f alone, heavy galaxies in", v, lambda q: wf(q[6])), ("both measures at one moment", v, both)):
        a = [(q, r["name"]) for r in g for q in r["u"]]
        if not a: line.append(f"{nm}: no usable time"); continue
        k = min(a, key=lambda z: near(z[0]) if w is both else z[0][6]); word = W[w(k[0])]
        if sab and word == "WINDOW": bad = 1
        line.append(f"{nm}: {word if (c or sab) else 'NOT EVALUABLE (control), by the lines ' + word}  [{k[1]}: {row(k[0])}]")
    say(f"n = {n:g}: {len(v)} voting runs"); [say("   ", l) for l in line]
if not sab: say("Footings: raising G by 1.15 or 1.18 with halos in balance only changes the unit of time, so f and surface masses are the same on both; no separate run votes.")
out.close(); sys.exit(bad)
