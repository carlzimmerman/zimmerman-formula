"""CXC2, blind second program: words in the Bullet's own scene. --sabotage grades the twins as a clock (own output file, must exit 1)."""
import json, glob, sys
sab = "--sabotage" in sys.argv; out = open("sabotage_scene.txt" if sab else "grade_scene.txt", "w")
def say(*a): print(*a); print(*a, file=out)
R = [json.load(open(f)) for f in sorted(glob.glob("runs_scene/FINAL_*.json"))]; TAB = []
OBS = ((.31, .085), (.18, .078))
def chi(r, key="map50", err=.195, fixed=False):
    e = r[key]; gas = e["fixedgas"] if fixed else e["atgas"]; dk = [e["gal"][i] - gas[i] for i in (0, 1)]
    cm, u = min((sum(max(0, o - k / u) ** 2 / s ** 2 for (o, s), k in zip(OBS, dk)), u) for u in (1.83, 3.1))
    f = [e["d"][i] / e["s"][i] for i in (0, 1)]; cp = sum((q / err) ** 2 for q in f); return cm, cp, f, dk, u
def word(cm, cp): return "SHUT" if cm + cp >= 34.6 and cm >= 11.8 else "WINDOW" if cm + cp < 16.3 and cm < 11.8 else "CANNOT TELL"
good = lambda r: r["fits"] and r["scene"] and min(r["map50"]["s"]) >= 100
if not sab: say("# start = closing speed at the start, km/s (x free fall); passage = speed at closest approach; since = Gyr after it; dSigma = galaxy minus gas, 1e9 Msun/kpc2 (main, small)")
for r in R:
    a = r["args"].split(); g = lambda k, d=0.: float(a[a.index(k) + 1]) if k in a else d
    r.update(n=g("--n"), R=g("--R"), b=g("--b"), mg=g("--mgal") * 100, twin="--twin" in a, G=g("--G", 1.), heat="--heat" in a, plain=not any(k in a for k in ("--G", "--heat", "--res", "--gas", "--lens")) and g("--mgal") < .02 and g("--scene") in (2700, 4740), v=g("--scene"))
    lab = f"{'bodies' if r['twin'] else 'CLOCK '} n {r['n']:g} R {r['R']:g} b {r['b']*1000:.0f} galaxies {r['mg']:g}e12 v {r['v']:g}" + "".join(" " + k for k in a if k in ("--heat",)) + "".join(f" {k[2:]} {a[a.index(k)+1]}" for k in ("--G", "--res", "--gas", "--lens") if k in a); r["lab"] = lab
    up = sorted(tuple(t) for t in r["tries"] if t[1] > 0); mono = all(y[1] > x[1] for x, y in zip(up, up[1:]))
    if not good(r):
        why = "gas lag below 100 kpc" if r["fits"] and r["scene"] else "speed or distance not reached"
        if not sab: say(f"{lab}: NO SCENE ({why}); tries {[(t[0], round(t[1])) for t in r['tries']]}" + (f"; gas lags {[round(q) for q in r['map50']['s']]}, f {[round(q, 2) for q in chi(r)[2]]}, dSigma {[round(q, 2) for q in chi(r)[3]]}" if r["scene"] else "")); 
        TAB.append(dict(case=lab, word="NO SCENE", tries=r["tries"])); r["w"] = None; continue
    cm, cp, f, dk, u = chi(r); r["w"] = word(cm, cp); r["tot"] = cm + cp; e = r["map50"]
    TAB.append(dict(case=lab, word=r["w"], chi2_mass=cm, chi2_peaks=cp, f=f, d=e["d"], s=e["s"], dSigma=dk, unit=u, start=r["start"], vf=r["vf"], rate=r["rate"], passage=r["passage"], since=r["since"], m300=r["m300"], npeaks=e["npeaks"], momentum=r["momentum"], tries=r["tries"]))
    if sab: continue
    say(f"{lab}: {r['w']}  chi2 {cm+cp:.1f} = mass {cm:.1f} + peaks {cp:.1f}")
    say(f"    lag f {f[0]:.2f} {f[1]:.2f} (d {e['d'][0]:.0f} {e['d'][1]:.0f}, s {e['s'][0]:.0f} {e['s'][1]:.0f} kpc); dSigma {dk[0]:+.2f} {dk[1]:+.2f}; at galaxies {e['gal'][0]:.2f} {e['gal'][1]:.2f}, at gas {e['atgas'][0]:.2f} {e['atgas'][1]:.2f}, middle {e['middle']:.2f}; lens peaks {e['npeaks'][0]}, gas peaks {e['npeaks'][1]}")
    say(f"    start {r['start']:.0f} (x{r['vf']:.2f}{', ABOVE 2' if r['vf'] > 2 else ''}), passage {r['passage']:.0f} at {r['closest']:.0f} kpc, scene {r['rate']:.0f} km/s at {r['sep']:.0f} kpc, {r['since']:.3f} Gyr later; mass within 300 kpc {r['m300'][0]:.2f} {r['m300'][1]:.2f}e14; momentum {r['momentum']:.1e}; speed rises with start: {mono}")
    alt = {"map 0": word(*chi(r, "map0")[:2]), "map 100": word(*chi(r, "map100")[:2]), "gas at 209/194": word(*chi(r, fixed=True)[:2]), "peak error 0.125": word(*chi(r, err=.125)[:2])}; say("    other readings:", "; ".join(f"{k} {v}" for k, v in alt.items())); r["alt"] = alt
bad = 0
for n in sorted({r["n"] for r in R}):
    tw = [r for r in R if r["n"] == n and r["twin"] and r["plain"] and r["mg"] == 0 and r["v"] == 2700]; ck = [r for r in R if r["n"] == n and r["twin"] == sab and r["plain"]]
    ok = [q for q in sorted({r["R"] for r in tw}) if {r["b"] for r in tw if r["R"] == q and r["w"] == "WINDOW"} >= {0., .3}]
    h = [r for r in ck if r["w"]]; rank = {"WINDOW": 0, "CANNOT TELL": 1, "SHUT": 2}
    k = min(h, key=lambda r: (rank[r["w"]], r["tot"])) if h else None; w = "NOT EVALUABLE" if (not ok and not sab) or len(h) < len(ck) / 2 or not k else k["w"]
    say(f"n = {n:g}: control good at R = {ok}; {len(h)} of {len(ck)} clock cases have a scene; kindest {k and k['lab']}: WORD {w}")
    k2 = [r for r in h if r["vf"] <= 2]; say("    without starts above 2 x free fall:", min((r["w"] for r in k2), key=lambda q: rank[q]) if k2 else "none left")
    if sab and w == "WINDOW": bad = 1
if not sab: json.dump(TAB, open("table_scene.json", "w"), indent=1)
out.close(); sys.exit(bad)
