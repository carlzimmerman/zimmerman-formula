"""HOD3, the drag counted again without the four satellites that do not hold still by themselves in SDR1's program (its ADDENDUM_1.md: Fornax, Leo I, Leo II, Sculptor).
After the fact (DEPARTURES.md D9). The words of the page stay on 26. python3 -W ignore -B hod3_recount.py"""
import json, os, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = HERE + "/../.."; OUT4 = {"fornax_1", "leo_1", "leo_2", "sculptor_1"}; LG = []
def P(s): print(s); LG.append(s)
word = lambda b, n: "BREAK" if b >= 5 and b >= n / 4 else "STRAIN" if b >= 2 else "ALLOW"
runs = {}
for l in open(ROOT + "/_external_data/hod3/sat/drag.jsonl"):
    j = json.loads(l); a = json.loads(j["job"]); runs.setdefault((a[1], a[3]), {})[a[2]] = j["r"]
base = {}
for l in open(ROOT + "/closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_runs_alt_main.jsonl"):
    d = json.loads(l); d = d.get("r", d); base[d["name"]] = d
runs["none", "main"] = base; N = {}
P("alt; the line of the page: BREAK at 5 or more and a quarter, STRAIN at 2 to 4 or 5 and more under a quarter, ALLOW at 0 or 1")
for v in ("none", "Y0.1", "Y0.2", "S2"):
    for w in ("main", "a_Mb5", "b_Mb8", "g_compact", "e_K333", "seed2"):
        z = runs.get((v, w))
        if not z: continue
        assert len(z) == 26 and OUT4 <= set(z), (v, w, len(z)); b = {k for k in z if z[k]["broken"]}; c = b - OUT4; N[v, w] = c
        P("  %-5s %-9s all %d of 26 %-6s | without the four %d of 22 %-6s  %s" % (v, w, len(b), word(len(b), 26), len(c), word(len(c), 22), ", ".join(sorted(c))))
P("\nHow they break, main runs, those that break with a limit or without. own: share of its own calm charge left inside its edge; size over the first")
for k in sorted(set().union(*[N[v, "main"] for v in ("none", "Y0.1", "Y0.2", "S2")])):
    P("  %-12s %s" % (k, "; ".join("%s: own %.2f, size %.2f%s" % (v, runs[v, "main"][k]["own"], runs[v, "main"][k]["size"], " BROKEN" if runs[v, "main"][k]["broken"] else "") for v in ("none", "Y0.1", "Y0.2", "S2"))))
P("\nMedian of the 22: " + "; ".join("%s: own charge left %.2f, touches of one such charge with charge that came from the host (trapped inside the satellite too) %.3g, size %.2f" % (v, *[st.median(runs[v, "main"][k][q] for k in base if k not in OUT4) for q in ("own", "touch", "size")]) for v in ("none", "Y0.1", "Y0.2", "S2")))
P("\nHOD3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(HERE + "/hod3_recount.out", "w").write("\n".join(LG) + "\n")
