"""OWH2: writes the counts of RESULT.md from the stored runs, so that no number is copied by hand. Information only; adopts nothing"""
import json, os, re, sys, time
H = os.path.dirname(os.path.abspath(__file__)); E = H + "/../../_external_data/"; S = {}
def L(p): return {json.loads(l)["name"]: json.loads(l) for l in open(E + p)} if os.path.exists(E + p) else {}
def R(t): return {tuple(l.split("|")[1:4]): l for l in open(E + "owh2/gal_%s.txt" % t)} if os.path.exists(E + "owh2/gal_%s.txt" % t) else {}
q = lambda k, s: float(re.search(r"\b%s=([-+.\de]+)" % k, s)[1]); nm = lambda B: ", ".join(n.replace("_1", " I").replace("_2", " 2").replace("_4", " 4").replace("_", " ").title().replace(" I", " I") for n in B) or "none"
for f in ("canonical", "alt"):
    v, c = R("vote"), R("control")
    for m in ("1e9", "1e10", "1e11", "3e11"): r = [s for k, s in v.items() if k[:2] == (f, m)]; S[f, m] = "%d of %d, worst %+.3f" % (sum(q("OK", s) for s in r), len(r), max((q("worst", s) for s in r), key=abs))
    r = [s for k, s in c.items() if k[0] == f]; S[f, "control"] = "%d of %d run on the law" % (sum(q("OK", s) for s in r), len(r))
    for t in ("main", "joint"): j = L("owh2/sat_%s_%s.jsonl" % (f, t)); B = [n for n in j if j[n]["broken"]]; S[f, t] = "%d of %d run broken%s" % (len(B), len(j), "" if len(B) > 6 else ": " + nm(B) if B else "")
    j = L("owh2/sat_%s_joint.jsonl" % f); S[f, "size"] = "%.2f to %.2f" % (min(x["size"] for x in j.values()), max(x["size"] for x in j.values())) if j else "none run"; S[f, "own"] = "%.2f" % min(x["own"] for x in j.values()) if j else "-"
s = open(H + "/RESULT.md").read(); a, b = s.index("<!-- counts -->"), s.index("<!-- end -->"); T = ["<!-- counts -->", "", "| state at %s EST | canonical | alt |" % time.strftime("%H:%M"), "|---|---|---|"]
for k, t in (("1e9", "**merger vote,** two equal halos, 1e9 Msun: on the law, worst miss in dex (line 0.10)"), ("1e10", "1e10 Msun"), ("1e11", "1e11 Msun"), ("3e11", "3e11 Msun"), ("control", "control: the same energy, one halo (1e10, 1e11)"), ("main", "**satellites, first reading** (addendum A, each halo's own line of rest)"), ("joint", "**satellites, second reading** (addendum B, the line of the two together)"), ("size", "their size at the end over the start"), ("own", "least share of its own charge a satellite keeps")): T.append("| %s | %s | %s |" % (t, S["canonical", k], S["alt", k]))
open(H + "/RESULT.md", "w").write(s[:a] + "\n".join(T) + "\n\n" + s[b:]); print("\n".join(T))
