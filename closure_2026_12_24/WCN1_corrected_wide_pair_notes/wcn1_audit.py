#!/usr/bin/env python3
"""Checks one corrected note. Its own code takes the additions out again and compares with the published source; every number is read again from its source.
  python3 -B wcn1_audit.py NAME            -> NAME/audit.out
  python3 -B wcn1_audit.py NAME --mutate   every source number is shifted first; every number that can move must then fail -> NAME/audit_MUTATE.out
Information only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
import hashlib, json, os, re, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import wcn1_make as K
name = next(a for a in sys.argv[1:] if a in K.SPEC); MUT = "--mutate" in sys.argv; c = K.SPEC[name]; D = os.path.join(HERE, name); S = K.sources(); kit = os.path.join(K.ROOT, os.path.dirname(c["tex"])); base = os.path.basename(c["tex"])
new = open(os.path.join(D, base), encoding="utf-8").read(); old = open(os.path.join(K.ROOT, c["tex"]), encoding="utf-8").read(); Z = json.load(open(os.path.join(D, "zenodo.json"))); M = Z["metadata"]; OM = json.load(open(os.path.join(kit, c["meta"])))["metadata"]; used = json.load(open(os.path.join(D, "numbers_used.json")))
pdf = " ".join(subprocess.run(["pdftotext", os.path.join(D, base[:-4] + ".pdf"), "-"], capture_output=True, text=True).stdout.split()); X = []; add = lambda t, ok: X.append((t, bool(ok)))


def group(t, i):
    """end of the brace group that opens at t[i]."""
    n = 0
    for j in range(i, len(t)):
        if t[j] in "{}" and t[j - 1] != "\\": n += 1 if t[j] == "{" else -1
        if n == 0: return j + 1


def strip(t):
    """takes the box, the marks and the two preamble lines out."""
    got = []; a = "\\noindent\\fbox{\\parbox{0.97\\linewidth}{\\setlength{\\parskip}{3pt}"; i = t.index(a); j = group(t, i + len("\\noindent\\fbox")); tail = "\\par\\medskip\n"; assert t[j:j + len(tail)] == tail; got.append(t[i:j]); t = t[:i] + t[j + len(tail):]
    i = t.index("\\newcommand{\\corr}"); j = t.index("\n", i) + 1; t = t[:i] + t[j:]
    if "\\usepackage{xcolor}\n" not in old: t = t.replace("\\usepackage{xcolor}\n", "", 1)
    while " \\corr{" in t: i = t.index(" \\corr{"); j = group(t, i + 6); got.append(t[i:j]); t = t[:i] + t[j:]
    return t, got


bare, got = strip(new); d0, d1 = c["date"]; e = bare.replace(d1, d0)
if c.get("layout"): add("one page break added before the longer table, nothing else", e.count("\\clearpage\n" + c["layout"]) == 1); e = e.replace("\\clearpage\n" + c["layout"], c["layout"])
gone = []
for a, b in c["drop"]:                                              # what was left out must be one quoted message and its few words around it
    m = re.search(a, old); k = m.start(); gone.append(m[0]); add("left out: one passage of %d characters that holds a quoted message" % len(m[0]), e[k:k + len(b)] == b and m[0].count("``") == 1 and len(m[0]) < 200); e = e[:k] + m[0] + e[k + len(b):]
add("without the box, the marks, the date line and what is left out, the source is the published one, byte for byte", e == old and bare.count(d1) == 1)
add(f"one box and {sum(1 for x in c['marks'] if x[1])} marks", len(got) == 1 + sum(1 for x in c["marks"] if x[1]))
src = subprocess.run(["git", "-C", K.ROOT, "show", "HEAD:" + c["tex"]], capture_output=True).stdout.decode(); add("the published source on disk is the committed one", src == old)
rec = json.load(open(os.path.join(kit, c["receipt"]))); on = {f["name"]: f["md5"] for f in rec["files"]}; add("the published PDF on disk is the one in the deposit's receipt", rec["deposition_id"] == c["old"] and on.get(base[:-4] + ".pdf") == hashlib.md5(open(os.path.join(kit, base[:-4] + ".pdf"), "rb").read()).hexdigest())
add("a rebuild of the published source gives the published text", f"{name}: same text" in open(os.path.join(HERE, "rebuild.out")).read())
# ---- numbers
text = " ".join(" ".join(got).split()); H = M["description"]; h = H; new_h = [h[:h.index("</p>") + 4]]; h = h[len(new_h[0]):]
for m in re.findall(r" \[Version [\d.]+: [^\]]*\]", h): new_h.append(m); h = h.replace(m, "", 1)
add("the rest of the Zenodo description is the published one", h == OM["description"]); allnew = text + " " + " ".join(new_h); good = moved = 0; rows = []
for k, d, w in used:
    v = float(K.value(S, k)); z = v + (max(.0137, 2 * 10. ** -int(d.strip("+"))) if d != "0" else 7) * MUT; s = f"{z:,.0f}" if d == "0" else f"{z:+.{d[1:]}f}" if d[0] == "+" else f"{z:.{d}f}"; ok = s == w and w in allnew; good += ok; rows.append(f"{'pass' if ok else 'FAIL'}  {k} -> {w}")
lit = lambda t: re.findall(r"(?<![\w./])[+-]?\d+\.\d+(?![\w./]*\d*/)", re.sub(r"10\.5281/zenodo\.\d+|[Vv]ersions? [\d.]+|\\color\[rgb\]\{[^}]*\}|0\.97\\linewidth|\[rgb\][^ ]*", " ", t)); from collections import Counter
hand = Counter(x.lstrip("+") for x in lit(allnew)) - Counter(w.lstrip("+") for _, _, w in used)
mac = "".join(open(os.path.join(kit, a), encoding="utf-8").read() for a in c["also"] if a.endswith(".tex")); okhand = {"DR4RES1": {"1.03"}}.get(name, set())
bad = [x for x in hand if x not in old and x not in mac and x not in okhand and x not in H[len(new_h[0]):]]; add(f"numbers typed by hand in the additions are the published text's own: {sorted(hand)}", not bad)
# ---- the words, by the lanes' own rules
T, Q = S["n"]["tia1"], ("canonical", "alt"); pop = ("PLO", "PDR4", "PC", "PHI", "T2")
add("no sky of any population reaches the registered value on either footing", all(T[p][f]["reach"] == 0 and T[p][f]["reach_fresh"] == 0 for p in pop for f in Q)); add("words by DR4TIA1's rule: FALL SHORT for all but T2, NO WORD for T2", all(T[p][f]["word"] == ("NO WORD" if p == "T2" else "FALL SHORT") for p in pop for f in Q))
add("the audit's skies come back bit for bit when made again", all(T[p]["audit_sky_reproduced"] for p in pop + ("P0",)) and S["t"]["remade_and_equal"][0] == S["t"]["remade_and_equal"][1] >= 2); add("new random seeds agree within 3 errors", all(abs(T[p][f]["fresh_z"]) < 3 and T[p][f]["fresh"]["n"] == 16 for p in pop for f in Q))
add("the planted 1.10 comes back within the lane's allowance", all(abs(T[p][f]["cut"]["mean"] - 1.1) <= max(.02, 2 * T[p][f]["cut"]["sem"]) for p, f in (("TBc", "canonical"), ("TBa", "alt"))))
t1 = S["n"]["td1"]; add("DR4TD1: without the cut the published number comes back, with it the frozen check passes", abs(t1["0"]["DUV_nweighted"] - t1["published"]) < 1e-9 and abs(t1["published"] - .0319) > .010 + .25 * .0319 > abs(t1["1"]["DUV_nweighted"] - .0319))
dr = S["n"]["draw"]; add("the registered seed through the same program gives the registered values, and 200 other seeds were run", all(abs(dr["cli"][k][1][f][0] - S["o"][f]["gamma"]) < 1e-9 for k in ("s0", "registered_list") for f in Q) and dr["seeds"] == 200)
add("Devine's speeds: ours after the repair, not before it; DLC1's rule gives the published word against the repaired values", S["v"]["after"]["median"] < .001 < .005 < S["v"]["before"]["median"] and set(S["v"]["word"].values()) == {"HIS ESTIMATOR CARRIES THE DIFFERENCE"})
# ---- the record
add("version, date and DOI of the version it replaces", M["version"] == c["now"] and f"NEW VERSION of deposition {c['old']}" in Z["built_from"]["record"] and M["title"] == OM["title"] and M["creators"] == OM["creators"])
add("the PDF holds the new version's box", f"Version {c['now']}, {K.DAY}" in pdf and "unknown fact" not in pdf and "??" not in pdf)
add("no home path, repository address or quoted message in the note or its description", not any(w in new + H for w in ("/" + "Users/", "github" + ".com", *[re.search("``(.*?)''", g)[1] for g in gone])))
add("no word that data support, confirm or prove a theory in the additions", not re.search(r"\b(support|confirm|prove)s?\b", allnew)); add("both footings named and never pooled", "canonical" in allnew and "alt" in allnew or name == "WBD1")
fails = [t for t, ok in X if not ok]
if MUT: last = f"MUTATE: {len(used) - good} of {len(used)} numbers fail (every one must)"; code = int(good != 0); out = [r for r in rows if r[:4] == "pass"] + [last]
else: last = f"AUDIT {name}: {good} of {len(used)} numbers pass; extra checks failed: {len(fails)} of {len(X)}"; code = int(good != len(used) or bool(fails)); out = rows + [f"{'pass' if ok else 'FAIL'}  extra: {t}" for t, ok in X] + [last]
open(os.path.join(D, "audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out) + "\n"); print("\n".join([r for r in out[:-1] if r[:4] == "FAIL"] + [last])); sys.exit(code)
