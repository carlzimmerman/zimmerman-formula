"""TID4: the readings of the first programs of TID1, TID2, TID3 as they were (squeeze with the wrong sign) and with the right sign, side by side; the fixed rules give the words again. No reading of the sky.
python3 -B compare.py > compare.out ; exit 1 if any word differs."""
import json, math, os, re
H = os.path.dirname(os.path.abspath(__file__)); T = {1: "TID1_does_the_tide_move_small_star_clusters", 2: "TID2_the_shape_of_star_clusters", 3: "TID3_does_the_outside_pull_stretch_star_clusters"}
def get(k, f): return [json.load(open(p)) if f.endswith("json") else open(p).read() for p in (os.path.join(H, "..", T[k], f), os.path.join(H, f"TID{k}", f))]
bad = []
def row(name, a, b): print(f"   {name:66s} {a:34s} {b}")
def word(name, a, b): row(name, a, b); bad.extend([name] if a != b else [])
pm = lambda v, e, n=2: f"{v:+.{n}f} +- {e:.{n}f}"
print("each line: as it was read                                             wrong sign                         right sign")
# ---------------------------------------------------------------- the drift, rules of TID1/FROZEN_CRITERIA.md
print("TID1, THE DRIFT (664 clusters)"); f = get(1, "tid1_flow_read.json"); t = get(1, "tid1_flow_read.out")
def drift(d, t):
    F, s, top = d["main"]["b"][0], d["main"]["d"][0], d["shuffle"][2]; ax = d["axis"]["read"][2] - d["axis"]["asked"][2]; seen = F >= 4 * s and F > top and abs(ax) <= 3 * d["axis"]["err"][2]
    w1 = ("SEEN, AT NEWTON'S STRENGTH" if .55 <= F <= 1.45 else "SEEN") if seen else "NOT SEEN" if F <= 2 * s and F <= .9 - 4 * s else "CANNOT TELL"; stars = {k: (v[1][0], v[2][0]) for k, v in d.items() if k.startswith("*")}
    frag = [k for k, (a, e) in stars.items() if a < 2 * e or abs(a - F) > 3 * e]; return w1, "RULED OUT BY THE STREAM" if seen and F >= .55 else "CANNOT TELL", "yes: " + "; ".join(frag) if frag else "no", stars
r = [drift(d, x) for d, x in zip(f, t)]
row("F (0 none, 1 as asked)", *[pm(d["main"]["b"][0], d["main"]["d"][0]) + f" (total {d['main']['e'][0]:.2f})" for d in f]); row("stretch", *[pm(d["main"]["b"][1], d["main"]["d"][1]) for d in f]); row("highest of 400 mixed skies", *[f"{d['shuffle'][2]:+.2f}" for d in f])
row("axis against the line to the centre, degrees (asked)", *[f"{d['axis']['read'][2]:+.1f} +- {d['axis']['err'][2]:.1f} ({d['axis']['asked'][2]:+.1f})" for d in f]); row("outflow, km/s per kpc (asked)", *[f"{d['axis']['read'][0]:.1f} +- {d['axis']['err'][0]:.1f} ({d['axis']['asked'][0]:.1f})" for d in f])
for k in r[0][3]: row("  row " + k, *[pm(*x[3][k]) for x in r])
word("WORD 1, the stream", r[0][0], r[1][0]); word("WORD 2, the galaxies' law, no outside pull", r[0][1], r[1][1]); word("FRAGILE", r[0][2], r[1][2])
# ---------------------------------------------------------------- the drift, second program (added later the same day): here a part of the squeeze was left out, 3.25 stretches instead of 3.36
print("TID1, THE DRIFT, second program (665 clusters): a part of the squeeze left out / put in"); f = [open(p).read() for p in (os.path.join(H, "..", T[1], "BLIND", "OUT_read.txt"), os.path.join(H, "second_drift.out"))]; g = lambda p, x: re.search(p, x, re.M).groups()
row("F (0 none, 1 as asked)", *[pm(*map(float, g(r"^MAIN 665 clusters: F (\S+) \+- (\S+)", x))) + " (total %.2f)" % float(g(r"^total error e (\S+)", x)[0]) for x in f]); v = [[float(q) for q in re.findall(r"^  asked with \S+\s+F (\S+)", x, re.M)] for x in f]; row("  F over its %d other choices" % len(v[0]), *["%.2f to %.2f, %d above 1.45" % (min(q), max(q), sum(y > 1.45 for y in q)) for q in v])
row("highest of 400 mixed skies", *["%+.2f" % float(g(r"highest (\S+),", x)[0]) for x in f]); row("axis against the line to the centre, degrees (asked)", *["%s +- %s (%s)" % g(r"^AXIS: .*?-> (\S+) \+- (\S+) deg .*?-> (\S+) deg", x) for x in f])
for q in ("up to 250 stars", "over 250 stars", "nearer than 1.2 kpc", "beyond 1.2 kpc", "size under 0.33", "size over 0.33"): row("  row * " + q, *["%s +- %s" % g(r"^\| " + re.escape(q) + r"\* \| \d+ \| (\S+) \+- (\S+)", x) for x in f])
for q, n in ((1, "the stream"), (2, "the galaxies' law, no outside pull")): word("WORD %d, %s" % (q, n), *[g(r"^WORD %d: (.+?) *$" % q, x)[0] for x in f])
word("FRAGILE", *["no" if re.search(r"^NOT FRAGILE", x, re.M) else "yes" for x in f])
# ---------------------------------------------------------------- the speeds, rules of TID1/PART2_WIDTHS_RULES.md
print("TID1, THE SPEEDS (518 clusters)"); f = get(1, "tid1_read.json"); t = get(1, "tid1_read.out"); S = {"not read before by OCL1": "not read before", "read before by OCL1": "read before"}
w3 = lambda B, e: "NOTHING LEFT" if abs(B) <= 2 * e and e <= .15 else "SOMETHING LEFT" if B >= 3 * e else "CANNOT TELL"
for k, n in S.items():
    m = [re.search(re.escape(k) + r": \d+ clusters.*?read ([\d.]+), Newton ([\d.]+), Newton with tide and doubles ([\d.]+)", ("\n" + x)).groups() for x in t]; m = [re.search(r"\n" + re.escape(k) + r": \d+ clusters.*?read ([\d.]+), Newton ([\d.]+), Newton with tide and doubles ([\d.]+)", "\n" + x).groups() for x in t]
    row(f"middle speed asked, {n} ({m[0][0]} km/s is read)", *[x[2] + " km/s" for x in m])
    for ft in ("canonical", "alt"): row(f"B, {n}, {ft} (0 as asked, 1 the law)", *[pm(d[k][ft]["B"], d[k][ft]["e"]) for d in f]); word(f"WORD 3, {n}, {ft}", *[w3(d[k][ft]["B"], d[k][ft]["e"]) for d in f])
A = "ALL SMALL OLD"; riv = ("Newton x number", "Newton and a steady speed", "law with smaller a0")
w4 = lambda d: (lambda x: "THE TIDE'S" if x <= -5 else "NOT THE TIDE'S" if x >= 5 else "CANNOT TELL")(max(d[A]["lnL"][n][0] for n in riv)); word("WORD 4, whose pattern", *[w4(d) for d in f])
for ft in ("canonical", "alt"): word(f"WORD 5, the law from the speeds, {ft}", *["RULED OUT" if all(d[k][ft]["B"] <= .97 - 3 * d[k][ft]["e"] for k in S) else "CANNOT TELL" for d in f])
def frag(d):
    o = []
    for k, v in d.items():
        if k.startswith("*"):
            for ft, (B, s) in zip(("canonical", "alt"), v[1:]):
                e = math.sqrt(max(d[A][ft]["e"] ** 2 - d[A][ft]["d"] ** 2, 0) + s * s)
                if w3(B, e) != w3(d[A][ft]["B"], d[A][ft]["e"]) or B > .97 - 3 * e: o.append(k[2:] + ", " + ft)
    return "yes: " + "; ".join(o) if o else "no"
word("FRAGILE", *[frag(d) for d in f])
# ---------------------------------------------------------------- the shapes, words as printed by the program that read them
print("TID2, THE SHAPES, first program (1,693 clusters)"); f = get(2, "tid2_read.json"); t = get(2, "tid2_read.out"); c = [d["canonical"] for d in f]
row("F, nothing free (0 the law, 1 Newton)", *[pm(*d["F"][:2]) for d in c]); row("F, a constant free", *[pm(*d["F"][2:4]) for d in c]); row("the constant", *[pm(*d["F"][4:6], 3) for d in c]); row("range over the changes, with twice the errors", *["%.2f to %.2f" % tuple(d["range"]) for d in c]); row("mean shape read (asked by Newton, by the law)", *["%.3f (%.3f, %.3f)" % (d["Q"][0], d["Q"][2], d["Q"][3]) for d in c]); row("outer less inner ring (asked)", *["%.3f (%.3f, %.3f)" % (d["ring"][0], d["ring"][2], d["ring"][3]) for d in c])
for k in ("few stars",): row("  row " + k + ", a constant free", *[pm(*d["splits"][k][2:4]) for d in f])
for k in ("table", "the other way of losing stars"): row("  row " + k + ", a constant free", *[pm(*d["more"][k][2:4]) for d in c])
for k, n in (("A", "WORD 1, who shapes them"), ("B", "WORD 2, as much as asked"), ("C", "WORD 3, the tide's pattern")): word(n + ", canonical", *[d[k] for d in c])
for k, n in (("A", "WORD 1, who shapes them"), ("C", "WORD 3, the tide's pattern")): word(n + ", alt", *[d["alt"][k] for d in f])
word("FRAGILE by", *["; ".join(sorted(d["fragile"])) for d in f])
f = get(2, "tid2_common.out"); g = [re.search(r"first , each cluster's own list\s+(\S+) \+- (\S+)\s+(\S+) \+- (\S+)", x).groups() for x in f]; row("later look: F with a free share of the common flattening", *[f"{x[2]} +- {x[3]}" for x in g])
# ---------------------------------------------------------------- the hearts
print("TID3, THE HEARTS, first program (2,360 clusters)"); f = get(3, "tid3_read.json")
for k, n in (("cb", "AQUAL, canonical, born in balance"), ("cr", "AQUAL, canonical, born round"), ("ab", "AQUAL, alt, born in balance"), ("qb", "QUMOND, canonical")): row("U, " + n + " (0 Newton, 1 MOND)", *[pm(*d[k]["K"][:2]) for d in f])
row("heart, mean of cos 2a read (asked by Newton, by MOND)", *["%.3f (%.3f, %.3f to %.3f)" % (d["mean heart"][0], d["mean heart"][2], min(d["mean heart"][3:7]), max(d["mean heart"][3:7])) for d in f]); row("middle ring (asked)", *["%.3f (%.3f, %.3f to %.3f)" % (d["mean middle ring"][0], d["mean middle ring"][2], min(d["mean middle ring"][3:7]), max(d["mean middle ring"][3:7])) for d in f])
word("WORD 1, does the outside pull stretch them", *[d["words"][0] for d in f]); word("WORD 2, Newton's side", *[d["words"][1] for d in f]); word("FRAGILE by", *["; ".join(d["fragile"]) or "nothing" for d in f])
print("\nWORDS THAT CHANGED: " + ("; ".join(bad) if bad else "none")); raise SystemExit(1 if bad else 0)
