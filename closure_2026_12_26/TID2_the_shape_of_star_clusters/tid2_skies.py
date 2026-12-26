"""TID2: what the reading program says of whole made-up skies (tid2_read.py fake <kind> <number>), one line each. python3 -B tid2_skies.py -> tid2_skies.out. No real shape."""
import glob, json, os
H = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(H, "..", "..", "_external_data", "tid2"); out = []; say = lambda s: (print(s), out.append(s)); D = {}
for f in sorted(glob.glob(os.path.join(B, "fake_*_1[1-9].json"))): D.setdefault(os.path.basename(f)[5:-8], []).append(json.load(open(f)))
W = dict([("tide", "Newton and the tide; lists lose stars far out"), ("tide-edge", "Newton and the tide; lists lose the thin edge"), ("law", "the galaxies' law; far out"), ("law-edge", "the galaxies' law; the thin edge"), ("flat", "the galaxies' law inside clusters born flat; far out"), ("flat-edge", "the same; the thin edge"), ("half", "twice Newton's pull; far out")])
for k, t in W.items():
    say("%s (%d skies)" % (t, len(D.get(k, []))))
    for r in D.get(k, []): say("   F %6.3f +- %.3f, constant free %6.3f +- %.3f (constant %+.3f +- %.3f) | mean Q %.4f +- %.4f asked %.4f, law %.4f | outer less inner %.3f +- %.3f asked %.3f, law %.3f | direction %+.4f +- %.4f asked %.4f, law %.4f | tilt %+.4f +- %.4f | %s; %s" % (*r["F"], *r["Q"], *r["ring"], *r["direction"], *r["T"], r["A"], r["C"]))
for k in W:
    v = D.get(k, []); say("%-10s F %.2f to %.2f; constant free %.2f to %.2f; words %s" % (k, min(r["F"][0] for r in v), max(r["F"][0] for r in v), min(r["F"][2] for r in v), max(r["F"][2] for r in v), sorted(set(r["A"] for r in v)))) if v else None
open(os.path.join(H, "tid2_skies.out"), "w").write("\n".join(out) + "\n")
