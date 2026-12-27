"""TID3, after the reading (no vote): more made-up skies, to know better how far the real sky lies from Newton's and from MOND's skies by THEIR scatter. The same program (tid3_read.py, untouched), new seeds, four kinds of MOND and two of Newton, half of them with a mix of the ways in which lists lose stars.
python3 -B -W ignore tid3_more_skies.py run <part> <parts> -> _external_data/tid3/more/*.json ; python3 -B -W ignore tid3_more_skies.py table -> tid3_more_skies.out, tid3_more_skies.json"""
import time; from tid3_read import *
MORE = os.path.join(BIG3, "more"); os.makedirs(MORE, exist_ok=True); JOBS = [(k + m, 100 + s) for s in range(1, 9) for k in ("cb", "newton", "cr", "nb", "ab", "qb") for m in ("", "-mix")]
if sys.argv[1] == "run":
    w, W = int(sys.argv[2]), int(sys.argv[3]); c, m = clusters(); H = radii(m)
    for lab, s in JOBS[w::W]:
        f = os.path.join(MORE, "%s_%d.json" % (lab, s)); t0 = time.time()
        if os.path.exists(f): continue
        R = main(made(c, H, lab, s), c, m, H, lambda x: None, clip=True, B=100)[0]; json.dump(dict(words=R["words"], **{t: {q: R[t][q] for q in "KBHC"} for t in NAMES}), open(f, "w")); print(lab, s, " ".join("%s %+.2f" % (t, R[t]["K"][0]) for t in NAMES), R["words"][0], "%.0f s" % (time.time() - t0), flush=True)
else:
    import glob; OUT, J = [], {}; say = lambda s: (print(s), OUT.append(s)); RD = json.load(open(os.path.join(HERE3, "tid3_read.json"))); S = {"Newton": [], "MOND": []}
    for f in sorted(glob.glob(os.path.join(MORE, "*.json"))): S["Newton" if os.path.basename(f).startswith(("nb", "newton")) else "MOND"].append((os.path.basename(f)[:-5], json.load(open(f))))
    say("more made-up skies, new seeds: %d of Newton, %d of MOND; the real sky among them" % (len(S["Newton"]), len(S["MOND"])))
    for q, nm in (("K", "the fit that votes"), ("B", "the guard"), ("H", "the heart alone"), ("C", "both rings, nothing free")):
        for t in ("cb", "cr", "ab", "qb"):
            a, b = (np.array([x[1][t][q][0] for x in S[w]]) for w in ("Newton", "MOND")); r = RD[t][q][0]; J.setdefault(q, {})[t] = v = [r, a.mean(), a.std(ddof=1), b.mean(), b.std(ddof=1), (r - a.mean()) / a.std(ddof=1), (b.mean() - r) / b.std(ddof=1), (r - a.mean()) / (b.mean() - a.mean()), int((a > r).sum()), int((b < r).sum()), float(b.min()), float(a.max())]
            say("   %-24s %s: real %+.2f; Newton's %+.2f, scatter %.2f; MOND's %+.2f, scatter %.2f; real sky %.1f scatters above Newton's, %.1f below MOND's, %.2f of the way; Newton's skies above it %d, MOND's below it %d; lowest of MOND %+.2f, highest of Newton %+.2f" % (nm, t, *v))
    for w in S: x = [s[1]["words"][0] for s in S[w]]; J[w + " words"] = {k: x.count(k) for k in ("STRETCHED", "CANNOT TELL", "NOT STRETCHED")}; say("   words in skies of %s: %s" % (w, J[w + " words"]))
    kinds = {k: [s[1] for s in S["MOND"] if s[0].startswith(k)] for k in ("cb", "cr", "ab", "qb")}; say("   each kind of MOND sky asked with its own clusters: " + "; ".join("%s %+.2f, scatter %.2f (%d skies, lowest %+.2f)" % (k, np.mean([x[k]["K"][0] for x in v]), np.std([x[k]["K"][0] for x in v], ddof=1), len(v), min(x[k]["K"][0] for x in v)) for k, v in kinds.items() if len(v) > 1))
    for q, nm in (("K", "the fit that votes"), ("B", "the guard"), ("C", "both rings, nothing free")):
        for k, v in kinds.items():
            if len(v) > 1: x = np.array([y[k][q][0] for y in v]); r = RD[k][q][0]; J.setdefault("own " + q, {})[k] = o = [r, x.mean(), x.std(ddof=1), (x.mean() - r) / x.std(ddof=1), float(x.min()), len(x)]; say("   %-24s %s skies read with their own clusters: %+.2f, scatter %.2f; the real sky %+.2f lies %.1f scatters below; lowest %+.2f of %d" % (nm, k, o[1], o[2], r, o[3], o[4], o[5]))
    J["n"] = [len(S["Newton"]), len(S["MOND"])]; open(os.path.join(HERE3, "tid3_more_skies.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_more_skies.json"), "w"), indent=1)
