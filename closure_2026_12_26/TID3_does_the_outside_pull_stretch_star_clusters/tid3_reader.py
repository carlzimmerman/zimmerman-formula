"""TID3, after the reading (no vote): what the second independent reader of the paper asked. 1. How far does the real sky lie from the made-up skies of Newton and of MOND, by THEIR scatter and not by the error of the fit? 2. The clusters heavier than any made-up one. 3. The fit in which nothing is free. 4. Hearts with the squeeze averaged over each cluster's swing through the disc (TID2's tid2_swing.py).
python3 -B -W ignore tid3_reader.py -> tid3_reader.out, tid3_reader.json"""
import re; from tid3_read import *
OUT, J = [], {}; say = lambda s: (print(s, flush=True), OUT.append(s))
RD = json.load(open(os.path.join(HERE3, "tid3_read.json"))); lib = RD["library"]; txt = open(os.path.join(HERE3, "tid3_read.out")).read(); real = {}
for t, l in zip(("cb", "cr", "ab", "qb"), [x for x in txt.splitlines() if " U " in x and "(K, the vote" in x]): real[t] = dict(zip("KBHAC", [tuple(map(float, x)) for x in re.findall(r"([+-][\d.]+) \+- ([\d.]+) \((?:K|B|H|A|C)", l)]))
sky = {"Newton": [], "MOND": []}
for l in open(os.path.join(HERE3, "tid3_skies.out")):
    v = re.findall(r"(cb|cr|ab|qb) K ([+-][\d.]+) \+- [\d.]+, B ([+-][\d.]+) \+- [\d.]+, H ([+-][\d.]+)", l)
    if len(v) == 4: sky["Newton" if l.startswith(("nb", "newton")) else "MOND"].append({t: dict(K=float(k), B=float(b), H=float(h)) for t, k, b, h in v} | {"word": l.split("|")[-1].split(";")[0].strip()})
say("1. THE REAL SKY AMONG THE MADE-UP SKIES (%d of Newton, %d of MOND)" % (len(sky["Newton"]), len(sky["MOND"])))
for f, nm in (("K", "the fit that votes"), ("B", "the guard"), ("H", "the heart alone")):
    for t in ("cb", "cr", "ab", "qb"):
        a, b = (np.array([s[t][f] for s in sky[w]]) for w in ("Newton", "MOND")); r = real[t][f][0]; J.setdefault(f, {})[t] = [r, a.mean(), a.std(ddof=1), b.mean(), b.std(ddof=1), (r - a.mean()) / a.std(ddof=1), (b.mean() - r) / b.std(ddof=1), (r - a.mean()) / (b.mean() - a.mean()), int((a > r).sum()), int((b < r).sum())]
        say("   %-18s %s: real %+.2f; Newton's skies %+.2f, scatter %.2f; MOND's %+.2f, scatter %.2f; the real sky lies %.1f scatters above Newton's and %.1f below MOND's, %.2f of the way; Newton's skies above it %d, MOND's below it %d" % (nm, t, *J[f][t]))
w = [s["word"] for s in sky["MOND"]]; J["MOND words"] = {a: w.count(a) for a in ("STRETCHED", "CANNOT TELL", "NOT STRETCHED")}; w = [s["word"] for s in sky["Newton"]]; J["Newton words"] = {a: w.count(a) for a in ("STRETCHED", "CANNOT TELL", "NOT STRETCHED")}; say("   words: MOND's skies %s; Newton's skies %s" % (J["MOND words"], J["Newton words"]))
c, m = clusters(); H = radii(m); Rk = 1e3 * c.Rgal.values; n = rings(H, c); O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]
def asks(d):
    T = lambda a: askedof(a, d, H); N1, N2 = T("base"), T("Mnb"); N = .5 * (N1 + N2); sc = {a: (stretch(A0S[a], Rk) / stretch(A0S[a], R0_))[:, None] for a in "ca"}; return N, N + T("heavier") - N1, N + T("edge") - N1, {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}
def U(q, A, B=200): N, P, E, M = A; k = q & np.isfinite(O[:, 0]) & np.all([np.isfinite(a[:, 0]) for a in (N, P, E, *M.values())], 0); return {t: total(fits(O, N, M[t], P, E, n, k, B=B), lib) for t in ("cb", "cr", "ab")}, k
show = lambda r: "; ".join("%s K %+.2f +- %.2f, B %+.2f +- %.2f, heart alone %+.2f +- %.2f" % (t, *r[t]["K"][:2], *r[t]["B"][:2], *r[t]["H"]) for t in r); A = asks(c); al = np.ones(len(c), bool); top = 2200.; hv = c.M.values > top
say("2. HEAVY CLUSTERS: %d weigh more than %.0f suns, up to %.0f; they hold %.0f per cent of the stars in hearts" % (hv.sum(), top, c.M.max(), 100 * n[hv, 0].sum() / n[:, 0].sum()))
for lab, q in (("all", al), ("without the heavy ones", ~hv), ("the heavy ones alone", hv)):
    r, k = U(q, A); h = mean(O[k, 4], .5 / np.maximum(n[k, 0], 1), also=(A[0][k, 4], A[3]["cb"][k, 4])); J[lab] = [r, [float(x[0]) for x in h], int(k.sum())]; say("   %-24s %4d clusters: heart %.4f +- %.4f (Newton %.4f, MOND %.4f); %s" % (lab, k.sum(), *[x[0] for x in h], show(r)))
say("3. NOTHING FREE in heart and middle ring together (fit C): " + "; ".join("%s %+.2f +- %.2f" % (t, *real[t]["C"]) for t in real)); J["C"] = {t: real[t]["C"] for t in real}
z = np.load(os.path.join(BIG2, "swing.npz")); assert (z["id"] == c.id.values).all(); say("4. THE SQUEEZE AVERAGED OVER THE SWING")
for a, lab in (("m20", "memory of 20 million years"), ("m40", "memory of 40 million years"), ("even", "evenly over the last 170")): r, k = U(al, asks(c.assign(sq=z[a]))); J[lab] = r; say("   %-28s %s" % (lab, show(r)))
open(os.path.join(HERE3, "tid3_reader.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_reader.json"), "w"), indent=1, default=float)
