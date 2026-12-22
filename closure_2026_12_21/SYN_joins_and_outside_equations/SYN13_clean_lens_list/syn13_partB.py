#!/usr/bin/env python3
"""SYN13 Part B (criteria section 3, CANDIDATES.md): G11a on Brouwer et al.'s 48 points with the neighbour term recounted from the full pool. KRR1's grade() is executed from its source.
    python3 -B syn13_partB.py            -> syn13_partB.out / .json
    python3 -B syn13_partB.py --mutate   -> syn13_partB_MUTATE.out / .json, exits 1 (blank masses x 30; then form B's own recounted curve planted as the data)
Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np; from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); X = os.path.join(REPO, "_external_data", "syn13"); MUT = "--mutate" in sys.argv; STEM = "syn13_partB" + ("_MUTATE" if MUT else "")
OUT = []; RES = dict(lane="SYN13", part="B", mutate=MUT, words={}, controls={}, rows={}); say = lambda s: (print(s, flush=True), OUT.append(s)); FOOTS = ("canonical", "alt"); LINE = 73.68
M = {}; [M.update({k: a[k] for k in a.files}) for a in (np.load(os.path.join(X, f"model_B_{v}.npz")) for v in "cmp")]
k = open(os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")).read(); N = dict(np=np, math=math, CHI2=CHI2, RR=M["RR"], COV=M["COV"], DD=M["dvec"].reshape(4, 15), LOG=[])
exec(k[k.index("GR_IDX = np.where"):k.index("P(f\"KRR1. B21 Fig-3")].replace("RR = RD[0]; ", ""), N); exec(k[k.index("dvec = DD.reshape(60)"):k.index("# ---------------- projection machinery")], N); grade, GR = N["grade"], list(N["GROUPS"])
row = lambda g: " ".join(f"{q} {g[q]['logA'] if g[q]['logA'] is not None else float('nan'):+.3f} ({g[q]['nsig']:+.1f})" for q in GR) + f" | chi2 {g['chi2']:.2f}"
def ctl(n, ok, t): RES["controls"][n] = bool(ok); say(f"  {'PASS' if ok else 'FAIL'} {n}: {t}")
w3 = lambda c, f: "PASSES" if c["pass_"] else "NOT DECIDED" if f["pass_"] else "FAILS"
say(f"SYN13 Part B{' MUTATE' if MUT else ''}. log10(data / model) per group with sigma; line {LINE} on 48 points."); say("Controls")
for m, p, ref, tol in (("B", "old_W10", (199.11175882823207, 195.8266541520), 1e-6), ("B", "old_HF", (319.0076962027, 316.8995892535), 1e-6), ("LAW", "old_W10", (127.03, 95.08), .02)):
    for f, r in zip(FOOTS, ref): x = grade(M[f"{m}|c|{p}|ex230|{f}"])["chi2"]; ctl(f"stored {m} {p} [{f}]", abs(x - r) <= tol, f"{x:.6f} against {r}")
cj = json.load(open(os.path.join(HERE, "syn13_count_main.json"))); ctl("stored counts exact", cj["old:W10"]["exact"] and cj["old:HF"]["exact"], "iso1_nb_iso.npz and sls1_nb.npz, every array")
NEW = "x30_W10" if MUT else "fill_W10"
say("Neighbour baryons per lens, excess over background, by mass bin (Msun of the 4 bins)"); [say(f"  {q[5:]}: " + ", ".join(f"{z:+.2e}" for z in M[q])) for q in M if q.startswith("mass|")]
for f in FOOTS:
    say(f"\n===== {f}"); T = RES["rows"][f] = {}
    def go(tag, key, d=None): g = grade(M[key], d); T[tag] = {**{q: [g[q]["logA"], g[q]["nsig"]] for q in GR}, "chi2": g["chi2"], "p": g["p"]}; say(f"  {tag:46s} {row(g)}"); return g
    a = go("form B, stored counts", f"B|c|old_W10|ex230|{f}"); b = go("form B, recounted" + (" (blank masses x 30)" if MUT else ""), f"B|c|{NEW}|ex230|{f}"); go("law alone, stored counts", f"LAW|c|old_W10|ex230|{f}"); lw = go("law alone, recounted", f"LAW|c|{NEW}|ex230|{f}")
    sh = {q: b[q]["logA"] - a[q]["logA"] for q in GR if b[q]["logA"] is not None}; big = max(sh, key=lambda q: abs(sh[q])); T["shift"] = sh; say("  shift by group " + ", ".join(f"{q} {z:+.4f}" for q, z in sh.items()) + f"; largest {big} {sh[big]:+.4f} dex")
    W = {}
    for v in ("c",) if MUT else "cmp": o, n = (w3(grade(M[f"B|{v}|{p}|ex230|{f}"]), grade(M[f"B|{v}|{p}|ex230|{f}|FAV"])) for p in ("old_W10", NEW)); W[v] = (o, n); say(f"  variant {v}: {o} -> {n}; CENTRAL chi2 {grade(M[f'B|{v}|{NEW}|ex230|{f}'])['chi2']:.2f}, favourable {grade(M[f'B|{v}|{NEW}|ex230|{f}|FAV'])['chi2']:.2f} {M[f'B|{v}|{NEW}|ex230|{f}|favch']}")
    word = lambda x: "NO VERDICT" if not all(RES["controls"].values()) else "WORD WOULD CHANGE" if x <= LINE else "WORD HOLDS" if all(o == n for o, n in W.values()) else "NO VERDICT (a case the criteria do not name: chi2 above the line, a variant's word moved)"
    RES["words"][f] = word(b["chi2"])
    if MUT:
        say(f"  word with blank masses x 30: {RES['words'][f]}"); g = grade(M[f"B|c|fill_W10|ex230|{f}"], M[f"B|c|fill_W10|ex230|{f}"]); RES["words"][f] = word(g["chi2"]); say(f"  plant, form B's recounted curve as the data: chi2 {g['chi2']:.2f} -> {RES['words'][f]}")
    else:
        say("  information"); go("host-free lenses' counts, stored (SLS1)", f"B|c|old_HF|ex230|{f}"); go("host-free lenses' counts, recounted", f"B|c|fill_HF|ex230|{f}"); go("window 460 Mpc, stored pool", f"B|c|old_W10|ex460|{f}"); go("window 460 Mpc, recounted", f"B|c|fill_W10|ex460|{f}"); go("recounted without blanks above log M* 11.5", f"B|c|cap115_W10|ex230|{f}"); go("law alone, 460 Mpc, recounted", f"LAW|c|fill_W10|ex460|{f}")
        z = [grade(M[f"B|c|rand{i}_W10|ex230|{f}"]) for i in range(8)]; pl = {q: np.array([g[q]["logA"] - a[q]["logA"] for g in z]) for q in GR}; c = np.array([g["chi2"] for g in z]); T["plant"] = {q: [t.mean(), t.std(ddof=1)] for q, t in pl.items()}
        ok = all(abs(t.mean()) <= max(.005, 3 * t.std(ddof=1) / 8 ** .5) for t in pl.values()); ctl(f"plant, blanks at random places [{f}]", ok, "mean shift (scatter) " + ", ".join(f"{q} {t.mean():+.4f} ({t.std(ddof=1):.4f})" for q, t in pl.items()) + f"; chi2 {c.mean():.1f} +- {c.std(ddof=1):.1f}"); RES["words"][f] = word(b["chi2"])
    say(f"  PART B WORD [{f}]: {RES['words'][f]}")
say("\nInformation only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n")
if MUT: sys.exit(1 if all(w == "WORD WOULD CHANGE" for w in RES["words"].values()) else 0)
sys.exit(0 if all(RES["controls"].values()) else 2)
