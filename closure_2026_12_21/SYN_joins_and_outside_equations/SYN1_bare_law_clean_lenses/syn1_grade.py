#!/usr/bin/env python3
"""SYN1 step 2 (CANDIDATES.md, committed alone first): form B, the bare law, capped cold and the light halo on (a) KiDS as graded in G11a,
(b) KiDS with NWT12's photo-z LEAK, (c) Li et al.'s 1-Mpc sample at the review's corrected masses, (c0) the same without the early-type +0.15.
    nice -n 10 python3 -I -B syn1_grade.py            -> syn1_grade.out / .json    (needs cache/arms.npz from syn1_build.py)
    nice -n 10 python3 -I -B syn1_grade.py --mutate   -> syn1_grade_MUTATE.*        (the law's part x 0.5; does not move (c), DEPARTURES D2)
    nice -n 10 python3 -I -B syn1_grade.py --plant    -> syn1_grade_MUTATE_plant.*, exits 1  (the law's own curve as the data of (c))
NWT12's nwt12_grade.py is executed read-only up to its controls. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark
energy is a gravitating field component. Adopts nothing; moves no gate word."""
import contextlib, io, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); PLANT = "--plant" in sys.argv; MUT = "--mutate" in sys.argv or PLANT; STEM = "syn1_grade" + ("_MUTATE_plant" if PLANT else "_MUTATE" if MUT else "")
GF = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT12_lens_samples/nwt12_grade.py"); s = open(GF).read(); N = {"__file__": GF, "__name__": "g"}; sys.argv = [GF]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("# ---------------- controls\n")], GF, "exec"), N)
import numpy as np
from scipy.stats import chi2 as CHI2
M, POP, FOOTS, GN, GS, GK, ALLS, ALLK, OPS, tab, amps, c2 = (N[k] for k in ("M", "POP", "FOOTS", "GN", "GS", "GK", "ALLS", "ALLK", "OPS", "tab", "amps", "c2"))
AR = np.load(os.path.join(HERE, "cache", "arms.npz")); AR = {k: AR[k] for k in AR.files}; OUT = []; OKS = []; RES = dict(lane="SYN1", mutate=MUT, words={}, main={}, side={})
def P(x=""): OUT.append(str(x)); print(x, flush=True)
def ctl(n, ok, m): OKS.append(bool(ok)); P(f"  {'PASS' if ok else 'FAIL'} {n}: {m}")
for f in FOOTS:
    for k in [k.split("|")[1] for k in AR if k.startswith("T|") and k.endswith("|" + f)]: M[f"B_{k}|{f}"] = AR[f"T|{k}|{f}"]; M[f"BH_{k}|{f}"] = AR[f"H|{k}|{f}"]
key = lambda nm, f: f if nm == "B" else f"{nm}|{f}"
lm = POP["r1_lm"].astype(float); q = POP["r1_q"].astype(bool); dA = POP["r1_dA"].astype(float); ONE = np.ones(len(lm)); b0 = np.log10(10 ** lm * (1 + 10 ** (-0.69 * lm + 6.63)))
H15 = (64 - 15 - 2) / 63; D1, C1 = N["DS1"], N["CS1"]; oL, oH = OPS[("RO", "S", False)], OPS[("RN", "S", False)]
def modS(nm, f, lg, w=ONE):                                 # LIP1's stack: 0.01 dex for the lens, 0.1 dex for the host
    X = key(nm, f); w = w / w.sum(); u, i = np.unique(np.round(lg, 2), return_inverse=True); u2, i2 = np.unique(np.round(lg, 1), return_inverse=True)
    return oL @ (np.bincount(i, weights=w) @ tab(f"B_{X}", M["LG"], u)) + 0.013 * (oH @ (np.bincount(i2, weights=w) @ tab(f"BH_{X}", M["LGH"], u2)))
def gS(m): a, c = amps(D1, m, C1, GS); x = c2(D1, m, C1, ALLS, H15); return dict(A=a, s=np.sqrt(np.diag(c)), chi2=x, p=float(CHI2.sf(x, 15)))
def modK(nm, f, nb="record"): b, a1, h, full = AR[f"K|{nm}|{f}"]; return (b + 0.013 * h + dict(record=a1, none=0 * a1, full=full)[nb]).reshape(60)
def gK(m, d, C): a, c = amps(d, m, C, GK); x = c2(d, m, C, ALLK); return dict(A=a, s=np.sqrt(np.diag(c)), chi2=x, p=float(CHI2.sf(x, 48)))
E15 = np.where(q, 0.15, 0.0); LGc = b0 - 0.010 + E15; LGc0 = b0 - 0.010
def word(r, rB, line=None):
    fit = abs(r["A"][3] - 1) <= 2 * r["s"][3] and (r["p"] >= 0.01 if line is None else r["chi2"] <= line); d = r["chi2"] - rB["chi2"]
    return "FITS" if fit else "BETTER" if d <= -9 else "WORSE" if d >= 9 else "NO BETTER"
fmt = lambda r: " ".join(f"{a:5.2f}+-{e:.2f}" for a, e in zip(r["A"], r["s"])) + f" | chi2 {r['chi2']:6.1f} p {r['p']:.1e}"
P(f"SYN1{' MUTATE (law planted as the data of (c))' if PLANT else ' MUTATE (law part x 0.5)' if MUT else ''}. Information only; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."); P("\nControls")
ctl("build controls", bool(AR["ok"]), "syn1_build.out")
dK0 = {f: N["dataK"](f, frozenset()) for f in FOOTS}; dKL = {f: N["dataK"](f, frozenset({"LEAK"})) for f in FOOTS}
for f, r in (("canonical", dict(B=199.1117588, LAW=127.03, DB=130.68, CAP100=88.79, lip=1.004, new=1.206, chi=50, leak=76.3)), ("alt", dict(B=195.8266542, LAW=95.08, DB=149.11, CAP100=80.01, lip=0.994, new=1.196, chi=39, leak=79.1))):
    for nm in ("B", "LAW", "DB", "CAP100"): v = gK(modK(nm, f), *dK0[f])["chi2"]; ctl(f"(a) {nm} [{f}]", abs(v - r[nm]) <= (1e-6 if nm == "B" else 0.02), f"{v:.4f} against {r[nm]}")
    v = gS(modS("B", f, b0 + 0.095 + E15))["A"][3]; ctl(f"LIP1 as run [{f}]", abs(v - r["lip"]) <= 1e-3, f"{v:.4f} against {r['lip']}")
    v = gS(modS("B", f, LGc)); ctl(f"review's corrected masses [{f}]", abs(v["A"][3] - r["new"]) <= 2e-3 and abs(v["chi2"] - r["chi"]) <= 3, f"A {v['A'][3]:.3f} against {r['new']}, chi2 {v['chi2']:.1f} against about {r['chi']}")
    v = gK(modK("B", f, "none"), *dKL[f])["chi2"]; ctl(f"LEAK, form B, no neighbours [{f}]", abs(v - r["leak"]) <= 0.1, f"{v:.2f} against {r['leak']}")
if not all(OKS): P("NOT EVALUABLE: a control fails"); open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(2)
NAMES = {"B": "form B", "LAW": "law alone", "CAP60": "law + cap 60", "CAP100": "law + cap 100", "DB": "law + light halo"}; src = lambda nm: "HALF" if MUT and not PLANT and nm == "LAW" else nm
P("\nA = data / model at 0.08-0.13, 0.15-0.25, 0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc. Light halo: cold sized on today's baryons, a lower bound on the cold part.")
for f in FOOTS:
    P(f"\n===== {f}"); R = RES["main"][f] = {}
    if PLANT: D1 = modS("LAW", f, LGc)                         # DEPARTURES D2: the law's own curve planted as Li et al.'s data
    for t, d in (("a", "KiDS as graded in G11a, 48 points, line 73.68"), ("b", "KiDS minus the photo-z leak, its error added"), ("c", "Li et al. 1-Mpc, corrected masses, early types +0.15, 15 points"), ("c0", "Li et al., the same without the +0.15")):
        P(f" ({t}) {d}"); R[t] = {}
        for nm in NAMES: R[t][nm] = r = gK(modK(src(nm), f), *(dK0 if t == "a" else dKL)[f]) if t in "ab" else gS(modS(src(nm), f, LGc if t == "c" else LGc0)); r["word"] = "" if nm == "B" else word(r, R[t]["B"], 73.68 if t in "ab" else None); P(f"   {NAMES[nm]:17s} {fmt(r)}  {r['word']}")
    RES["words"][f] = {t: "LAW ALONE " + R[t]["LAW"]["word"] for t in ("c", "b", "c0", "a")}
    P(f"SYN1 WORD [{f}], Li et al. (c): {RES['words'][f]['c']}\nSYN1 SECOND WORD [{f}], KiDS with the leak (b): {RES['words'][f]['b']}")
if not MUT:
    for f in FOOTS:
        P(f"\n===== {f}: attempts to break it"); S = RES["side"][f] = {}
        P(" Li et al., law alone against form B, other masses and weights")
        gm = np.interp(lm, np.arange(9.55, 11.7, .3), [.130, .067, .025, -.004, -.024, -.022, -.065, -.143]); g69 = lambda sh: np.log10(10 ** (lm + sh) + 10 ** lm * 10 ** (-.69 * lm + 6.63)); l2 = lm - 0.105
        for tag, lg, w in (("A1 shift by type", b0 + np.where(q, .167, -.048), ONE), ("A2 shift by mass", b0 + gm + E15, ONE), ("A3 gas held", g69(-.010 + E15), ONE), ("NWT12's gas rule", l2 + np.log10(1 + 10 ** (-0.69 * l2 + 6.63)) + 0.095 + E15, ONE), ("weights D_l^2", LGc, dA ** 2), (f"weights D_l^{N['PW']:.2f}", LGc, dA ** N["PW"]), ("LIP1's old +0.095", b0 + 0.095 + E15, ONE)):
            rb, rl, rd = (gS(modS(nm, f, lg, w)) for nm in ("B", "LAW", "DB")); S[tag] = dict(B=rb, LAW=rl, DB=rd, word=word(rl, rb)); P(f"   {tag:20s} form B  {fmt(rb)}\n   {'':20s} law     {fmt(rl)}  {word(rl, rb)}\n   {'':20s} light h {fmt(rd)}  {word(rd, rb)}")
        P(f" The law in an external field (EFG1; the record's stand-in is {AR['g_web'][FOOTS.index(f)]:.4f} a0) and cut at a radius")
        for nm in ("FIELD0.003", "FIELD0.005", "FIELDweb", "FIELD0.03", "FIELD0.05", "CUT3", "CUT10", "CUT30"):
            r = gS(modS(nm, f, LGc)); r0 = gS(modS(nm, f, LGc0)); rk = gK(modK(nm, f), *dKL[f]); S[nm] = dict(c=r, c0=r0, b=rk, word_c=word(r, RES["main"][f]["c"]["B"]), word_b=word(rk, RES["main"][f]["b"]["B"], 73.68)); P(f"   {nm:10s} (c) {fmt(r)}  {S[nm]['word_c']}\n   {'':10s} (c0) {fmt(r0)}  {word(r0, RES['main'][f]['c0']['B'])}\n   {'':10s} (b) {fmt(rk)}  {S[nm]['word_b']}")
        P(" KiDS neighbour bookkeeping (record: baryons only inside form B's turnaround radius, full halo outside)")
        for nm in ("B", "LAW", "FIELDweb"):
            for nb in ("none", "record", "full"): ra, rb = gK(modK(nm, f, nb), *dK0[f]), gK(modK(nm, f, nb), *dKL[f]); S[f"nb {nm} {nb}"] = dict(a=ra, b=rb); P(f"   {nm:8s} {nb:6s} (a) {fmt(ra)}\n   {'':15s} (b) {fmt(rb)}")
        P(" Rough size of the missing neighbour term on Li et al.: KiDS's term at Li et al.'s mass mix, added to the model")
        mf = N["mixf"](frozenset())
        for nm in ("B", "LAW", "DB"):
            for nb, j in (("record", 1), ("full", 3)):
                if nm == "DB" and nb == "full": continue
                a1 = np.interp(np.log(N["RS"]), np.log(N["RK"]), mf @ AR[f"K|{nm}|{f}"][j]); r = gS(modS(nm, f, LGc) + a1); S[f"nbS {nm} {nb}"] = r; P(f"   {nm:4s} {nb:6s} {fmt(r)}")
        P(" One free mass shift per model on Li et al. (FITTED, information): shift relative to (c), least chi2 on 15 points less one")
        for nm in list(NAMES) + ["FIELDweb"]:
            g = np.round(np.arange(-0.30, 0.601, 0.02), 2); x = [gS(modS(nm, f, LGc + d))["chi2"] for d in g]; i = int(np.argmin(x)); r = gS(modS(nm, f, LGc + g[i])); in1 = g[np.array(x) <= x[i] + 1]; S[f"free {nm}"] = dict(r, shift=g[i], lo=in1[0], hi=in1[-1], p14=float(CHI2.sf(x[i], 14))); P(f"   {NAMES.get(nm, 'law in web field'):17s} shift {g[i]:+.2f} ({in1[0]:+.2f} to {in1[-1]:+.2f}) {fmt(r)}")
        P(" LEAK's shift without its error, on KiDS"); C0 = N["COVK"]
        for nm in NAMES: r = gK(modK(nm, f), N["DK"] - N["DLEAK"], C0); S[f"leak0 {nm}"] = r; P(f"   {NAMES[nm]:17s} {fmt(r)}")
json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); code = 0
if MUT: ref = json.load(open(os.path.join(HERE, "syn1_grade.json")))["words"]; P(f"\nMUTATE: words changed " + str({f: {t: ref[f][t] != RES['words'][f][t] for t in ('c', 'b')} for f in FOOTS})); code = 1 if any(ref[f]["c"] != RES["words"][f]["c"] for f in FOOTS) else 0
open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
