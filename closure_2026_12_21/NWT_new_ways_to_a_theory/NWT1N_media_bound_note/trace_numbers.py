#!/usr/bin/env python3
"""NWT1N: tie every number in media_response_bound_2026.tex to the output it came from. Run from any folder; ~1 s.

1. Every \\V{key}{printed} must be its source value, rounded to the precision printed. Sources: the lane's nwt1.json, the reviewer's
   review_check.out and this folder's nwt1n_check.json/.out. Where a number has two sources, this folder's own solution decides the
   rounding, and the lane must agree: to 3 per cent in Table 1 and the satellite factors, elsewhere to 1.5 units of the last digit.
   "At least" values are rounded down, "about" values to the step given in DOWN, ABOUT and ROUND below.
2. numbers_fixed.tsv lists every place in the title block and the text that prints a number, in reading order: the traced numbers,
   displays, formulas, number words (two, half, ...), cross references and citations, each with the reason why it needs no computed
   source. The text must match that list exactly, so nothing can change, go, come or trade places unnoticed. The inputs among them
   (grid, probe, satellite) are also tied to the data. "--list" prints what the text holds, for making the list anew.
   trace_every_digit.py tests all this. (Earlier versions let whole classes through; a reviewer changed two inputs, traded two
   formulas and turned 3,000 into 0,000, and they did not notice.)
3. The Lean logs must say what section 7 says: certificate exit 0, standard axioms only; twin: each altered statement fails,
   and no unaltered one does.
NWT1N_MUTATE=1 changes one digit of five printed numbers and two inputs, turns 3,000 into 0,000, adds a stray number, lets two traced
numbers and two formulas trade places, points one reference at another formula, and hides one twin error: all must be caught.
"""
import difflib, json, math, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(H, "..", "NWT1_response_bound"); REV = os.path.join(H, "..", "NWT1R_blind_review")
MUT = os.environ.get("NWT1N_MUTATE") == "1"
rd = lambda *p: open(os.path.join(*p), encoding="utf-8").read()
lane, own = json.loads(rd(LANE, "nwt1.json")), json.loads(rd(H, "nwt1n_check.json"))
rev, ownout = rd(REV, "review_check.out"), rd(H, "nwt1n_check.out")
tex = rd(H, "media_response_bound_2026.tex")
if MUT:
    for a, b in (("{own_can}{2,910}", "{own_can}{2,930}"), ("{S:alt:11.5:30}{$8.3", "{S:alt:11.5:30}{$8.5"), ("{half_alt}{1,790}", "{half_alt}{1,800}"),
                 ("{sat_can_lo}{88}", "{sat_can_lo}{89}"), ("{stream_max}{0.50}", "{stream_max}{0.60}"), ("so there may be more.", "so there may be 17 more."),
                 ("at $w=100$~km", "at $w=300$~km"), ("size $1/k=1$~kpc", "size $1/k=4$~kpc"), ("{3,000}", "{0,000}"), (r"Formula \eqref{eq:K}", r"Formula \eqref{eq:avg}")):
        assert tex.count(a) == 1, a; tex = tex.replace(a, b)
    for a, b in ((r"\V{dip_can}{785}", r"\V{dip_alt}{870}"), (r"$\times10^{-11}$", r"$\times10^{-10}$")):
        assert tex.count(a) == tex.count(b) == 1; tex = tex.replace(a, "\0").replace(b, a).replace("\0", b)
lines, bad = [], []
def rec(ok, msg):
    lines.append(("ok    " if ok else "WRONG ") + msg)
    if not ok: bad.append(msg)

G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19
L0, W0, R0 = 2, 100., 30.                                  # order and speed of Table 1; radius of the two speed limits in section 4
LT = {(t["foot"], t["logM"], t["r"]): t for t in lane["table"] if t["l"] == L0 and t["w"] == W0}
OT = {(t["foot"], t["logM"], t["r"]): t for t in own["cells"] if t["w"] == W0}
assert len(LT) == 18 and all(k in OT for k in LT), (len(LT), len(OT))
vN = lambda k: math.sqrt(G * 10**k[1] * MSUN / (k[2] * KPC)) / 1e3
def table(k): return LT[k]["short_mean"], OT[k]["short"]
src, floor_ = {}, set()                                   # key -> list of source values
for k in LT:
    f, m, r = k; tag = f"{f}:{m:g}:{r:g}"
    src["S:" + tag] = [OT[k]["short"], LT[k]["short_mean"]]; src["B:" + tag] = [OT[k]["B"], LT[k]["B_halo"]]
for f, s in (("canonical", "can"), ("alt", "alt")):
    ks = [k for k in LT if k[0] == f]; mn = min(ks, key=lambda k: LT[k]["short_mean"])
    assert mn == (f, 11.5, 100.) == min(ks, key=lambda k: OT[k]["short"]), mn
    src["lane_" + s] = [LT[mn]["short_mean"]]; src["own_" + s] = [own["head"][f]["short"]]
    src["short_" + s] = [min(LT[mn]["short_mean"], OT[mn]["short"])]; src["half_" + s] = [min(LT[mn]["short_mean_eps05"], OT[mn]["short05"])]
    floor_ |= {"short_" + s, "half_" + s}
    lo, hi = [(LT[k]["wmax_halo"] / vN(k), OT[k]["wmax"] / OT[k]["vN"]) for k in ks], None
    src["vr_%s_lo" % s] = [min(x[1] for x in lo), min(x[0] for x in lo)]; src["vr_%s_hi" % s] = [max(x[1] for x in lo), max(x[0] for x in lo)]     # own solution first
    for key, m in (("wmax_hi", 11.5), ("wmax_lo", 9.4)): src.setdefault(key, []).extend([LT[(f, m, R0)]["wmax_halo"], OT[(f, m, R0)]["wmax"]])
    sl = {x[2]: x[3] for x in lane["sat"] if x[0] == f and x[1] == 30.}; so = [x for x in own["sat"] if x[0] == f and x[1] == 30.][0]
    src["sat_%s_lo" % s], src["sat_%s_hi" % s] = [so[2], sl["radial"]], [so[3], sl["transverse"]]
    src["halo_" + s] = [own["head"][f]["halo"], LT[mn]["short_mean"] / LT[mn]["B_halo"]]; assert own["head"][f]["cell"] == [mn[1], mn[2], W0]
    src["ceil_%s_lo" % s] = [200 / math.sqrt(so[3]), 200 / math.sqrt(sl["transverse"])]; src["ceil_%s_hi" % s] = [200 / math.sqrt(so[2]), 200 / math.sqrt(sl["radial"])]
rel = [LT[k]["short_mean"] / OT[k]["short"] - 1 for k in LT]          # how much higher the lane is
src["diff_lo"], src["diff_hi"] = [100 * min(rel)], [100 * max(rel)]
src["diff_B"] = [100 * max(abs(LT[k]["B_halo"] / OT[k]["B"] - 1) for k in LT)]
FB = {(x[0], x[1], x[2]): x[3][2] for x in lane["formB_share"]}; allowed = [k for k in LT if OT[k]["B"] < 1]       # x[3] is at w = 25, 50, 100, 200, 600
assert len(FB) == 18 and {k for k in LT if LT[k]["B_halo"] < 1} == set(allowed) and max(abs(FB[k]) for k in allowed) < 2
for f in ("canonical", "alt"):                            # the text gives one count "on each value of a_0": every footing must give it
    src.setdefault("nec_all", []).append(sum(k[0] == f for k in allowed)); src.setdefault("nec_fail", []).append(sum(FB[k] < 0 for k in allowed if k[0] == f))
assert len(set(src["nec_all"])) == len(set(src["nec_fail"])) == 1
src["q_lo"], src["q_hi"] = [100 * (own["qumond"][0] - 1)], [100 * (own["qumond"][1] - 1)]
src["n_lump"], src["n_mass"], src["lump_max"] = [own["lump"]["n"]], [own["lump"]["masses"]], [own["lump"]["ratio"][1]]; src["flat_K"] = [own["flat"]["K"]]
src["dip_can"], src["dip_alt"] = [own["orders"]["canonical/1"]], [own["orders"]["alt/1"]]
src["n_lean"] = [len(re.findall("depends on axioms", rd(H, "compile.txt")))]
src["tg"], src["tx"] = [own["head"]["t_grav_Gyr"]], [own["head"]["t_cross_Gyr"]]
src["mean"] = [own["mean"] * 1e27, 5.41 * .0224 * 18.7834]; src["ratio"] = [5.41]
src["a0can"], src["a0alt"] = [9.360324825], [1.131203541]
g = list(own["gyro"].values()); src["gyro_lo"], src["gyro_hi"] = [min(g)], [max(g)]
kn = {k.split()[0]: v for k, v in lane["known"].items()}
assert set(kn) == {"K1", "K1b", "K2", "K3"} and min(kn.values()) == kn["K1b"] and max(kn.values()) == kn["K2"]; src["k_sg"], src["k_pl"] = [kn["K1b"]], [kn["K2"]]
names = " | ".join(c[0] for c in own["checks"])
src["n_quad"] = [int(re.search(r"at (\d+) random \(s,h\)", names).group(1))]; src["n_osc"] = [int(re.search(r"(\d+) random sets", names).group(1))]
src["n_damp"] = [int(re.search(r"(\d+) random damped", names).group(1))]
m = re.search(r"stable cases (\d+); largest .*? = ([\d.]+)", rev); src["n_stream"], src["stream_max"] = [int(m.group(1))], [float(m.group(2))]
assert all(c[1] for c in own["checks"]) and all(c[1] for c in lane["checks"]), "a source check failed"

# a0 itself: SI, from the two footings' definitions
rho_c = 3 * (67.4e3 / 3.0856775814913673e22)**2 / (8 * math.pi * G)
for key, ol in (("a0can", .6847), ("a0alt", 1.)):
    v = .5 * 299792458. * math.sqrt(G * rho_c * ol) * (1e11 if key == "a0can" else 1e10); rec(abs(v / src[key][0] - 1) < 2e-4, f"{key}: (1/2) c sqrt(G rho_Lambda) = {v:.4f} against {src[key][0]:.4f}")

def number(p):
    p = p.strip("$").replace(",", ""); m = re.fullmatch(r"([\d.]+)(?:\\times10\^\{?(-?\d+)\}?)?", p)
    if not m: return None, None
    a, e = m.group(1), int(m.group(2) or 0); dec = len(a.split(".")[1]) if "." in a else 0
    sig = len(a.replace(".", "").lstrip("0")); unit = 10.**(e - dec)
    if dec == 0 and a.endswith("0") and len(a) > 2: unit = 10.**(e + len(a) - len(a.rstrip("0")))   # 2,900 or 110: trailing zeros are not digits
    return float(a) * 10.**e, unit
DOWN, ABOUT = {"short_can": 100, "half_can": 100, "short_alt": 100, "half_alt": 10}, {"wmax_hi": 5, "wmax_lo": 1}; ROUND = {"halo_can": 100, "halo_alt": 100}; assert set(DOWN) == floor_
used = set()
for key, p in re.findall(r"\\V\{([^}]*)\}\{((?:[^{}]|\{[^{}]*\})*)\}", tex.split(r"\begin{document}")[1]):
    used.add(key)
    if key == "grid_r":
        r = sorted({k[2] for k in LT}); rec(p == f"{r[0]:g} to {r[-1]:g}", f"grid radii {r} printed {p}"); continue
    if key == "grid_m":
        r = sorted({k[1] for k in LT}); rec(p == f"$10^{{{r[0]:g}}}$ to $10^{{{r[-1]:g}}}$", f"grid masses {r} printed {p}"); continue
    if key not in src: rec(False, f"{key}: no source"); continue
    v, u = number(p)
    if not v: rec(False, f"{key}: not a readable number: {p}"); continue
    if key in floor_: ok = v == DOWN[key] * math.floor(src[key][0] / DOWN[key])      # "at least": rounded down, to this many
    elif key in ROUND: ok = v == ROUND[key] * round(src[key][0] / ROUND[key]) and abs(src[key][1] / src[key][0] - 1) < .03
    elif key in ABOUT: ok = v == ABOUT[key] * round((min(src[key]) + max(src[key])) / 2 / ABOUT[key]) and all(abs(x / v - 1) < .03 for x in src[key])      # "about": the middle of both footings and both solutions
    elif len(src[key]) == 1: ok = abs(src[key][0] - v) <= .5000001 * u
    elif key[:2] in ("S:", "B:") or key[:4] == "sat_": ok = abs(src[key][0] - v) <= .5000001 * u and abs(src[key][1] / src[key][0] - 1) < .03
    else: ok = abs(src[key][0] - v) <= .5000001 * u and all(abs(x - v) <= 1.5 * u for x in src[key])
    rec(ok, f"{key}: printed {p}, source " + ", ".join(f"{x:.6g}" for x in src[key]))
rec(not set(src) - used, "every prepared source is used" + (": unused " + ", ".join(sorted(set(src) - used)) if set(src) - used else ""))

# 2. all other numbers
NW = re.compile(r"\b(two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|dozen|hundred|thousand|million|billion|half|third|quarter|twice|double)\b", re.I)
def places(tex):
    """What prints a number, in reading order: [kind, what stands there]. Words are given with their two neighbours."""
    b = re.sub(r"(?m)(?<!\\)%.*$", "", tex[tex.index(r"\title{"):tex.index(r"\begin{thebibliography}")]); b = re.sub(r"\\\\\[[^\]]*\]|\\setlength\{[^}]*\}\{[^}]*\}|\\vspace\{[^}]*\}", " ", b)
    vs = []; it = []; val = lambda s: re.sub(r"<V:(\d+)>", lambda m: "[%s = %s]" % vs[int(m.group(1))], s)
    b = re.sub(r"\\V\{([^}]*)\}\{((?:[^{}]|\{[^{}]*\})*)\}", lambda m: vs.append(m.groups()) or f"<V:{len(vs) - 1}>", b)
    def take(kind):
        def f(m):
            it.append((kind, " ".join(m.group(0).split()))); return f" <{len(it) - 1}> "
        return f
    b = re.sub(r"\\begin\{equation\}.*?\\end\{equation\}|\\\[.*?\\\]", take("display"), b, flags=re.S); b = re.sub(r"\\(?:label|begin|end)\{[^}]*\}", " ", b)
    b = re.sub(r"\$[^$]*\$", take("formula"), b); b = re.sub(r"\\(?:ref|eqref|cite)\{[^}]*\}", take("reference"), b); b = re.sub(r"<V:[^>]*>", take("traced"), b)
    w, out = ["", *b.split(), ""], []; show = lambda x: f"<{it[int(x[1:-1])][0]}>" if re.fullmatch(r"<\d+>", x) else x
    for a, x, c in zip(w, w[1:], w[2:]):
        if re.fullmatch(r"<\d+>", x):
            k, s = it[int(x[1:-1])]
            if k in ("reference", "traced") or re.search(r"\d|<V:", s): out.append((k, val(s)))
        elif re.search(r"\d", x) or NW.search(x): out.append(("word", f"{show(a)} {x} {show(c)}".strip()))
    return out
found = places(tex)
if "--list" in sys.argv: print("\n".join(f"{i}\t{k}\t{s}" for i, (k, s) in enumerate(found, 1))); sys.exit(0)
rows = [l.split("\t") for l in rd(H, "numbers_fixed.tsv").split("\n")[1:] if l]; fixed = [(l[1], l[2]) for l in rows]
diff = [] if found == fixed else [f"the text has {found[i1:i2]} where the list has {fixed[j1:j2]}" for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, found, fixed, autojunk=False).get_opcodes() if tag != "equal"]
rec(found == fixed and all(len(l) == 4 and l[3] for l in rows), f"the {len(found)} places that print a number are those of the fixed list, in the same order, each with its reason ({sum(k == 'traced' or '[' in s and ' = ' in s for k, s in found)} traced above)" + ("" if not diff else ". DIFFERS: " + " || ".join(diff)))

# 2b. formulas and statements in words, against this folder's own cells
C, one = own["cells"], lambda s: rec(tex.count(s) == 1, f"the text says once: {s}")
S, ms, rs = own["sat_in"], sorted({k[1] for k in LT}), sorted({k[2] for k in LT}); E = lambda m: rf"$10^{{{m:g}}}\,M_\odot$"      # the inputs, from the data
one(rf"at $w={W0:g}$~km\,s$^{{-1}}$, $l={L0}$."); one(rf"The probe is a thin shell of order $l={L0}$"); one(rf"to keep 90 per cent at {W0:g}~km\,s$^{{-1}}$ or faster")
one(f"At {R0:g}~kpc the limit is about"); one(rf"~km\,s$^{{-1}}$ for {E(ms[-1])} and about"); one(f"for {E(ms[0])}, on either value of $a_0$")
one(rf"A satellite of size $1/k={S['size_kpc']:g}$~kpc moving at {S['w']:g}~km\,s$^{{-1}}$ through a {E(S['logM'])} host at {S['r'][0]:g}~kpc needs"); assert S["r"][0] == 30. and {x[1] for x in lane["sat"]} == set(S["r"])
one(rf"least at {E(mn[1])}, {mn[2]:g}~kpc and {W0:g}~km\,s$^{{-1}}$:"); one(" & ".join([f"{m:g}" for m in ms] * 2)); got = [float(x) for x in re.findall(r"\$r=(\d+)\$[ ~]*kpc", tex)]; rec(got == rs * 2, f"the rows of Table 1 are r = {rs} kpc, twice, in this order")
rec(all(abs(LT[k]["short_mean"] / LT[k]["short_mean_eps05"] - 9 / 5) < 1e-9 for k in LT), "share kept in the lane's table: 90 per cent against half gives 9/5")
one(r"\frac{(1-\varepsilon)(\nu-1)\,w^2k^2}{8\pi G}"); one(r"\frac{(1-\varepsilon)(\nu_f-1)\,W_0^2}{8\pi G}")
rec(max(abs(.9 * (c["nu"] - 1) * (2 * c["w"] * 1e3 / (c["r"] * KPC))**2 / (8 * math.pi * G) / own["mean"] / c["short"] - 1) for c in C) < 1e-6, "all 54 cells follow the printed formula with W_0 = 2w/r and share 0.9")
one("For half the pull multiply by $5/9$"); rec(max(abs(c["short05"] / c["short"] - 5 / 9) for c in C) < 1e-12, "keep half / keep 90 per cent = 5/9 in all cells")
one("Every entry grows as $w^2$"); by = {(c["foot"], c["logM"], c["r"], c["w"]): c["short"] for c in C}
rec(max(abs(by[k + (w,)] / by[k + (100.,)] / (w / 100)**2 - 1) for k in LT for w in (200., 600.)) < 1e-12, "need grows as w^2 in all cells")
one("A dipole (one-sided) disturbance needs about a quarter as much"); rec(all(.24 < own["orders"][f + "/1"] / own["orders"][f + "/2"] < .28 for f in ("canonical", "alt")), "dipole over quadrupole: " + ", ".join(f"{own['orders'][f + '/1'] / own['orders'][f + '/2']:.3f}" for f in ("canonical", "alt")))
one("In four media with known responses (two self-gravitating gases, an electron plasma, an ideal gas)"); rec(len(kn) == 4, "the lane has four media with known responses")
one("roughly as $l^2$"); one("roughly as $1/r$ and as $M_b^{-1/2}$"); one("far slower than every band edge")
rec(any("about 1/r and M_b^(-1/2)" in c[0] and c[1] for c in own["checks"]) and any("expansion rate" in c[0] and c[1] for c in own["checks"]), "these scalings pass in nwt1n_check.py, section 14")
one("With that term P3 fails, and even a very thin medium keeps up with bodies slower than its waves"); rec(any("P3 is needed" in c[0] and c[1] for c in own["checks"]), "that medium passes in nwt1n_check.py, section 13")
one("obey a bound of the same form, in terms of its total inertial density"); rec(sum("total inertial density" in c[0] and c[1] for c in own["checks"]) == 2, "two-charge media pass in nwt1n_check.py, section 13")

# 3. Lean logs
c, t = rd(H, "compile.txt"), rd(H, "compile_MUTATE.txt")
ax = re.findall(r"'NWT1N\.(\w+)' depends on axioms: \[(.*?)\]", c)
rec("exit 0" in c and "error" not in c and len(ax) == 17 and all(a == "propext, Classical.choice, Quot.sound" for _, a in ax), f"Lean certificate: exit 0, {len(ax)} listed theorems on standard axioms only")
rec({"band_average", "response_bound", "sharp", "gap_bound"} <= {n for n, _ in ax}, "Lean certificate lists inequality (2), the bound, its best constant and the no-absorption case")
src_t = rd(H, "NWT1N_MUTATE.lean").split("\n"); st = [(i + 1, m.group(1)) for i, l in enumerate(src_t) for m in [re.match(r"theorem (\w+)", l)] if m]
errs = {[n for ln, n in st if ln <= int(x)][-1] for x in re.findall(r"NWT1N_MUTATE\.lean:(\d+):\d+: error", t)}; alts = {n for _, n in st if n.endswith("_alt")}
if MUT: errs.discard("globe_alt")
logged = {n for n in alts if n in t}
rec(errs == alts == logged and len(alts) == 17 and "exit 1" in t, f"Lean twin: {len(errs & alts)} of {len(alts)} altered statements fail, {len(errs - alts)} unaltered ones do")

lines.append(f"{len(lines) - len(bad)}/{len(lines)} ok" + (" (MUTATED: must fail)" if MUT else "")); out = "\n".join(lines) + "\n"
open(os.path.join(H, "trace_numbers" + ("_MUTATE" if MUT else "") + ".out"), "w", encoding="utf-8").write(out)
print(out if bad or "-v" in sys.argv else lines[-1]); sys.exit(1 if bad else 0)
