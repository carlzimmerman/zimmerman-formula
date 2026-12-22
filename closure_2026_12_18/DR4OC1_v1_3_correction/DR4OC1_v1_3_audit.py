#!/usr/bin/env python3
"""DR4OC1 version 1.3 audit: every number of the correction note and of the record description is read again from
the output file that produced it, formatted as the note prints it, and looked for in the note.

  python3 -B DR4OC1_v1_3_audit.py            writes DR4OC1_v1_3_audit.out
  python3 -B DR4OC1_v1_3_audit.py --mutate   every source number is shifted before the comparison; every entry must
                                             then fail; writes DR4OC1_v1_3_audit_MUTATE.out
No number is typed into this file: the expected strings are built from the sources at run time.
kappa = 1/2 FITTED; footings never pooled. Nothing here says the data favour the framework.
"""
import hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
LFC = os.path.join(ROOT, "closure_2026_12_02", "DR4LFC1_lfl1_inner_reach_correction")
LFL = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way")
MWR = os.path.join(ROOT, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02", "milky_way", "RESULT_MILKY_WAY_2026-12-02.md")
WORD = {2: "two", 7: "seven", 8: "eight"}
MCC = os.path.join(ROOT, "closure_2026_12_21", "MCC1_monari_cepheid_curve")
MGR = os.path.join(ROOT, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")


def rd(*p):
    return open(os.path.join(*p), encoding="utf-8").read()


def F(x, d=0.011):
    """A number read from a source; shifted in a --mutate run."""
    return float(x) + (d if MUT else 0.0)


def N(x):
    return int(x) + (1 if MUT else 0)


def one(pat, text, what):
    m = re.search(pat, text, re.S)
    if not m:
        raise SystemExit(f"AUDIT CANNOT READ ITS SOURCE: {what}")
    return m


def squash(s):
    return " ".join(s.split())


tex = squash(rd(HERE, "DR4OC1_v1_3_correction_2026.tex"))
desc = squash(json.load(open(os.path.join(HERE, "DR4OC1_v1_3.zenodo.json")))["metadata"]["description"])
band = rd(LFC, "lfc1_band_scan.out")
twin = rd(LFC, "lfc1_band_scan_MUTATE.out")
chk = rd(LFC, "lfc1_check.out")
old = rd(LFL, "lfl1_checks.out")
res = rd(MWR)

# ---- the band scan
blocks = {"canonical": band.split("[canonical] truth")[1].split("[alt] truth")[0],
          "alt": band.split("[alt] truth")[1].split("CHECK 1")[0]}
ROW = re.compile(r"^\s+(\d\.\d{4})\s+(NOT SEPARABLE|[\d.]+ %)\s+[+-][\d.]+\s+[+-][\d.]+\s+[+-][\d.]+\s+([+-][\d.]+)\s+\S+\s*$", re.M)
rows = {f: {m.group(1): (m.group(2), m.group(3)) for m in ROW.finditer(b)} for f, b in blocks.items()}
reach = {f: one(r"for s from ([\d.]+) to ([\d.]+): (\d+) of (\d+) grid values, the lower (\d+) % of the band", b, f"reach {f}") for f, b in blocks.items()}
head = one(r"radii: (\d+) from ([\d.]+) to ([\d.]+) kpc; baryon scale s: (\d+) of (\d+) grid values, band ([\d.]+) to ([\d.]+)", band, "band scan header")
c1 = one(r"CHECK 1 .*?goes to zero ([\d.]+) canonical, ([\d.]+) alt", band, "check 1")
c3 = {f: [float(x) for x in one(r"\[" + f + r"\] s = 0\.8950, 2 % per point \+ 0\.5 % common: gap ([-+\d., ]+?) at R0", band, f"check 3 {f}").group(1).split(",")] for f in ("canonical", "alt")}
c4 = one(r"CHECK 4 .*?largest gap over the band ([+-][\d.]+) canonical, ([+-][\d.]+) alt", band, "check 4")
twin_fail = len(re.findall(r"^CHECK [23] .*-> FAIL$", twin, re.M))

# ---- the check of 2 December
def four(header):
    part = chk.split(header)[1]
    c = one(r"canonical ([-+\d., ]+?) [A-Z]", part, header); a = one(r"alt ([-+\d., ]+?) [A-Z]", part, header)
    return [float(x) for x in c.group(1).split(",")], [float(x) for x in a.group(1).split(",")]
interior = four("Interior canonical truth, independent 1% errors, no common error")
lower = four("Lower census endpoint canonical truth, independent 2% errors, 0.5% common")
chk_head = one(r"Synthetic curves, (\d+) radii", chk, "radii of the check of 2 December")

# ---- version 1.2's own numbers, the Gaia DR4 result and the scorer
o = {f: one(r"required precision \[" + f + r"\]: truth = form B \(s = 1\).*?\|Delta\| reaches ([\d.]+)", old, f"original {f}") for f in ("canonical", "alt")}
r = one(r"LFL1 \(form B vs LambdaCDM, prediction vs prediction\) \| vector LEVEL \(chi2 form B ([\d.]+), best predicted halo ([\d.]+), Delta [-+\d.]+\).*?\| vector LEVEL \(([\d.]+) vs ([\d.]+),", res, "Gaia DR4 result")
# ---- section 7: the same scorer on published Gaia DR4 speeds, and the repaired self-built curve
lfl = rd(MCC, "mcc1_lfl1.out"); part = {h: lfl.split("### " + h + "\n")[1].split("\n### ")[0] for h in ("curve_external", "curve_external_sys3", "curve_uniform", "curve_uniform_sys3")}
NUM = r"([\d.]+)"
def pub(h, f):
    v = one(r"\[" + f + r"\] vector: N (\d+);.*?Delta ([-+][\d.]+);.*?-> ([A-Z][A-Z ]+[A-Z])", part[h], f"{h} {f} curve"); q = one(r"\[" + f + r"\]\s+P2_V20: " + NUM + r" \+- " + NUM + "; form B " + NUM + r"\.\." + NUM + r" \(d " + NUM + r"\); predicted halo " + NUM + r"\.\." + NUM + r" \(d [\d.]+\) -> ([A-Z][A-Z ]+[A-Z])", part[h], f"{h} {f} 20 kpc"); return v, q
P = {(h, f): pub(h, f) for h in part for f in ("canonical", "alt")}
rule = rd(MGR, "g12_rule.out").split("== planted checks ==")[0]
others = re.findall(r"^\s+(P2_V20|P2_Vc_R0)\s+(Dillamore|Khoperskov)\s+(.*?)\s\s+.*\| ([A-Z][A-Z ]+[A-Z])\s*$", rule, re.M)
rep = {f: one(r"\[" + f + r"\] SB1 repaired, 39 bins:.*?\*\*Delta ([-+][\d.]+)\*\*;.*?whole curve ([A-Z]+)", rd(MGR, "mgr1.out"), f"repaired curve {f}") for f in ("canonical", "alt")}
score_sha = hashlib.sha256(open(os.path.join(LFL, "lfl1_score.py"), "rb").read() + (b" " if MUT else b"")).hexdigest()


def need(s):
    return "none suffices" if s == "NOT SEPARABLE" else f"{F(s.split()[0]):.2f}\\,\\%"


def rng(v, k):
    return f"${F(min(v)):+.{k}f}$ to ${F(max(v)):+.{k}f}$"


E = []   # (name, expected string, where it must appear)
LAB = {"0.8950": " (lower end)", "1.0000": " (centre)", "1.1050": " (upper end)"}
for s in ("0.8950", "0.9213", "0.9475", "0.9738", "1.0000", "1.0525", "1.1050"):
    (nc, lc), (na, la) = rows["canonical"][s], rows["alt"][s]
    E.append((f"table row s = {s}", f"{s}{LAB.get(s, '')} & {need(nc)} & ${F(lc):+.2f}$ & {need(na)} & ${F(la):+.2f}$\\\\", tex))
m = reach["canonical"]
E.append(("reach, canonical", f"from {F(m.group(1)):.4f} to {F(m.group(2)):.4f} on the canonical footing (the lower {N(m.group(5))}\\,\\% of the band)", tex))
m = reach["alt"]
E.append(("reach, alt", f"from {F(m.group(1)):.4f} to {F(m.group(2)):.4f} on the alt footing (the lower {N(m.group(5))}\\,\\%)", tex))
E.append(("radii of the scan", f"radii ({N(head.group(1))}, from {F(head.group(2)):.2f} to {F(head.group(3)):.2f} kpc)", tex))
E.append(("grid of the scan", f"every one of the {N(head.group(5))} values", tex))
E.append(("the sealed band", f"census band ({F(head.group(6)):.4f} to {F(head.group(7)):.4f})", tex))
E.append(("gap at s = 1", f"reaches {F(c1.group(1)):.2f} on the canonical footing and {F(c1.group(2)):.2f} on the alt footing", tex))
E.append(("version 1.2's values", f"version 1.2 gives these as {F(o['canonical'].group(1), 0.11):.1f} and {F(o['alt'].group(1), 0.11):.1f}", tex))
E.append(("lower end, 2 % + 0.5 %", f"gaps of {rng(c3['canonical'], 2)} (canonical) and {rng(c3['alt'], 2)} (alt)", tex))
n8 = N(sum(1 for f in c3 for g in c3[f] if g >= 9.0))
E.append(("lower end, labels", f"FORM B PREFERRED in all {WORD.get(n8, n8)} cases", tex))
E.append(("registered errors", f"is ${F(c4.group(1)):+.2f}$ (canonical) and ${F(c4.group(2)):+.2f}$ (alt)", tex))
E.append(("2 December, radii", f"at {N(chk_head.group(1))} radii inside 27 kpc", tex))
E.append(("2 December, interior", f"gaps of {rng(interior[0], 3)} (canonical footing) and {rng(interior[1], 3)} (alt), FORM B PREFERRED", tex))
E.append(("2 December, lower end", f"{rng(lower[0], 3)} and {rng(lower[1], 3)}, FORM B PREFERRED", tex))
E.append(("Gaia DR4 result", f"chi-squared {F(r.group(1)):.2f} (canonical) and {F(r.group(3)):.2f} (alt) for form B against {F(r.group(2)):.2f} for the best predicted halo", tex))
E.append(("mutated twin", f"Its {WORD.get(N(twin_fail), N(twin_fail))} checks of the correction then fail", tex))
E.append(("scorer", f"sha256 \\texttt{{{score_sha[:8]}...}}", tex))
E.append(("description: gap at s = 1", f"reaches only {F(c1.group(1)):.2f} / {F(c1.group(2)):.2f}", desc))
E.append(("description: reach", f"the lower {N(reach['canonical'].group(5))} % of the registered band on the canonical footing and the lower {N(reach['alt'].group(5))} % on the alt footing", desc))
E.append(("description: Gaia DR4 result", f"chi-squared {F(r.group(1)):.2f} / {F(r.group(3)):.2f} for the theory against {F(r.group(2)):.2f}", desc))

(vc, qc), (va, qa), (v3, q3) = P["curve_external", "canonical"], P["curve_external", "alt"], P["curve_external_sys3", "canonical"]
E.append(("section 7: speed at 20 kpc", f"${F(qc.group(1), 0.11):.1f} \\pm {F(qc.group(2), 0.11):.1f}$ km/s off the paper's curve", tex))
E.append(("section 7: canonical, 20 kpc", f"{F(qc.group(5)):.2f} sigma above form B's band ({F(qc.group(3), 0.11):.1f} to {F(qc.group(4), 0.11):.1f} km/s) and inside the predicted halo's ({F(qc.group(6), 0.11):.1f} to {F(qc.group(7), 0.11):.1f}): {qc.group(8) + ('x' if MUT else '')}", tex))
E.append(("section 7: canonical, curve", f"its {WORD.get(N(vc.group(1)), N(vc.group(1)))} points taken as independent, gives the same label with a gap of ${F(vc.group(2)):+.2f}$", tex))
E.append(("section 7: alt", f"both read {va.group(3) + ('x' if MUT else '')} ({F(qa.group(5)):.2f} sigma at 20 kpc, a gap of ${F(va.group(2)):+.2f}$)", tex))
E.append(("section 7: streaming added", f"the canonical label stays ({F(q3.group(5)):.2f} sigma, a gap of ${F(v3.group(2)):+.2f}$)", tex))
E.append(("section 7: repaired self-built curve", f"still reads {rep['canonical'].group(2)}, with gaps of ${F(rep['canonical'].group(1)):+.2f}$ (canonical) and ${F(rep['alt'].group(1)):+.2f}$ (alt)", tex))
E.append(("description: published curve", f"at 20 kpc ({F(qc.group(5)):.2f} sigma above the theory's band) and for the whole curve (gap {F(vc.group(2)):+.2f}, its {WORD.get(N(vc.group(1)), N(vc.group(1)))} points taken as independent)", desc))

X = [  # extra checks, not mutated
    ("section 7: canonical prefers the halo at 20 kpc and for the curve, with and without streaming", all(g.group(k) == "PREDICTED HALO PREFERRED" for g, k in ((vc, 3), (qc, 8), (v3, 3), (q3, 8)))),
    ("section 7: alt is LEVEL throughout, and with the other priors no label prefers the halo", all(a.group(3) == b.group(8) == "LEVEL" for (h, f), (a, b) in P.items() if f == "alt" or "uniform" in h)),
    ("section 7: the two other published speeds are LEVEL on both footings", len(others) == 4 and all(o_[3] == "LEVEL" and o_[2] == "not against" for o_ in others)),
    ("section 7: the repaired curve is LEVEL on both footings", all(m_.group(2) == "LEVEL" for m_ in rep.values())),
    ("both texts say that the one curve that does not read LEVEL goes against the theory", "Only the Cepheid curve does not read LEVEL, and it goes against form B on the canonical footing" in tex and "the one curve that does not read LEVEL goes against the theory" in desc),
    ("the two halo chi-squared values of the result are one number", r.group(2) == r.group(4)),
    ("the note names both commits", "dd7a2499f7" in tex and "032cacd9d2" in tex),
    ("the note says it changes no registered rule", "It changes no registered rule, scorer, threshold, prediction or label" in tex),
    ("the note says it was made after the data", "A correction, made after the data" in tex),
    ("the wrong sentence appears once, quoted", tex.count("cannot come out for form B") == 1 and "``It cannot come out for form B inside 27 kpc''" in tex),
    ("the description says the sentence was wrong", "That was wrong" in desc and "Version 1.3" in desc),
    ("both texts say Carl's and never the retired word for him", ("own" + "er") not in tex.lower() and ("own" + "er") not in desc.lower()),
    ("no home path in either text", "/" + "Users/" not in tex and "/" + "Users/" not in desc),
]

out = []
good = 0
for name, want, where in E:
    ok = want in where
    good += ok
    out.append(f"{'pass' if ok else 'FAIL'}  {name}: {want}")
bad_x = [n for n, ok in X if not ok]
if MUT:
    last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"
    code = 0 if good == 0 else 1
else:
    for n, ok in X:
        out.append(f"{'pass' if ok else 'FAIL'}  extra: {n}")
    last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad_x)} of {len(X)}"
    code = 0 if good == len(E) and not bad_x else 1
out.append(last)
print("\n".join(out))
open(os.path.join(HERE, "DR4OC1_v1_3_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out) + "\n")
sys.exit(code)
