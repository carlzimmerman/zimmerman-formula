#!/usr/bin/env python3
"""DR4OC1 version 1.3 audit: every number of the correction note and of the record description is read again from
the output file that produced it, formatted as the note prints it, and looked for in the note.

  python3 -B DR4OC1_v1_3_audit.py            writes DR4OC1_v1_3_audit.out
  python3 -B DR4OC1_v1_3_audit.py --mutate   every source number is shifted before the comparison; every entry must
                                             then fail; writes DR4OC1_v1_3_audit_MUTATE.out
No number is typed into this file: the expected strings are built from the sources at run time.
26 December 2026: until then this audit read section 7's measurements from a list made before the paper of Brooks et al.
was scored, and one extra check asked for a sentence that was false. It now reads the newest list (lane SWP1) and checks
that every paper on it is in the note, and which label each one has on each footing.
kappa = 1/2 FITTED; footings never pooled. Nothing here says the data favour the framework.
"""
import glob, hashlib, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
LFC = os.path.join(ROOT, "closure_2026_12_02", "DR4LFC1_lfl1_inner_reach_correction")
LFL = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way")
MWR = os.path.join(ROOT, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02", "milky_way", "RESULT_MILKY_WAY_2026-12-02.md")
WORD = {k: w for k, w in enumerate("zero one two three four five six seven eight nine ten eleven".split())}
MCC = os.path.join(ROOT, "closure_2026_12_21", "MCC1_monari_cepheid_curve")
MGR = os.path.join(ROOT, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")
SWP = os.path.join(ROOT, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4")
QAC = os.path.join(ROOT, "closure_2026_12_02", "QAC1_quasar_solar_acceleration")
HALO, FORM_B = "PREDICTED HALO PREFERRED", "FORM B PREFERRED"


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


def W(x):
    return WORD.get(N(x), str(N(x)))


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
# the newest list of published measurements (lane SWP1): for each footing, every paper and its label
rule = rd(SWP, "swp1_g12_rule.out").split("== planted checks ==")[0]
LIST = {f: re.findall(r"^\s+P\d_V\S+\s+(\w+)(?:, [\w ]+?)?\s+(?:not )?against\s.*\| ([A-Z][A-Z ]+[A-Z])\s*$", b, re.M) for f, b in (("canonical", rule.split("[alt]")[0]), ("alt", rule.split("[alt]")[1]))}
GATE = {f: one(r"\[" + f + r"\] \*\*([A-Z ]+)\*\*", rule, f"gate {f}").group(1) for f in LIST}
PAPERS = sorted({n for v in LIST.values() for n, _ in v})
AGAINST = {f: sorted({n for n, l in v if l == HALO}) for f, v in LIST.items()}
FOR_B = [n for v in LIST.values() for n, l in v if l == FORM_B]
LEVEL_BOTH = [n for n in PAPERS if all(l == "LEVEL" for v in LIST.values() for m, l in v if m == n)]
swp = rd(SWP, "swp1.out")
BRK = {f: re.findall(r"Brooks, cut \d: ([\d.]+) \+- ([\d.]+) km/s; ([\d.]+) sigma below form B, .*?([\d.]+) below the predicted one; vote: .*?\| ([A-Z ]+)\)", swp.split("[" + f + "] at 50 kpc")[1].split("**gate")[0]) for f in ("canonical", "alt")}
B50 = {f: one(r"\[" + f + r"\] at 50 kpc: form B " + NUM + " to " + NUM + r" km/s;.*?\(four masses\) " + NUM + " to " + NUM, swp, f"bands at 50 kpc {f}") for f in ("canonical", "alt")}
# this folder's own check of single speeds, and its two deliberately broken twins
own = rd(HERE, "dr4oc1_v1_3_rows.out"); twins = [rd(HERE, f"dr4oc1_v1_3_rows_MUTATE{k}.out") for k in (1, 2, 3)]
BAND = {(q, f): one(q + r"\s+[\d.]+ kpc \[" + f + r"\s*\] form B " + NUM + " to " + NUM + "; predicted halo " + NUM + " to " + NUM + r": (never|yes, with an error of up to [\d.]+)", own, f"{q} {f}") for q in ("P2_Vc_R0", "P2_V20", "P5_V30", "P5_V40", "P5_V50", "P5_V60") for f in ("canonical", "alt")}
LIM = {k: (None if m.group(5) == "never" else float(m.group(5).split()[-1])) for k, m in BAND.items()}
EXA = one(r"example: (\d+) \+- " + NUM + r" km/s at the Sun's radius: (.*)", own, "the example")
SUN = one(r"Monari, the paper's other priors \[canonical\]: at the Sun's radius " + NUM + r" \+- " + NUM + r" km/s, [\d.]+ sigma from form B, " + NUM + " from the halo -> LEVEL", own, "other priors, the Sun")
GAPS = [float(x) for x in re.findall(r"([-+][\d.]+) at [\d.]+ kpc", one(r"other priors \[canonical\]: gap (.*?) ->", own, "other priors, the curve").group(1))]
XERR = sorted({float(x) for x in re.findall(r"an extra error of ([\d.]+) km/s would bring it to 3 sigma", own)})
# every published row as this folder's check prints it: value, error, distance from form B and from the halo, label
ROW = {(n, f, q): one(n + r"\s+\[" + f + r"\s*\] " + q + r"(?: \(way 1[^)]*\))?: " + NUM + r" \+- " + NUM + r" km/s; ([\d.]+) sigma from form B, ([\d.]+) from the halo -> ([A-Z][A-Z ]+[A-Z])", own, f"{n} {f} {q}")
       for n, q in (("Monari", "P2_V20"), ("Monari", "P2_Vc_R0"), ("Brooks", "P5_V50"), ("Dillamore", "P2_V20"), ("Khoperskov", "P2_Vc_R0")) for f in ("canonical", "alt")}
INS = {k: float(m.group(1)) for k, m in ((k, re.search(r"for a value inside form B's own band up to ([\d.]+)", own.split(f"{k[0]} ")[1 + (k[1] == "alt")])) for k in (("P2_Vc_R0", "canonical"), ("P2_Vc_R0", "alt"), ("P2_V20", "canonical")))}
KHM = one(r"mass inside 20 kpc, " + NUM + r" \+- " + NUM + r" e11 solar masses, is " + NUM + r" \+- " + NUM + r" km/s there; \[canonical\] ([\d.]+) sigma from form B, [\d.]+ from the halo, would read ([A-Z ]+[A-Z]); \[alt\] ([\d.]+) sigma from form B, [\d.]+ from the halo, would read ([A-Z]+)", own, "the mass inside 20 kpc")
SU3 = one(r"other priors \[canonical\]: the same speed with 3 km/s added for streaming motions, \+- [\d.]+: ([\d.]+) from the halo -> LEVEL", own, "other priors, streaming added")
ALLTOG = {f: dict(re.findall(r"(\w+) (LEVEL(?: \([a-z ]+\))?|[A-Z][A-Z ]+[A-Z])(?:;|$)", one(r"together with the self-built curve[^\[]*\[" + f + r"\]: (.*)", own, f"together {f}").group(1).split("\n")[0])) for f in ("canonical", "alt")}
LFC_HALO = re.findall(r"required precision \[(canonical|alt)\]: truth = predicted halo ([\d.]+)e12 \(s = 1\), PREDICTED HALO PREFERRED needs (NOT SEPARABLE|[\d.]+ %)", rd(LFL, "lfl1_checks.out"))
SEAL = {f: re.findall(r"^\s+(P\d_V\S+)\s+(\w+)(?:, [\w ]+?)?\s+(?:not )?against\s+([A-Z][A-Z -]+[A-Z])(?: \(R0 dependent\))? \| ", b, re.M) for f, b in (("canonical", rule.split("[alt]")[0]), ("alt", rule.split("[alt]")[1]))}
MSEAL = json.loads(next(x for x in rd(MCC, "mcc1_mwb1.out").splitlines() if x.startswith("COMMON: "))[8:])     # the older sealed labels of the reference fit
COR = [float(x) for x in re.findall(r"^\s+L [1-9]\d* kpc: \[canonical\] gap ([-+][\d.]+), LEVEL", rd(MGR, "g12_rule.out"), re.M)]
CEPH = one(r"only (\w+) Cepheids have median radii beyond 19 kpc and (\w+) beyond 20", rd(MCC, "RESULT.md"), "how many Cepheids"); NW = {w: k for k, w in WORD.items()}
PASSB = int(one(r"still pass form B at least (\d+) times in 100", rd(MGR, "RESULT.md"), "how often the test could not tell").group(1))
gdl = rd(ROOT, "closure_2026_12_21", "GDL1_giant_density_length", "gdl1_posthoc.out")
GDL = {k: one(re.escape(h) + r": V at.*?\[canonical\] vector:.*?Delta ([-+][\d.]+);.*?-> ([A-Z][A-Z ]+[A-Z]).*?\[alt\] vector:.*?-> ([A-Z][A-Z ]+[A-Z])", gdl, h) for k, h in (("own", "measured h_nu, R to 18"), ("err", "measured h_nu, R to 18, its error added per bin"))}
# the Sun's acceleration (lane QAC1, its own rules)
qac = rd(QAC, "qac1_dr4.out"); QV = one(r"DR4 budget .*?g_R = " + NUM + r";.*?total " + NUM, qac, "the Sun's acceleration")
QA1 = {f: one(r"\[" + f + r"\] A1 s = 1, R0 8\.122: g_B [\d.]+ \(d ([\d.]+)\); g_L [\d. ]+\(d ([\d. ]+)\) -> LEVEL", qac, f"QAC1 second label {f}") for f in ("canonical", "alt")}
QD = {f: one(r"\[" + f + r"\] R0 8\.122: form B band \S+, d_F ([\d.]+) \(.*?d_L ([\d.]+) \(\w+\) -> ([A-Z][A-Z ]+[A-Z])", qac, f"QAC1 {f}") for f in ("canonical", "alt")}
QX = one(r"glide sits \*\*(\d+) to (\d+) % above all of them", rd(QAC, "RED_TEAM.md"), "how high the value is")
qres = rd(QAC, "RESULT.md").split("the |b| > 30 subsample gives")[1]
QP = [float(one(r"\n\| " + m + r" \| ([\d.]+) \| [A-Z ]+ \|", qres, m).group(1)) for m in ("Form B canonical", "Form B alt", "LCDM")]   # distances without the quasars near the plane
QG = one(r"= " + NUM + r" \+- " + NUM + r" x 10\^-10 m/s\^2", rd(ROOT, "closure_2026_12_04", "QAC5_dr4_glide_papers_pdf_read", "READ.md"), "the Collaboration's value")
MWD = one(r"canonical into PREDICTED HALO PREFERRED \(([-+][\d.]+)\)", " ".join(rd(ROOT, "closure_2026_12_03", "MWD1_milky_way_decision_design", "RESULT.md").split()), "the giants with Gaia's own distances")
# other curves built here, and other published counts of the stars (lane MWC1)
OWN = {"OCR1B": rd(ROOT, "closure_2026_12_20", "OCR1B_frozen_halo_run_dr4_pm", "ocr1_dr4_exactid.out"), "MWD1": rd(ROOT, "closure_2026_12_03", "MWD1_milky_way_decision_design", "run", "score.out")}
for k in (3, 5, 8):
    OWN[f"OCR1C {k}"] = rd(ROOT, "closure_2026_12_21", "OCR1C_corrected_parallax_gate", f"ocr1c_clean{k}.out")
OLAB = {k: re.findall(r"LFL1: ([A-Z][A-Z ]+[A-Z])", v) + re.findall(r"^\s+LFL1 \[\w+\].*?-> ([A-Z][A-Z ]+[A-Z])", v, re.M) for k, v in OWN.items()}
CEN = {"canonical": [], "alt": []}
for q in sorted(glob.glob(os.path.join(ROOT, "closure_2026_12_07", "MWC1_milky_way_census_bracket", "run", "out", "R_*", "rows.out"))):
    for f, l in re.findall(r"\[(canonical|alt)\] LFL1 vector:.*? -> ([A-Z][A-Z ]+[A-Z])", rd(q)):
        CEN[f].append(l)
grade = rd(ROOT, "closure_2026_12_07", "MWC1_milky_way_census_bracket", "run", "mwc1_grade.out")
HF = re.findall(r"^\s+(R_\S+)\s+M [\d.]+.*? hf Y ", grade, re.M)       # the cases that rest on no halo model
def vec(folder):
    return dict(re.findall(r"\[(canonical|alt)\] LFL1 vector:.*? -> ([A-Z][A-Z ]+[A-Z])", rd(ROOT, "closure_2026_12_07", "MWC1_milky_way_census_bracket", "run", "out", folder, "rows.out")))
CHF = {f: [vec(n)[f] for n in HF] for f in ("canonical", "alt")}
QROW = [vec(os.path.basename(q)) for q in sorted(glob.glob(os.path.join(ROOT, "closure_2026_12_07", "MWC1_milky_way_census_bracket", "run", "out", "Q_*")))]
# a predicted halo as the truth, at every baryon scale (this folder's own scan), with its broken twin
hal, haltwin = rd(HERE, "dr4oc1_v1_3_halo_truth.out"), rd(HERE, "dr4oc1_v1_3_halo_truth_MUTATE1.out")
UP = {f: re.findall(r"\[" + f + r"\s*\] truth = predicted halo ([\d.]+)e12: .*? up, the upper (\d+) % of the band", hal) for f in ("canonical", "alt")}
CEN8 = one(r"at the centre of the band the test can say so in (\d+) of (\d+) cases; somewhere in the band in (\d+);", hal, "a halo as the truth, counted")
# the density of dark matter near the Sun: a registered row that can only count against form B (decision of 24 November)
LIT7 = os.path.join(ROOT, "deepseek_push", "AGENTS_2026_12_21_DR4_SWING2", "DR4LIT7_third_party_dr4_mw_score")
RHO = json.loads(rd(LIT7, "mwb1_khoperskov_2612.26826_primary.json"))["scalars"]["P3_rho_dark_Msun_pc3"]
RLAB = {f: x["P3_rho_dark_Msun_pc3"] for f, x in json.loads(next(x for x in rd(LIT7, "dr4lit7_score.out").splitlines() if x.startswith("COMMON: "))[8:]).items()}
LOW = {(w, f): one(r"Khoperskov, the " + w + r" (?:value|solution alone) \[" + f + r"\s*\] density [^\n]*?; ([\d.]+) sigma from the nearest of form B's three sealed readings, ([\d.]+) from the nearer round one -> ([A-Z ]+(?:\(vertical\))?)(?:; an extra error of ([\d.]+))?", own, f"density {w} {f}")
       for w in ("headline", "slow-bar") for f in ("canonical", "alt")}
COLUMN = {f: one(r"Khoperskov, the headline value \[" + f + r"\s*\] column [^\n]*? -> ([A-Z ]+)", own, f"column {f}").group(1) for f in ("canonical", "alt")}
HALOS = one(r"the same density lies ([\d.]+) sigma from the halo fitted to earlier data .*? and ([\d.]+) from the halo predicted in advance", own, "the density beside ordinary haloes")
SPH = json.loads(rd(ROOT, "deepseek_push", "AGENTS_2026_12_21_DR4_SWING3", "DR4LIT8_spherical_equivalent_p3", "dr4lit8_results.json"))["distances"]["primary"]
UPTO = lambda x: math.ceil(round(F(x) * 1e4, 3)) / 1e4      # the next step of 0.0001 above an extra error
UNI = {k: json.loads(next(x for x in rd(MCC, "mcc1_mwb1.out").splitlines() if x.startswith(f"Monari26 uniform priors, {k}: ")).split(": ", 1)[1]) for k in ("scalars", "scalars_sys3")}
MS3 = json.loads([x for x in rd(MCC, "mcc1_mwb1.out").splitlines() if x.startswith("COMMON: ")][4][8:])      # the sealed labels with 3 km/s added
v12 = squash(rd(LFL, "DR4OC1_v1_2_addendum_2026.tex"))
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
s1, s2 = ("P2_Vc_R0", "canonical"), ("P2_Vc_R0", "alt"); s3 = ("P2_V20", "canonical")
G = {k: [F(m.group(q), 0.11) for q in (1, 2, 3, 4)] for k, m in BAND.items()}
down = lambda x: math.floor(F(x, 0.11) * 10) / 10     # a limit is rounded down
ex = (N(EXA.group(1)), F(EXA.group(2), 0.11)); xe = [F(x, 0.11) for x in (min(XERR), max(XERR))]
bk = {f: [[F(x, 0.11) for x in b[:2]] + [F(x) for x in b[2:4]] for b in BRK[f]] for f in BRK}
cen = {f: (N(v.count(HALO)), N(v.count("BOTH EXCLUDED"))) for f, v in CEN.items()}; chf = {f: [N(v.count(w)) for w in (HALO, "BOTH EXCLUDED", "LEVEL")] for f, v in CHF.items()}; npap = W(len(PAPERS))


def far(x, m, up):
    """The table's word for a distance: inside the band, or a signed number of sigma."""
    v = float(m.group(x))
    return "inside" if v == 0 and not MUT else f"${'+' if up else '-'}{F(v):.2f}$"


def line(first, n, q, up, mark=("", "")):
    c, a = ROW[n, "canonical", q], ROW[n, "alt", q]
    lab = ["\\textbf{HALO}" + (f"$^{{{k}}}$" if k else "") if m.group(5) == HALO else m.group(5) + ("x" if MUT else "") for m, k in zip((c, a), mark)]
    return f"{first} & ${F(c.group(1), 0.11):.1f} \\pm {F(c.group(2), 0.11):.1f}$ & {far(3, c, up)} & {far(3, a, up)} & {far(4, c, up)} & {lab[0]} & {lab[1]}\\\\"


def bands(q):
    c, a = G[q, "canonical"], G[q, "alt"]
    return f"{c[0]:.1f} to {c[1]:.1f} / {a[0]:.1f} to {a[1]:.1f} / {c[2]:.1f} to {c[3]:.1f}"


def six(e):
    return f"in {W(e)} of {W(len(LFC_HALO))} cases"


never = {f: m for f, m, x in LFC_HALO if x == "NOT SEPARABLE"}; errs = [float(x.split()[0]) for f, m, x in LFC_HALO if x != "NOT SEPARABLE"]
E += [
    ("section 2: how many cases of a halo truth", "These errors were worked out at the centre of the band only, and there the sentence holds " + six(len(errs)), tex),
    ("section 2: the two cases that cannot be told", f"a halo of ${F(never['canonical']):.2f}\\times10^{{12}}\\,M_\\odot$ on the canonical footing, and of ${F(never['alt']):.2f}\\times10^{{12}}\\,M_\\odot$ on the alt footing, no error is small enough at that place", tex),
    ("section 4: a halo as the truth, canonical", "For halo masses of " + ", ".join(f"{F(m):.2f}" for m, _ in UP["canonical"][:3]) + f" and ${F(UP['canonical'][3][0]):.2f}\\times10^{{12}}\\,M_\\odot$ that is the upper " + ", ".join(str(N(x)) for _, x in UP["canonical"][:3]) + f" and {N(UP['canonical'][3][1])}\\,\\% of it on the canonical footing", tex),
    ("section 4: a halo as the truth, alt", "and the upper " + ", ".join(str(N(x)) for _, x in UP["alt"][:3]) + f" and {N(UP['alt'][3][1])}\\,\\% on the alt footing", tex),
    ("section 2: the errors version 1.2 quotes", f"at per-point errors of {F(min(errs)):.2f} to {F(max(errs)):.2f}\\,\\% depending on mass and footing", tex),
    ("description: how many cases of a halo truth", "at the centre of the band, and there it holds " + six(len(errs)), desc),
    ("single speeds: where the bands start, the Sun", f"form B's band starts at {G[s1][0]:.1f} km/s (canonical) and {G[s2][0]:.1f} km/s (alt), the halo's at {G[s1][2]:.1f}", tex),
    ("single speeds: where the bands start, 20 kpc", f"form B's starts at {G[s3][0]:.1f} and the halo's at {G[s3][2]:.1f}", tex),
    ("single speeds: the example", f"${ex[0]} \\pm {ex[1]:.1f}$ km/s at the Sun's radius would do so on both footings", tex),
    ("single speeds: the largest errors inside the band", f"the error may be at most {down(INS[s1]):.1f} km/s (canonical) or {down(INS[s2]):.1f} km/s (alt) at the Sun's radius and {down(INS[s3]):.1f} km/s at 20 kpc (canonical)", tex),
    ("single speeds: the largest errors below the band", f"Larger errors, up to {down(LIM[s1]):.1f}, {down(LIM[s2]):.1f} and {down(LIM[s3]):.1f} km/s, do it only for speeds below the band", tex),
    ("single speeds: the thin edges", f"only a thin edge of it sticks out, {F(LIM['P5_V30', 'canonical'], 0.11):.1f} and {F(LIM['P5_V60', 'alt'], 0.11):.1f} km/s", tex),
    ("description: the example", f"{ex[0]} +- {ex[1]:.1f} km/s at the Sun's radius would prefer the theory on both footings", desc),
    ("section 7: how many published measurements", f"applied to {npap} published Gaia DR4 measurements", tex),
    ("description: how many published measurements", f"applied to {npap} published Gaia DR4 measurements", desc),
    ("section 7: how many read LEVEL on both", f"{W(len(LEVEL_BOTH)).capitalize()} read LEVEL on both footings", tex),
    ("table: Monari, 20 kpc", line("Monari, Cepheids: 20 kpc", "Monari", "P2_V20", True, ("a", "")), tex),
    ("table: Monari, the Sun's radius", line("\\quad the same: the Sun's radius", "Monari", "P2_Vc_R0", True), tex),
    ("table: Monari, whole curve", f"\\quad the same: whole curve & & \\multicolumn{{3}}{{c}}{{gaps of ${F(vc.group(2)):+.2f}$ (canonical) and ${F(va.group(2)):+.2f}$ (alt)}} & \\textbf{{{'HALO' if vc.group(3) == HALO else vc.group(3)}}} & {va.group(3)}\\\\", tex),
    ("table: Brooks", line("Brooks et al., halo stars: 50 kpc", "Brooks", "P5_V50", False, ("", "b")), tex),
    ("table: Dillamore", line("Dillamore et al.: 20 kpc", "Dillamore", "P2_V20", True), tex),
    ("table: Khoperskov", line("Khoperskov et al.: the Sun's radius", "Khoperskov", "P2_Vc_R0", True), tex),
    ("table: bands at the Sun's radius", "the Sun's radius " + bands("P2_Vc_R0"), tex),
    ("table: bands at 20 kpc", "20 kpc " + bands("P2_V20"), tex),
    ("table: bands at 50 kpc", "50 kpc " + bands("P5_V50"), tex),
    ("section 7: how many points", f"its {W(vc.group(1))} points taken as independent", tex),
    ("section 7: streaming added", f"the label stays ({F(q3.group(5)):.2f} sigma at 20 kpc, a gap of ${F(v3.group(2)):+.2f}$ for the curve)", tex),
    ("section 7: correlated points", f"over 1 to 8 kpc, that gap would be ${F(min(COR), 0.11):.1f}$ to ${F(max(COR), 0.11):.1f}$ and the curve would read LEVEL (also at ${F(min(COR), 0.11):.1f}$, because a label must hold at every registered solar radius)", tex),
    ("section 7: other priors, the curve", f"the curve's gap is ${F(GAPS[0]):.2f}$ at the paper's own solar radius but ${F(min(GAPS[1:])):.2f}$ to ${F(max(GAPS[1:])):.2f}$ at the registered ones", tex),
    ("section 7: other priors, the Sun", f"${F(SUN.group(1), 0.11):.1f} \\pm {F(SUN.group(2), 0.11):.1f}$ km/s, lies {F(SUN.group(3)):.2f} sigma below the predicted halo's band", tex),
    ("section 7: other priors, the Sun, streaming added", f"preferred form B ({F(SU3.group(1)):.2f} with the 3 km/s added)", tex),
    ("section 7: how many Cepheids", f"Only {W(NW[CEPH.group(1)])} of the Cepheids have median radii beyond 19 kpc and {W(NW[CEPH.group(2)])} beyond 20 kpc", tex),
    ("section 7: halo stars, the two other ways", f"give the same labels ({bk['alt'][1][2]:.2f} and {bk['alt'][2][2]:.2f} sigma on the alt footing)", tex),
    ("section 7: halo stars, extra error", f"An extra error of {xe[0]:.1f} to {xe[1]:.1f} km/s would take the label away", tex),
    ("section 7: not scored, the mass", f"$({F(KHM.group(1)):.2f} \\pm {F(KHM.group(2)):.2f})\\times10^{{11}}\\,M_\\odot$ inside 20 kpc, which means ${F(KHM.group(3), 0.11):.1f} \\pm {F(KHM.group(4), 0.11):.1f}$ km/s there", tex),
    ("section 7: not scored, the labels", f"on the canonical footing ({F(KHM.group(5)):.2f} sigma) and read {KHM.group(8)} on the alt footing ({F(KHM.group(7)):.2f})", tex),
    ("section 7: the density near the Sun", f"${F(RHO['value']):.4f} \\pm {F(RHO['sigma_stat']):.4f}\\,M_\\odot$ per cubic parsec, reads", tex),
    ("section 7: the density, canonical", f"on the canonical footing, {F(LOW['headline', 'canonical'].group(1)):.2f} sigma above the nearest of form B's three sealed readings", tex),
    ("section 7: the density, alt", f"NO VERDICT on the alt footing ({F(LOW['headline', 'alt'].group(1)):.2f} sigma, but {F(LOW['slow-bar', 'alt'].group(1)):.2f} for one of the paper's two solutions alone)", tex),
    ("section 7: the density, form B's field spread over the sphere", f"form B's flattened field lies {F(SPH['canonical']['rho_sph']['d']):.2f} and {F(SPH['alt']['rho_sph']['d']):.2f} sigma below that density", tex),
    ("section 7: the density, what would lift the label", f"and {UPTO(LOW['headline', 'canonical'].group(4)):.4f} more would lift it", tex),
    ("section 7: the density beside ordinary haloes", f"the one fitted to earlier data by {F(HALOS.group(1)):.2f} sigma and the predicted one by {F(HALOS.group(2), 0.11):.1f};", tex),
    ("description: the density near the Sun", f"{F(RHO['value']):.4f} +- {F(RHO['sigma_stat']):.4f} solar masses per cubic parsec, reads EXCLUDED, {F(LOW['headline', 'canonical'].group(1)):.2f} sigma above the theory's nearest sealed value; on the alt footing ({F(LOW['headline', 'alt'].group(1)):.2f}) it reads NO VERDICT", desc),
    ("description: the density, what weakens it", f"and {UPTO(LOW['headline', 'canonical'].group(4)):.4f} more would lift the label; ordinary haloes lie below that density too, by {F(HALOS.group(2), 0.11):.1f} to {F(HALOS.group(1)):.2f} sigma", desc),
    ("section 7: the Sun's acceleration", f"The value, ${F(QV.group(1)):.2f} \\pm {F(QV.group(2)):.2f}$ in units of $10^{{-10}}$ m/s$^2$, lies {F(QD['canonical'].group(1)):.2f} (canonical) and {F(QD['alt'].group(1)):.2f} (alt) sigma above form B's band and {F(QD['alt'].group(2)):.2f} sigma above the predicted halo's: {QD['alt'].group(3)}", tex),
    ("section 7: the Collaboration's value", f"agrees (${F(QG.group(1)):.2f} \\pm {F(QG.group(2)):.2f}$ for the whole acceleration, arXiv:2612.06165)", tex),
    ("section 7: the second label of that test", f"reads LEVEL: form B is {F(QA1['canonical'].group(1)):.2f} and {F(QA1['alt'].group(1)):.2f} sigma away, but the nearest halo is {F(min(float(x) for x in QA1['alt'].group(2).split())):.2f}", tex),
    ("section 7: how high the value is", f"about {N(QX.group(1))} to {N(QX.group(2))}\\,\\% more than measured circular speeds give", tex),
    ("section 7: repaired self-built curve", f"still reads {rep['canonical'].group(2)}, with gaps of ${F(rep['canonical'].group(1)):+.2f}$ (canonical) and ${F(rep['alt'].group(1)):+.2f}$ (alt)", tex),
    ("section 7: what the self-built test could show", f"would have said so at most {N(100 - PASSB)} times in 100", tex),
    ("section 7: the giants' curve", f"with Gaia's own distances (a gap of ${F(MWD.group(1)):.2f}$) and after a repair like the first (${F(GDL['own'].group(1)):.2f}$; with the error of that repair counted ${F(GDL['err'].group(1)):.2f}$, {GDL['err'].group(2)}; lane GDL1)", tex),
    ("section 7: other counts of the stars", f"With {N(len(CEN['alt']))} combinations of other published estimates of the Galaxy's stars, the same rule prefers the predicted halo for the curve of section 6 in {cen['canonical'][0]} cases (canonical) and {cen['alt'][0]} (alt), excludes both models in {cen['alt'][1]}", tex),
    ("section 7: counts that rest on no halo model", f"Of the {N(len(HF))} cases that rest on no halo model, {chf['canonical'][0]} and {chf['alt'][0]} prefer the predicted halo, {chf['alt'][1]} exclude both models, and {chf['canonical'][2]} and {chf['alt'][2]} read LEVEL", tex),
    ("section 7: counts without their own errors", f"the halo is preferred in {N(sum(q['canonical'] == HALO for q in QROW))} and {N(sum(q['alt'] == HALO for q in QROW))} cases, and form B in {W(sum(q['canonical'] == FORM_B for q in QROW))}, the same one on both footings", tex),
    ("description: the Cepheid curve", f"at 20 kpc ({F(qc.group(5)):.2f} sigma above the theory's band) and for the whole curve (gap {F(vc.group(2)):+.2f}, its {W(vc.group(1))} points taken as independent)", desc),
    ("description: halo stars", f"on the alt footing ({bk['alt'][0][2]:.2f} sigma below the theory's band)", desc),
    ("description: halo stars, extra error", f"with an extra error of {xe[0]:.1f} to {xe[1]:.1f} km/s", desc),
    ("description: how high the Sun's acceleration is", f"about {N(QX.group(1))} to {N(QX.group(2))} % more than measured circular speeds give", desc),
    ("description: the second label of the Sun's acceleration", f"(the theory is {F(QA1['canonical'].group(1)):.2f} and {F(QA1['alt'].group(1)):.2f} sigma away, but the nearest halo is {F(min(float(x) for x in QA1['alt'].group(2).split())):.2f})", desc),
    ("description: other counts of the stars", f"with {N(len(CEN['alt']))} combinations of other published estimates the same rule prefers the predicted halo in {cen['canonical'][0]} cases (canonical) and {cen['alt'][0]} (alt)", desc),
]

X = [  # extra checks, not mutated
    ("section 7: canonical prefers the halo at 20 kpc and for the curve, with and without streaming", all(g.group(k) == "PREDICTED HALO PREFERRED" for g, k in ((vc, 3), (qc, 8), (v3, 3), (q3, 8)))),
    ("section 7: alt is LEVEL throughout, and with the other priors no label prefers the halo", all(a.group(3) == b.group(8) == "LEVEL" for (h, f), (a, b) in P.items() if f == "alt" or "uniform" in h)),
    ("section 7: every paper on the newest list is in the note, by name", PAPERS == ["Brooks", "Dillamore", "Khoperskov", "Monari"] and all(n + " " in tex.split("section*{7.")[1] or n + "," in tex.split("section*{7.")[1] for n in PAPERS)),
    ("section 7: which one goes against form B on which footing", AGAINST == {"canonical": ["Monari"], "alt": ["Brooks"]} and LEVEL_BOTH == ["Dillamore", "Khoperskov"] and not FOR_B
        and all(x in tex for x in ("Monari 2612.31334", "Brooks et al.\\ 2612.27403", "Dillamore et al.\\ 2612.25297", "Khoperskov et al.\\ 2612.26826"))),
    ("both texts say that none prefers form B and that two prefer the halo, one on each footing", "None of them prefers form B. Two read LEVEL on both footings. The other two prefer the predicted halo, one on the canonical footing and one on the alt footing." in tex
        and "None prefers the theory. Two read LEVEL on both footings (arXiv:2612.25297 and arXiv:2612.26826). Two prefer the predicted halo, one on each footing" in desc),
    ("the false sentence of 22 December is in neither text", "Only the Cepheid curve does not read" not in tex and "the one curve that does not read" not in desc),
    ("section 7: the project's own rule, footing by footing", GATE == {"canonical": "NOT DECIDED", "alt": "FAILS"} and "By that rule form B fails the check on the alt footing; on the canonical footing the check is undecided. The check counts speeds only. If the density near the Sun counted in it, form B would fail on the canonical footing as well." in tex
        and "the theory fails its Milky Way check on the alt footing; on the canonical footing the check is undecided, and it would fail there too if the density named below counted" in desc),
    ("section 7: the registered rule for several analyses, footing by footing", ALLTOG["canonical"] == {"P2_V20": "LEVEL (analysis dependent)", "P2_Vc_R0": "LEVEL", "P5_V50": "LEVEL", "vector": "LEVEL (analysis dependent)"}
        and ALLTOG["alt"] == {"P2_V20": "LEVEL", "P2_Vc_R0": "LEVEL", "P5_V50": HALO, "vector": "LEVEL"} and "canonical footing reads LEVEL (analysis dependent), both at 20 kpc and for the whole curve" in tex
        and "the canonical footing reads LEVEL (analysis dependent) at 20 kpc and for the whole curve" in desc),
    ("table: the older sealed labels", MSEAL["canonical"]["P2_V20"] == "BOTH EXCLUDED" and all(v.startswith("NOT DIAGNOSTIC") for f in MSEAL for q, v in MSEAL[f].items() if (f, q) != ("canonical", "P2_V20"))
        and [(q, n, l) for q, n, l in SEAL["alt"] if not l.startswith("NOT DIAGNOSTIC")] == [("P5_V50", "Brooks", "FRAMEWORK-EXCLUDED")] and {n for q, n, l in SEAL["canonical"] if not l.startswith("NOT DIAGNOSTIC")} == {"Monari"}
        and "The older sealed label reads BOTH EXCLUDED at $a$, FRAMEWORK-EXCLUDED at $b$ and NOT DIAGNOSTIC in all other places" in tex),
    ("a halo as the truth: the scan passes, its broken twin fails, and it agrees with lane LFL1's own table at the centre", "failed checks: 0" in hal and hal.count(" FAIL ") == 0 and re.search(r"failed checks: [1-9]", haltwin) is not None
        and (int(CEN8.group(1)), int(CEN8.group(2)), int(CEN8.group(3))) == (len([1 for x in LFC_HALO if x[2] != "NOT SEPARABLE"]), 8, 8) and [m for m, _ in UP["canonical"]] == [m for m, _ in UP["alt"]] == [f"{float(m):.2f}" for f, m, _ in LFC_HALO if f == "alt"]),
    ("a halo as the truth: for most masses over more of the band than form B", sum(int(x) > int(reach[f].group(5)) for f in UP for _, x in UP[f]) == 7 and "for most halo masses over more of the band than for form B" in tex),
    ("section 7: the density near the Sun, its labels, in lane DR4LIT7's output and in this folder's", RLAB == {"canonical": "EXCLUDED (vertical)", "alt": "NO VERDICT FOR FORM B"} and all(LOW["headline", f].group(3).strip() == RLAB[f] for f in RLAB)
        and LOW["slow-bar", "alt"].group(3) == "EXCLUDED (vertical)" and all(x.strip() == "NO VERDICT FOR FORM B" for x in COLUMN.values()) and "reads EXCLUDED (vertical) on the canonical footing" in tex and "of the plane reads NO VERDICT on both footings" in tex),
    ("section 7: these rows were registered before the data, as rows that can only count against form B", "``its vertical rows can only exclude it''" in tex
        and "its vertical rows can only exclude it" in squash(rd(ROOT, "closure_2026_11_25", "DR4OC1_outcome_complete_paper", "DR4OC1_outcome_complete_registration_2026.tex"))
        and "are scored **kill-only on a bracket**" in squash(rd(ROOT, "prep_2026", "gaia_dr4_prep", "OWN" + "ER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md"))),
    ("both texts name this density up front", "Of the registered rows that can only count against form B, one does so on the canonical footing: the density of dark matter near the Sun." in tex.split("section*{7.")[1].split("begin{center}")[0]
        and "Three more readings go against the theory." in desc),
    ("the paper of that density says its errors hold no systematic part", "do not include systematic errors" in squash(rd(LIT7, "VALUES.md")) or "do not include systematic errors" in squash(rd(LIT7, "RESULT.md"))),
    ("the caveat that does not hold is in neither text", "which form B's extra field is not" not in tex and "had set such local rows aside" not in tex),
    ("section 7: with 3 km/s added the older sealed label at a is NOT DIAGNOSTIC", MS3["canonical"]["P2_V20"] == "NOT DIAGNOSTIC" and "the older sealed one at $a$ becomes NOT DIAGNOSTIC" in tex),
    ("section 7: with the other priors the older label at the Sun's radius favours form B, and not with 3 km/s added", all(UNI["scalars"][f]["P2_Vc_R0"] == "FRAMEWORK-SUPPORTED" and UNI["scalars_sys3"][f]["P2_Vc_R0"] == "NOT DIAGNOSTIC" for f in ("canonical", "alt"))
        and "The older sealed label there reads FRAMEWORK-SUPPORTED on both footings, and NOT DIAGNOSTIC with the 3 km/s added." in tex),
    ("the halo's distance is the same number on both footings", all(ROW[n, "canonical", q].group(4) == ROW[n, "alt", q].group(4) for n, f, q in ROW)),
    ("the mass inside 20 kpc: for the halo on canonical, LEVEL on alt", KHM.group(6) == HALO and KHM.group(8) == "LEVEL"),
    ("the giants have no verdict by their own rules, and the halo stars' word is fragile", "NO VERDICT (DISTANCE SCALE)" in rd(ROOT, "closure_2026_12_03", "MWD1_milky_way_decision_design", "RESULT.md") and "has no verdict by its own rules" in tex
        and "The two variants read BOTH EXCLUDED (FRAGILE) on both footings" in squash(rd(ROOT, "closure_2026_12_20", "OCR1B_frozen_halo_run_dr4_pm", "OCR1B_RESULT.md"))),
    ("counts without their own errors: the same one case on both footings", all((q["canonical"] == FORM_B) == (q["alt"] == FORM_B) for q in QROW) and len(QROW) == 65),
    ("the visible matter of both models was fitted together with a dark halo", "fitted jointly with an NFW halo to maser, terminal-velocity" in squash(rd(ROOT, "closure_2026_12_07", "MWS1_milky_way_stellar_mass_census", "MWS1_CRITERIA.md")) and "fitted, together with a dark halo, to motions in the Milky Way" in tex),
    ("section 7: all three ways with the halo stars, on both footings", [b[4] for b in BRK["alt"]] == [HALO] * 3 and [b[4] for b in BRK["canonical"]] == ["LEVEL"] * 3),
    ("single speeds: where the label is out of reach", LIM["P2_V20", "alt"] is None and all(LIM[q, f] is None for q in ("P5_V40", "P5_V50") for f in ("canonical", "alt")) and LIM["P5_V30", "alt"] is None and LIM["P5_V60", "canonical"] is None),
    ("single speeds: the example reads as stated", EXA.group(3).count("-> " + FORM_B) == 2),
    ("this folder's check of single speeds passes, and its three broken twins fail", "failed checks: 0" in own and own.count(" FAIL ") == 0 and all(re.search(r"failed checks: [1-9]", x) for x in twins)),
    ("the registered errors read LEVEL at all 201 baryon scales, both footings", own.count("201 baryon scales") == 2 and own.count("every one of them reads LEVEL") == 2),
    ("the Sun's acceleration prefers the halo on both footings, and LEVEL without the quasars near the plane", all(m.group(3) == HALO for m in QD.values()) and QD["canonical"].group(2) == QD["alt"].group(2) and QP[2] <= 2 and QP[0] < 3 and QP[1] < 3
        and "And without the quasars within 30 degrees of the Galaxy's plane, a cut made after the result, it would read LEVEL." in tex and "prefers the predicted halo on both footings (DOI 10.5281/zenodo.24808043)" in desc),
    ("Cepheids, giants and halo stars read LEVEL in every row", all(v and set(v) == {"LEVEL"} for v in OLAB.values()) and "A curve from Cepheids reads LEVEL (lane OCR1C)." in tex and "As computed it reads LEVEL, but on the canonical footing it prefers the predicted halo" in tex
        and "Two kinds of halo stars read LEVEL, but fragile: some variants exclude both models (lane OCR1B)." in tex),
    ("the giants' repaired curve", (GDL["own"].group(2), GDL["own"].group(3), GDL["err"].group(2), GDL["err"].group(3)) == (HALO, "LEVEL", "LEVEL", "LEVEL")),
    ("other counts of the stars: 65 on each footing, form B never preferred", all(len(v) == 65 and FORM_B not in v and set(v) == {HALO, "LEVEL", "BOTH EXCLUDED"} for v in CEN.values()) and CEN["canonical"].count("BOTH EXCLUDED") == CEN["alt"].count("BOTH EXCLUDED")
        and "reads LEVEL in the rest, and never prefers form B" in tex and "(alt), and never the theory." in desc),
    ("section 7: the repaired curve is LEVEL on both footings", all(m_.group(2) == "LEVEL" for m_ in rep.values())),
    ("the two halo chi-squared values of the result are one number", r.group(2) == r.group(4)),
    ("the note names both commits", "dd7a2499f7" in tex and "032cacd9d2" in tex),
    ("the note says it changes no registered rule", "It changes no registered rule, scorer, threshold, prediction or label" in tex),
    ("the note says it was made after the data", "A correction, made after the data" in tex),
    ("the wrong sentence appears once, quoted as version 1.2 has it", tex.count("cannot come out for form B") == 1 and "``It cannot come out for form B inside 27 kpc''" in tex and "It cannot come out for form B inside 27 kpc" in v12),
    ("the sentence that is too strong is quoted as version 1.2 has it", "``Neither has a parameter fitted to any rotation curve''" in tex and "Neither has a parameter fitted to any rotation curve" in v12 and tex.count("any rotation curve") == 1),
    ("the incomplete sentence is quoted as version 1.2 has it", all("If a predicted halo is the truth the test can say so, at per-point errors of 0.88 to 7.55\\,\\% depending on mass and footing" in x for x in (tex, v12))),
    ("the description says the sentence was wrong", "That was wrong" in desc and "Version 1.3" in desc),
    ("both texts say Carl's and never the retired word", ("own" + "er") not in tex.lower() and ("own" + "er") not in desc.lower()),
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
