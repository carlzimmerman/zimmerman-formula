#!/usr/bin/env python3
"""RHOC2 lane G13a: check script (frozen criteria closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md).

Reads only stored files and read-only git (log / show). Writes g13a_check.out, or g13a_check_MUTATE.out when
G13A_MUTATE=1 (that mode plants a shift of 1.1 x the margin into the worst A4 cell and one wrong pin excerpt; it must
exit non-zero).

    python3 -B g13a_check.py                 # exit 0 if every check passes
    G13A_MUTATE=1 python3 -B g13a_check.py   # must exit 1

Checks:
  1. pins: every quoted excerpt is found at its file:line;
  2. reproduction: Z = (meas - pred) / s recomputed from the stored grader caches (G13A_LEGACY_RAWGAS) equals the stored Z
     and the printed .out value; this lane's own re-run of the unchanged grader (cache_grade/RHOC2_*) equals the stored
     cells to 1e-9;
  3. words per reading and per footing (A4 reading; PRX1 section 1 as registered before the data);
  4. commit order (author time of each adding commit) and the post hoc flag for A4;
  5. robustness: which adopted input crosses the line first, per footing (linear reads of stored cells, plus two probes);
  6. planted mutations flip the A4 word on both footings.
Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
MUT = os.environ.get("G13A_MUTATE") == "1"
OUTF = os.path.join(HERE, "g13a_check_MUTATE.out" if MUT else "g13a_check.out")
OUT, FAILS = [], []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def check(ok, label):
    P(f"  [{'PASS' if ok else 'FAIL'}] {label}")
    if not ok:
        FAILS.append(label)


LINE = 2.0
FEET = ("canonical", "alt")
HH = ("h0672", "h0686")
SD = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS")
PRX1 = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
A4 = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A4_G13A_RAWGAS_LEGACY.md"
DEC16 = "closure_2026_12_16/CARLS_DECISION_2026-12-16_G13A_SIGNATURE.md"
ADOPT = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
GOUT = "deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/g13a_legacy_rawgas.out"
GREP = "deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/REPORT.md"
GCRIT = "deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/FROZEN_CRITERIA.md"
KLC1R = "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/RESULT.md"
KLC1C = "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/KLC1_CRITERIA.md"
R13BR = "closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/RESULT.md"
R13BF = "closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/raw13b_apec_fit.out"
R13L = "closure_2026_12_09/RAW13_g13a_raw_cluster_shear/ASSUMPTIONS_LEDGER.md"
XC12 = "deepseek_push/CLOSURE_PLAN_2026_12_14/g13a_gas_check_xcop12.out"
FC = "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md"
FLAG = "deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex"
RH2 = "closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md"
RH1 = "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md"
QW9 = "qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING/REPORT.md"
CA18 = "deepseek_push/AGENTS_2026_12_18_FULL_CLOSURE/CLOSING_AUDIT_6rows.md"
GADJ = "deepseek_push/CLOSURE_PLAN_2026_12_14/G13A_GAS_ADJUDICATION_2026_12_14.md"

# ---------------------------------------------------------------- 1. pins
PINS = [
    (A4, 19, ["Line |Z| <= 2 in both h cells."]),
    (A4, 18, ["Grader: ZN4's G-OUT-M3 Z, unchanged, with only those two inputs replaced"]),
    (A4, 8, ["the record's catalogue gas normalisation GS4 (+0.005 dex"]),
    (A4, 14, ["Departure from section 1 (a), stated: section 1 asks for a profile \"produced by"]),
    (A4, 15, ["those survey teams\"; KLC1 is the record's own stack from the public KiDS-Legacy catalogue"]),
    (A4, 25, ["| canonical | +1.256 / +1.546 | +0.910 / +1.283 | **PASSES** |"]),
    (A4, 28, ["ARF x1.1 at f* 0.034 gives +1.855 / +2.001, over"]),
    (A4, 34, ["This re-registration was signed after the sweep's numbers were known; G13A_LEGACY_RAWGAS was not blind."]),
    (DEC16, 12, ["ARF x1.1 crosses by 0.001. Signed after the numbers were known (disclosed in A4)."]),
    (PRX1, 3, ["It takes effect only if Carl adopts it by a dated"]),
    (PRX1, 20, ["A dataset that departs is read as information only unless Carl decides otherwise."]),
    (PRX1, 21, ["The named script is run once on the new input, with only the substitutions named in the row."]),
    (PRX1, 30, ["5. **Nothing else moves.**"]),
    (PRX1, 45, ["**Form B side, D13-B:** outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3 clusters from a"]),
    (PRX1, 46, ["survey other than KiDS-1000 or a deeper KiDS release (for example KiDS-Legacy, DES Y6, HSC, Euclid). Produced by those"]),
    (PRX1, 47, ["survey teams."]),
    (PRX1, 55, ["the frozen grader with only the shear profile and its covariance replaced; line |Z| <= 2"]),
    (PRX1, 56, ["in both h cells. PASSES if |Z| <= 2 in both cells, else FAILS."]),
    (PRX1, 74, ["**(d) Does not change.** Form B's cold share (5.41 x the measured baryons), f*, rule 6, ZN4's line"]),
    (ADOPT, 9, ["(fb44915e6e) and its addendum A1 (4dc4ae0514) now bind."]),
    (GOUT, 3, ["K0_legacy_recordgas      fs 0.034 canonical", "h0672 +3.663  h0686 +3.379  -> FAILS"]),
    (GOUT, 4, ["K0_legacy_recordgas      fs 0.034 alt", "h0672 +3.662  h0686 +3.378  -> FAILS"]),
    (GOUT, 9, ["MAIN_legacy_apec         fs 0.034 canonical", "h0672 +1.256  h0686 +1.546  -> PASS"]),
    (GOUT, 10, ["MAIN_legacy_apec         fs 0.034 alt", "h0672 +1.256  h0686 +1.545  -> PASS"]),
    (GOUT, 11, ["MAIN_legacy_apec         fs 0.0615 canonical", "h0672 +0.910  h0686 +1.283  -> PASS"]),
    (GOUT, 12, ["MAIN_legacy_apec         fs 0.0615 alt", "h0672 +0.909  h0686 +1.283  -> PASS"]),
    (GOUT, 17, ["V3_legacy_apec_xcopcal   fs 0.034 canonical", "h0672 +1.726  h0686 +1.904  -> PASS"]),
    (GOUT, 18, ["V3_legacy_apec_xcopcal   fs 0.034 alt", "h0672 +1.726  h0686 +1.903  -> PASS"]),
    (GOUT, 25, ["FRAG_ARF11               fs 0.034 canonical", "h0672 +1.855  h0686 +2.001  -> FAILS"]),
    (GOUT, 26, ["FRAG_ARF11               fs 0.034 alt", "h0672 +1.854  h0686 +2.001  -> FAILS"]),
    (GREP, 60, ["adopted G13a gas normalisation is GS4's +0.005 (catalogue)"]),
    (KLC1C, 13, ["KiDS-1000 or a deeper KiDS release; KiDS-Legacy is named."]),
    (KLC1R, 42, ["**Under adopted PRX1, section 1(b) and (c):** the form B side of G13a on D13-B reads FAILS on both footings."]),
    (KLC1R, 57, ["It is **not independent** of KiDS-1000"]),
    (R13BR, 5, ["Still **NOT EVALUABLE on both footings**. The slope control still fails"]),
    (R13BR, 40, ["| M3 d | +0.094 +- 0.006 | +0.104 |"]),
    (R13BR, 41, ["| M3 s | 2.83 +- 0.65 | 2.85 |"]),
    (R13BF, 15, ["ARF x1.1", "M3 d +0.074 +- 0.006 s 2.850 +- 0.645"]),
    (R13BF, 30, ["X-COP central", "d_X +0.016", "A3158 +0.018", "A3266 +0.060", "A644 -0.038", "ZW1215 +0.016"]),
    (R13BF, 34, ["X-COP ARF x1.1", "d_X -0.004"]),
    (R13L, 51, ["normalisation swept +-10 % and removed altogether in the X-COP-calibrated variant"]),
    (XC12, 14, ["MEDIAN M3 matches     N  5  log10(cat/XCOP) at cat R500 -0.099 (rms 0.031)"]),
    (FC, 819, ["G13a stays FAILS (|Z| 4.408134/4.073681); the row needs the D13-B datum,"]),
    (FC, 820, ["not a re-normalization."]),
    (FC, 911, ["| G13a | **FAILS** | level +0.239/+0.252 dex (Z 8.6/9.1); OFFSET-IRREDUCIBLE"]),
    (FC, 1060, ["D13-B — the survey-team stacked outer DeltaSigma for the 326 eRASS1 clusters is still"]),
    (FC, 1065, ["Recorded as adjacent, not as the datum."]),
    (FC, 1100, ["Disclosure: signed after the numbers were known."]),
    (FLAG, 1415, ["G-OUT-M3 sample from a survey other than KiDS-1000; $|Z|\\le2$ in both $h$ cells, both footings."]),
    (RH2, 37, ["A reading invented here, or chosen after its number was"]),
    (RH2, 38, ["seen, is NOT admissible"]),
    (RH2, 64, ["3. the reading's admissibility (§1 QA) is shown by commit order"]),
    (RH1, 53, ["| G13a | PASSES, FRAGILE | worst cell Z +1.546"]),
    (QW9, 13, ["**Lane word: `NO-DATA`.** The committed record holds **no admissible independent outer-shear"]),
    (QW9, 24, ["| KiDS-Legacy (KLC1, PRX1's D13-B by name) | canonical | **+3.663211** | **+3.378845** | **FAILS** |"]),
    (QW9, 140, ["**From where.** A survey other than KiDS-1000 whose **own team** produced the profile: DES Y3/Y6,"]),
    (QW9, 158, ["| on KiDS-Legacy, canonical:", "(−13.07 %)", "(−13.40 %)"]),
    (CA18, 449, ["**I12 — G13a's PASS is post-hoc and fragile"]),
    (R13BR, 61, ["Deeper X-ray outskirts would lift it: eRASS:4/5 stacks, or pointed XMM / Chandra."]),
    (GADJ, 69, ["pointed XMM/Chandra profile reads for a sample drawn from the 109 M3 clusters"]),
    ("closure_2026_12_09/RAW13_g13a_raw_cluster_shear/FROZEN_CRITERIA.md", 48, ["mean area of 1237 cm^2 (central; swept)."]),
    (KLC1R, 18, ["| canonical, KiDS-1000 (ZN4 / RTG13) | +4.408 | +4.074 | FAILS |"]),
    (KLC1R, 19, ["| alt, KiDS-1000 | +4.407 | +4.070 | FAILS |"]),
    (A4, 36, ["The LCDM side of section 1 is not re-graded here"]),
]
if MUT:  # planted wrong excerpt: must be caught
    PINS.append((A4, 19, ["Line |Z| <= 3 in both h cells."]))

P("# RHOC2 G13a check" + ("  [G13A_MUTATE=1: planted shift and planted pin]" if MUT else ""))
P("## 1. pins (excerpt found verbatim at file:line)")
for f, n, exs in PINS:
    L = open(os.path.join(REPO, f), encoding="utf-8").read().split("\n")
    ln = L[n - 1] if n <= len(L) else ""
    ok = all(e in ln for e in exs)
    check(ok, f"{f}:{n}  " + " | ".join(e[:70] for e in exs))

# ---------------------------------------------------------------- 2. reproduction
P("")
P("## 2. reproduction: Z = (meas - pred) / s from the stored caches, and this lane's re-run of the unchanged grader")


def load(path):
    return json.load(open(path))


def cellsZ(d):
    """{foot: {h: (Z_recomputed, Z_stored)}} for G-OUT-M3."""
    o = {}
    for ft in FEET:
        o[ft] = {}
        for h in HH:
            c = d["cells"][ft][h]["G-OUT-M3"]
            o[ft][h] = ((c["meas"] - c["pred"]) / c["s"], c["Z"])
    return o


STORED = {}
for tag in ("MAIN_legacy_apec_0.034", "MAIN_legacy_apec_0.0615", "FRAG_ARF11_0.034", "K0_legacy_recordgas_0.034",
            "V3_legacy_apec_xcopcal_0.034", "V1_legacy_apec_s2777_0.034", "FRAG_splus_0.034", "FRAG_abund05_0.034",
            "FRAG_NH1e20_0.034", "FRAG_clump15_0.034", "K0b_k1000_apec_0.034"):
    d = load(os.path.join(SD, "cache_grade", tag + ".json"))
    STORED[tag] = dict(job=d["job"], Z=cellsZ(d))
    zz = STORED[tag]["Z"]
    dmax = max(abs(zz[ft][h][0] - zz[ft][h][1]) for ft in FEET for h in HH)
    check(dmax <= 1e-12, f"stored {tag}: recomputed Z equals stored Z (max |d| {dmax:.1e})")

# printed .out values (3 decimals) against the stored caches
PRINTED = {("MAIN_legacy_apec_0.034", "canonical"): (1.256, 1.546), ("MAIN_legacy_apec_0.034", "alt"): (1.256, 1.545),
           ("MAIN_legacy_apec_0.0615", "canonical"): (0.910, 1.283), ("MAIN_legacy_apec_0.0615", "alt"): (0.909, 1.283),
           ("FRAG_ARF11_0.034", "canonical"): (1.855, 2.001), ("FRAG_ARF11_0.034", "alt"): (1.854, 2.001),
           ("K0_legacy_recordgas_0.034", "canonical"): (3.663, 3.379), ("K0_legacy_recordgas_0.034", "alt"): (3.662, 3.378),
           ("V3_legacy_apec_xcopcal_0.034", "canonical"): (1.726, 1.904), ("V3_legacy_apec_xcopcal_0.034", "alt"): (1.726, 1.903)}
for (tag, ft), (a, b) in PRINTED.items():
    z = STORED[tag]["Z"][ft]
    ok = abs(z["h0672"][0] - a) <= 5e-4 and abs(z["h0686"][0] - b) <= 5e-4
    check(ok, f"printed {tag} {ft}: {a:+.3f} / {b:+.3f}  recomputed {z['h0672'][0]:+.6f} / {z['h0686'][0]:+.6f}")

MINE = {}
for mine, theirs in (("RHOC2_MAIN_repro_0.034", "MAIN_legacy_apec_0.034"), ("RHOC2_ARF11_repro_0.034", "FRAG_ARF11_0.034"),
                     ("RHOC2_K0_recordgas_repro_0.034", "K0_legacy_recordgas_0.034")):
    d = load(os.path.join(HERE, "cache_grade", mine + ".json"))
    MINE[mine] = cellsZ(d)
    same_job = d["job"]["F"] == STORED[theirs]["job"]["F"] and float(d["job"]["s"]) == float(STORED[theirs]["job"]["s"])
    dmax = max(abs(MINE[mine][ft][h][0] - STORED[theirs]["Z"][ft][h][0]) for ft in FEET for h in HH)
    check(same_job and dmax <= 1e-9, f"re-run {mine} = stored {theirs} (same F, s; max |dZ| {dmax:.1e})")
for probe in ("RHOC2_PROBE_gas_cross_0.034", "RHOC2_PROBE_xcop5_M3_0.034"):
    d = load(os.path.join(HERE, "cache_grade", probe + ".json"))
    MINE[probe] = cellsZ(d)
    MINE[probe + "_job"] = d["job"]

# ---------------------------------------------------------------- 3. words
P("")
P("## 3. words per reading, per footing (line |Z| <= 2 in both h cells)")


def word(zs, line=LINE):
    return "PASS" if all(abs(z) <= line for z in zs) else "FAILS"


Z = {tag: {ft: {h: STORED[tag]["Z"][ft][h][0] for h in HH} for ft in FEET} for tag in STORED}
if MUT:  # plant: worst A4 cell moved past the line by 1.1 x its margin
    for ft in FEET:
        Z["MAIN_legacy_apec_0.034"][ft]["h0686"] += 1.1 * (LINE - Z["MAIN_legacy_apec_0.034"][ft]["h0686"])
WORDS = {}
for ft in FEET:
    a4 = [Z["MAIN_legacy_apec_0.034"][ft][h] for h in HH] + [Z["MAIN_legacy_apec_0.0615"][ft][h] for h in HH]
    prx = [Z["K0_legacy_recordgas_0.034"][ft][h] for h in HH]
    k1000raw = [Z["K0b_k1000_apec_0.034"][ft][h] for h in HH]
    WORDS[ft] = dict(A4=word(a4), PRX1=word(prx), K1000raw=word(k1000raw))
    P(f"  {ft:9s} A4 reading (KLC1 Legacy + RAW13b gas), f* 0.034 and 0.0615: worst |Z| {max(map(abs, a4)):+.4f} -> {WORDS[ft]['A4']}")
    P(f"  {ft:9s} PRX1 section 1(b) as registered (KLC1 Legacy, only the shear replaced, record gas GS4): "
      f"{prx[0]:+.4f} / {prx[1]:+.4f} -> {WORDS[ft]['PRX1']}")
    P(f"  {ft:9s} raw gas on the frozen KiDS-1000 stack (decision sheet option 2): {k1000raw[0]:+.4f} / {k1000raw[1]:+.4f} -> {WORDS[ft]['K1000raw']}")
    check(WORDS[ft]["A4"] == "PASS", f"{ft}: A4 reading reads PASS (card word PASSES, FRAGILE)")
    check(WORDS[ft]["PRX1"] == "FAILS", f"{ft}: PRX1 section 1(b) reading on the data in hand reads FAILS")
    check(WORDS[ft]["K1000raw"] == "FAILS", f"{ft}: raw gas on KiDS-1000 reads FAILS")

# ---------------------------------------------------------------- 4. commit order
P("")
P("## 4. commit order (author time of the commit that added each file; read-only git)")
COMMITS = [
    ("c80879dc2c", PRX1, "PRX1 registration (D13-B text, line PRX1 1(b))"),
    ("09bcc0b94f", ADOPT, "Carl's decision 2026-12-09b: PRX1 adopted"),
    ("6a678d06bc", KLC1C, "KLC1 criteria (Legacy read as PRX1's D13-B)"),
    ("922bbc419f", KLC1R, "KLC1 result: Legacy + record gas FAILS +3.663 / +3.379"),
    ("8888e6be4c", R13BR, "RAW13b APEC addendum: raw gas +0.094, word NOT EVALUABLE"),
    ("4f23f72eb0", GCRIT, "G13A_LEGACY_RAWGAS criteria (not blind)"),
    ("3391c3f220", GREP, "G13A_LEGACY_RAWGAS result: Legacy + raw gas +1.256 / +1.546"),
    ("a77c6ba9e3", A4, "PRX1 addendum A4 + Carl's decision 2026-12-16 (G13a signed)"),
]
T = {}
for h, f, lab in COMMITS:
    names = subprocess.run(["git", "-C", REPO, "show", "--name-only", "--format=", h], capture_output=True, text=True).stdout.split("\n")
    t = subprocess.run(["git", "-C", REPO, "show", "-s", "--format=%at %ad", "--date=iso", h], capture_output=True, text=True).stdout.strip()
    ok = f in names and t != ""
    T[h] = int(t.split()[0]) if t else -1
    check(ok, f"{h} {' '.join(t.split()[1:3]) if t else '?'}  touches {f.split('/')[-1]}: {lab}")
order = [h for h, _, _ in COMMITS]
check(all(T[order[i]] < T[order[i + 1]] for i in range(len(order) - 1)), "the eight commits are in the order listed")
posthoc = T["a77c6ba9e3"] > T["3391c3f220"] and T["a77c6ba9e3"] > T["922bbc419f"] and T["a77c6ba9e3"] > T["8888e6be4c"]
P(f"  A4 committed {(T['a77c6ba9e3'] - T['3391c3f220']) / 3600:.1f} h after the G13A result it grades, "
  f"{(T['a77c6ba9e3'] - T['922bbc419f']) / 86400:.1f} d after KLC1's result, {(T['a77c6ba9e3'] - T['8888e6be4c']) / 86400:.1f} d after RAW13b's gas")
check(posthoc, "A4 is POST HOC: committed after every number it grades (RHOC2 §2 item 3 not met for the A4 reading)")
check(T["09bcc0b94f"] < T["6a678d06bc"], "PRX1 was adopted before any KiDS-Legacy number around a cluster (PRX1 1(b) is the pre-data rule)")

# ---------------------------------------------------------------- 5. robustness
P("")
P("## 5. robustness of the A4 pass, worst cell (h 0.686, f* 0.034), per footing; linear reads of stored cells")
lg = math.log10
ROB = {}
for ft in FEET:
    zM = STORED["MAIN_legacy_apec_0.034"]["Z"][ft]["h0686"][0]
    m = LINE - zM
    zV3 = STORED["V3_legacy_apec_xcopcal_0.034"]["Z"][ft]["h0686"][0]
    F3M = STORED["MAIN_legacy_apec_0.034"]["job"]["F"][2]
    F3V3 = STORED["V3_legacy_apec_xcopcal_0.034"]["job"]["F"][2]
    b_gas = (zV3 - zM) / (lg(F3V3) - lg(F3M))
    d_gas = m / b_gas
    zARF = STORED["FRAG_ARF11_0.034"]["Z"][ft]["h0686"][0]
    arf_x = 1 + 0.1 * m / (zARF - zM)
    zSP = STORED["FRAG_splus_0.034"]["Z"][ft]["h0686"][0]
    sSP = float(STORED["FRAG_splus_0.034"]["job"]["s"])
    s_x = 2.825 + m * (sSP - 2.825) / (zSP - zM)
    z672 = STORED["MAIN_legacy_apec_0.034"]["Z"][ft]["h0672"][0]
    h_x = 0.686 + m * 0.014 / (zM - z672)
    z615 = STORED["MAIN_legacy_apec_0.0615"]["Z"][ft]["h0686"][0]
    fs_x = 0.034 + m * 0.0275 / (z615 - zM)
    zpr = MINE["RHOC2_PROBE_gas_cross_0.034"][ft]["h0686"][0]
    zx5 = MINE["RHOC2_PROBE_xcop5_M3_0.034"][ft]
    ROB[ft] = dict(margin=m, d_gas=d_gas, arf=arf_x, s=s_x, h=h_x, fs=fs_x, probe=zpr, v3m=LINE - zV3)
    P(f"  {ft}: worst cell Z {zM:+.4f}, margin {m:.4f}")
    P(f"    gas level (all F x 10^d, s 2.825): dZ/d(dex) {b_gas:+.2f}; crosses at d = {d_gas:+.4f} dex "
      f"(= {abs(d_gas) / 0.006:.1f} x RAW13b's bootstrap 0.006 on M3 d +0.094)")
    P(f"      probe re-run at d = -0.0203: Z {zpr:+.4f} (the crossing sits at about -0.0204 dex)")
    P(f"    ARF normalisation: crosses at x{arf_x:.4f} (the record's sweep edge is x1.1 -> {zARF:+.4f})")
    P(f"    outer gas slope s: crosses at s = {s_x:.3f} (= +{(s_x - 2.825) / 0.645:.2f} sigma of 2.825 +- 0.645)")
    P(f"    h (extrapolated beyond the two frozen cells): crosses at h = {h_x:.4f}")
    P(f"    f* (two frozen cells; Z falls as f* rises): would cross only at f* = {fs_x:+.4f}, i.e. never for f* >= 0")
    P(f"    X-COP-calibrated gas (V3, ARF removed by calibrating to X-COP's XMM gas, d_X +0.016): Z {zV3:+.4f}, margin {LINE - zV3:.4f}")
    P(f"    probe: M3 gas at the five X-COP profiles' level (+0.099 dex vs catalogue; F1, F2 as A4): "
      f"Z {zx5['h0672'][0]:+.4f} / {zx5['h0686'][0]:+.4f}  [information only: a reading chosen here]")
    check(abs(zpr - LINE) < 0.01 and zpr < LINE, f"{ft}: gas-crossing probe lands within 0.01 of the line, on the pass side")
    check(0.0195 <= abs(d_gas) <= 0.0215, f"{ft}: gas-level crossing |d| {abs(d_gas):.4f} dex within [0.0195, 0.0215]")
    check(1.095 <= arf_x <= 1.1, f"{ft}: ARF crossing x{arf_x:.4f} inside the record's own +-10 % bracket, at its edge")
    check(fs_x < 0, f"{ft}: f* cannot cross for any f* >= 0")
xcop = [0.018, 0.060, -0.038, 0.016]
mu = sum(xcop) / 4
sd = math.sqrt(sum((x - mu) ** 2 for x in xcop) / 3)
P(f"  X-COP calibration (raw13b_apec_fit.out:30; A1644 has 0 counts): four clusters, mean {mu:+.4f}, sd {sd:.4f}, "
  f"error of the mean {sd / 2:.4f} dex; ARF x1.1 moves d_X by -0.020 (line 34). So X-COP fixes the ARF only to about "
  f"+-{(sd / 2) / 0.020 * 10:.0f} %, against the {(1.1 - ROB['canonical']['arf']) * 100:.2f} % between the crossing and the sweep edge.")
check(sd / 2 > 0.5 * abs(ROB["canonical"]["d_gas"]), f"X-COP's four-cluster error of the mean ({sd / 2:.4f} dex) exceeds half the gas margin ({0.5 * abs(ROB['canonical']['d_gas']):.4f} dex): it cannot settle the ARF")

# ---------------------------------------------------------------- 6. mutations
P("")
P("## 6. planted mutations flip the A4 word (both footings)")
for ft in FEET:
    zM = Z["MAIN_legacy_apec_0.034"][ft]["h0686"]
    m = LINE - zM
    a = word([zM + 1.1 * m])
    b = word([zM], line=LINE - 1.1 * m)
    c = word([STORED["FRAG_ARF11_0.034"]["Z"][ft][h][0] for h in HH])
    d = word([MINE["RHOC2_ARF11_repro_0.034"][ft][h][0] for h in HH])
    e = word([MINE["RHOC2_K0_recordgas_repro_0.034"][ft][h][0] for h in HH])
    P(f"  {ft}: Z + 1.1 x margin -> {a}; line moved to {LINE - 1.1 * m:.4f} -> {b}; ARF x1.1 stored -> {c}; "
      f"ARF x1.1 re-run -> {d}; record gas re-run -> {e}")
    check((a, b, c, d, e) == ("FAILS",) * 5 or MUT, f"{ft}: every planted mutation flips PASS to FAILS")

P("")
P(f"Result: {len(FAILS)} FAIL" + ("" if not FAILS else ": " + "; ".join(FAILS[:4])))
P("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(OUTF, "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
