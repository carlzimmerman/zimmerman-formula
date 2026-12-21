#!/usr/bin/env python3
"""RHOC2 lane G10c: check script (information only; changes no gate word).

Reads stored record outputs only: no download, no network, no harness re-run. It
  1. checks every pinned excerpt at its file:line;
  2. checks commit order (read-only git log) of the rules against the readings they grade;
  3. reproduces the deciding numbers from stored per-row arrays (frozen boot_median with per-row noise,
     HIW1's code copied verbatim) and from an SI re-implementation of HCR1's agc114905 function;
  4. grades G10c per footing under the adopted rules (PRX1 section 5 as adopted by Carl's decision 2026-12-09b);
  5. prices a pass (uniform shift, rows that would have to move, AGC 114905 inclination / distance);
  6. lists the non-admissible readings with the rule each would need changed.
G10C_MUTATE=1 plants a wrong pinned excerpt, a datum-present world with both clauses moved past the line
by margin x 1.1, and a wrong a0 in the AGC 114905 reproduction; each must be caught, and the run exits 1.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import csv
import hashlib
import json
import math
import os
import subprocess
import sys

import numpy as np

MUT = os.environ.get("G10C_MUTATE") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TAG = "g10c_check_MUTATE" if MUT else "g10c_check"
OUT = []
NFAIL = [0]
FEET = ("canonical", "alt")
LINE = -0.10


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def chk(label, ok, detail=""):
    P(f"{'PASS' if ok else 'FAIL'} {label}" + (f" :: {detail}" if detail else ""))
    if not ok:
        NFAIL[0] += 1
    return bool(ok)


def R(p):
    return os.path.join(ROOT, p)


# ------------------------------------------------------------------------------------------------ 1. pins
PRE = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
A1 = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"
DEC = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
QW10 = "qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE"
QW14 = "qwen_4_push/AGENTS_2026_12_12/QW14_VLA17A210/REPORT.md"
HCR = "closure_2026_12_08/HCR1_hud_joint_corner"
ZUD = "closure_2026_12_18/ZUD1_zhou_udg_independent_sample"
FC = "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md"
HIW = "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py"
SWP = "deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md"
MGL7 = "muse_glimmer_push/MGL7_g10c_two_row_ceiling/RESULT.md"
MGL17 = "muse_glimmer_push/MGL17_fail_survey/RESULT.md"

PINS = [
    (PRE, 184, "## 5. G10c, gas-rich HUDs and AGC 114905 (FAILS, each footing; like for like SHARED FAIL)"),
    (PRE, 186, "105-HUD median -0.422 [-0.502, -0.285] /"),
    (PRE, 187, "-0.459 [-0.540, -0.323]; line -0.10 on the upper 95 % end"),
    (PRE, 188, "AGC 114905 at J: -0.658 / -0.697, far below."),
    (PRE, 193, "curves) for HUDs of the 105, at least 12 objects, plus AGC 114905's measured inclination and distance from such data."),
    (PRE, 195, "The count 12 is the starting session's figure; HCR1's RESULT names no count; Carl may"),
    (PRE, 198, "**(b) Line and statistic.** `hcr1.py` unchanged, the J corner, except that each resolved object's measured inclination"),
    (PRE, 199, "and R_t replace the population values for that object. Line -0.10 on the 105-HUD upper 95 % end, and the same line on"),
    (PRE, 200, "AGC 114905's own interval."),
    (PRE, 201, "the resolved subset alone."),
    (PRE, 203, "**(c) Outcome to words.** G10c PASSES only if both the HUD median and AGC 114905 reach the line."),
    (PRE, 211, "| no D10c (today) | | FAILS | SHARED FAIL |"),
    (PRE, 348, "6. The G6 and G13a LCDM lines and the G10c minimum count (12) are PROPOSED here and can be amended before adoption."),
    (A1, 22, "If FRIDA II's resolved, graded objects (i >= 35 deg) number fewer than 12, PRX1's count line is not met."),
    (A1, 23, "(the minimum count of 12 is PROPOSED)"),
    (DEC, 9, "now bind."),
    (DEC, 16, "**The G10c minimum count is amended:** FRIDA II's graded objects (i_HI >= 35 deg, FRD1's graded set of 8) count as D10c even though there are fewer than 12."),
    (QW10 + "/FROZEN_CRITERIA.md", 164, "1. **NO-DATA** — D10c's datum is ABSENT: N < 12 on both readings, **or** the AGC 114905 clause is ABSENT."),
    (QW10 + "/FROZEN_CRITERIA.md", 166, "2. **PASS** — the datum is PRESENT (N >= 12 strict **and** the AGC 114905 clause PRESENT) **and** R1's upper"),
    (QW10 + "/FROZEN_CRITERIA.md", 167, "95 % end >= -0.10 **and** R4's +2 s end >= -0.10, both footings."),
    (QW10 + "/REPORT.md", 21, "| **10** | >= 12 | SHORT by 2 |"),
    (QW10 + "/REPORT.md", 22, "| **11** | >= 12 | SHORT by 1 |"),
    (QW10 + "/REPORT.md", 24, "| AGC 114905's **measured** distance | **ABSENT**"),
    (QW10 + "/REPORT.md", 106, "| canonical | **-0.3472** | [-0.4666, **-0.2454**] | **STANDS** (0.145 short) |"),
    (QW10 + "/REPORT.md", 107, "| | alt | **-0.3861** | [-0.5049, **-0.2836**] | **STANDS** (0.184 short) |"),
    (QW10 + "/REPORT.md", 115, "| **R4 AGC 114905's own interval** | canonical | **-0.7190** (s 0.11904) | **+2 s -0.4810**"),
    (QW10 + "/REPORT.md", 116, "| | alt | **-0.7577** (s 0.11904) | **+2 s -0.5196**"),
    (QW10 + "/REPORT.md", 183, "- **O3. AGC 114905's distance.** Needs a TRGB (HST/JWST) or another primary"),
    (QW14, 20, "ceiling is 11 against a floor of 12."),
    (QW14, 134, "on disk: 0 of 40 EBs restored, 0 calibrated MSes, 0 cubes, 0 per-galaxy results.**"),
    (HCR + "/HCR1_CRITERIA.md", 76, "**Line: -0.10 dex**"),
    (HCR + "/HCR1_CRITERIA.md", 88, "- **REACHES THE LINE**: the J corner's upper 95 % end >= -0.10."),
    (HCR + "/RESULT.md", 46, "Lelli's i = 15 deg for AGC 114905: a fit, not a measurement."),
    (ZUD + "/FROZEN_CRITERIA.md", 4, "moves no gate word (that is Carl's decision)."),
    (ZUD + "/FROZEN_CRITERIA.md", 79, "- **REPLICATES**: U(P) < -0.10 and U(Z) < -0.10."),
    (ZUD + "/FROZEN_CRITERIA.md", 103, "- Form B REPLICATES and LCDM FAILS LOW in all eight: the shared fail of G10c repeats on galaxies that are not"),
    (ZUD + "/RESULT.md", 37, "| canonical | -0.627 [-0.758, -0.516] | -0.170 [-0.264, **-0.076**] | none reaches -0.10 | **NO VERDICT** |"),
    (ZUD + "/RESULT.md", 38, "| alt | -0.666 [-0.797, -0.554] | -0.209 [-0.303, -0.114] | none reaches -0.10 | **REPLICATES, ROBUST** |"),
    (FC, 445, "G10c's gate remains data-decided (HUD + AGC 114905 on D10c, PRX1 §5)."),
    (FC, 1400, "G10c: not a data wait (0.145/0.184 dex short; datum changes NO-DATA"),
    (FC, 1401, "-> D10C-READS-STANDS, still FAILS)."),
    (HIW, 160, "if nm in T2: FRL[nm] = dict(W=W, eW=eW, rh=rh); continue"),
    (SWP, 90, "**D_H = 75.7 ± 5.2 Mpc** — a Hubble-flow column"),
    (SWP, 83, "SN 2025nbh — the one live route, a Type II in the"),
    (MGL7, 4, "favourable rows (both set to +10 dex, far beyond any possible"),
    (MGL17, 98, "still \"PROPOSED\" in"),
    ("README.md", 27, "| G10c | FAILS, NO-DATA |"),
]
if MUT:  # plant 1: one wrong excerpt (the count) must be caught
    PINS[4] = (PRE, 193, "curves) for HUDs of the 105, at least 10 objects, plus AGC 114905's measured inclination and distance from such data.")

P("RHOC2 G10c check" + ("  [MUTATE]" if MUT else ""))
P("== 1. pinned excerpts (file:line contains the exact excerpt)")
for f, n, ex in PINS:
    lines = open(R(f), encoding="utf-8").read().split("\n")
    got = lines[n - 1] if n - 1 < len(lines) else ""
    chk(f"pin {f}:{n}", ex in got, ex[:70] + ("..." if len(ex) > 70 else ""))

# ------------------------------------------------------------------------------------------------ 2. commit order
P("")
P("== 2. commit order (read-only git log; committer time)")


def ctime(h):
    r = subprocess.run(["git", "log", "-1", "--format=%ct", h], cwd=ROOT, capture_output=True, text=True)
    return int(r.stdout.strip()) if r.returncode == 0 and r.stdout.strip() else None


def last_commit(path):
    r = subprocess.run(["git", "log", "-1", "--format=%h", "--", path], cwd=ROOT, capture_output=True, text=True)
    return r.stdout.strip()[:10]


ORDER = [
    ("49ccb0a895", "HCR1 criteria (line -0.10 on the upper 95 % end)"),
    ("ee951d7590", "HCR1 result (105-HUD J corner, AGC 114905 J)"),
    ("c80879dc2c", "PRX1 registration, section 5 D10c (origin fb44915e6e)"),
    ("9191ed2833", "PRX1 addendum A1 (origin 4dc4ae0514)"),
    ("09bcc0b94f", "Carl's decision 2026-12-09b: PRX1 + A1 adopted; G10c count amended for FRIDA II"),
    ("f7480c52f6", "QW9_G10C_HI_READING criteria"),
    ("e250085f7e", "QW9 result: NO-DATA; R1 reading"),
    ("660b4a4af9", "QW10_HI_ARCHIVE criteria"),
    ("67dbfb4e12", "QW10 result: NO-DATA"),
    ("eb251217d2", "ZUD1 criteria (chains P and Z; REPLICATES word)"),
    ("e9d21330bf", "ZUD1 availability (Zhou et al. table read)"),
    ("d168af15e3", "ZUD1 result"),
]
ts = []
for h, what in ORDER:
    t = ctime(h)
    ts.append(t)
    P(f"  {h}  {t}  {what}")
chk("every listed commit exists", all(t is not None for t in ts))
chk("strictly increasing commit time in the order listed", all(a < b for a, b in zip(ts, ts[1:])))
chk("PREREG_OPEN_ROWS.md unchanged since registration (last commit c80879dc2c)", last_commit(PRE) == "c80879dc2c", last_commit(PRE))
chk("decision 2026-12-09b unchanged since commit (09bcc0b94f)", last_commit(DEC) == "09bcc0b94f", last_commit(DEC))
chk("QW10 FROZEN_CRITERIA unchanged since commit (660b4a4af9)", last_commit(QW10 + "/FROZEN_CRITERIA.md") == "660b4a4af9")

# ------------------------------------------------------------------------------------------------ 3. reproductions
P("")
P("== 3. reproductions from stored inputs")
QW9J = R("qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/QW9_G10C_HI_READING_results.json")
sha = hashlib.sha256(open(QW9J, "rb").read()).hexdigest()
q10 = json.load(open(R(QW10 + "/QW10_HI_ARCHIVE_results.json")))
chk("QW9 results sha256 equals QW10's pin", sha == q10["pins"]["qw9_results"], sha[:16])
q9 = json.load(open(QW9J))
hcr = json.load(open(R(HCR + "/hcr1.json")))

# per-row s exactly as HIW1 builds it (hiw1.py:22, 27, 153-164): Leisman HUD rows, FRIDA rows removed
LN10 = math.log(10.0)
S_SYS_ROT, S_INC_HUD = 0.10, 0.27
T2 = {"AGC 103435", "AGC 114905", "AGC 121790", "AGC 189096", "AGC 198477", "AGC 198540", "AGC 219199",
      "AGC 226721", "AGC 238961", "AGC 238984", "AGC 242019", "AGC 258576"}
L = [l.rstrip("\n").split("\t") for l in open(R("real_research/data/alfalfa_huds_leisman2017.tsv"))
     if not l.startswith("#") and l.strip()]
hdr = [x.strip() for x in L[0]]
names, S = [], []
frida_in_leisman = []
for row in L[3:]:
    r = dict(zip(hdr, [x.strip() for x in row]))
    if not r["AGC"].isdigit():
        continue
    nm = "AGC " + r["AGC"]
    if nm in T2:
        frida_in_leisman.append(nm)
        if nm == "AGC 114905":
            CZ_114905 = float(r["cz"])
        continue
    W, eW = float(r["W50"]), float(r["e_W50"])
    names.append(nm)
    S.append(math.sqrt(math.sqrt(((2 / LN10) * eW / W) ** 2 + S_INC_HUD ** 2) ** 2 + S_SYS_ROT ** 2))
S = np.array(S)
tab = list(csv.DictReader(open(R(HCR + "/hcr1_table.csv"))))
chk("105 HUD rows, same order as hcr1_table.csv", len(names) == 105 and names == [t["name"] for t in tab], f"n={len(names)}")
chk("FRIDA objects are Leisman rows but none is a row of the 105", len(set(names) & T2) == 0,
    f"FRIDA rows in Leisman: {len(frida_in_leisman)}; in the 105: {len(set(names) & T2)}")


def boot_median(vals, sds, nb=4000, seed=11):  # copied verbatim in effect from hiw1.py:34-39
    rng = np.random.default_rng(seed)
    vals = np.asarray(vals)
    sds = np.asarray(sds)
    n = len(vals)
    meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n)
        meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(np.median(vals)), ci95=[float(q[0]), float(q[2])])


BASE, R1 = {}, {}
for f in FEET:
    xb = np.array(q9["base"][f]["d"], float)
    col = "D_B_can_J" if f == "canonical" else "D_B_alt_J"
    dmax = max(abs(a - float(t[col])) for a, t in zip(xb, tab))
    chk(f"[{f}] QW9 base rows = hcr1_table {col} (4 dp CSV)", dmax < 6e-5, f"max |diff| {dmax:.1e}")
    bb = boot_median(xb, S)
    rec = hcr["corner_J"][f]["boot"]
    e = max(abs(bb["median"] - rec["median"]), abs(bb["ci95"][0] - rec["ci95"][0]), abs(bb["ci95"][1] - rec["ci95"][1]))
    chk(f"[{f}] HCR1 J corner reproduced: {bb['median']:+.4f} [{bb['ci95'][0]:+.4f}, {bb['ci95'][1]:+.4f}] vs hcr1.json "
        f"{rec['median']:+.4f} [{rec['ci95'][0]:+.4f}, {rec['ci95'][1]:+.4f}]", e < 1e-9, f"max |diff| {e:.1e}")
    BASE[f] = (xb, bb)
    x1 = np.array(q9["reading"]["R1"][f]["d"], float)
    b1 = boot_median(x1, S)
    rec = q9["reading"]["R1"][f]["boot"]
    e = max(abs(b1["median"] - rec["median"]), abs(b1["ci95"][0] - rec["ci95"][0]), abs(b1["ci95"][1] - rec["ci95"][1]))
    chk(f"[{f}] D10c R1 (primary) reproduced: {b1['median']:+.4f} [{b1['ci95'][0]:+.4f}, {b1['ci95'][1]:+.4f}] vs QW9/QW10 "
        f"{rec['median']:+.4f} [{rec['ci95'][0]:+.4f}, {rec['ci95'][1]:+.4f}]", e < 1e-9, f"max |diff| {e:.1e}")
    R1[f] = (x1, b1)

# AGC 114905: SI re-implementation of hcr1.py:215-222 (constants hiw1.py:24-25)
KPC = 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
if MUT:  # plant 3: wrong a0 on the alt footing must be caught by the reproduction
    A0 = {"canonical": A0["canonical"], "alt": A0["canonical"]}


def law_g(gN, a0):
    y = gN / a0
    return (0.5 + math.sqrt(0.25 + 1.0 / y)) * gN


def agc114905(foot, i=31.0, D=78.7, ml=1.0, he=1.33):
    Ms, Mg, R0 = 8.3e7, 1.22e9, 9.9
    V = 26.9 * math.sin(math.radians(31.0)) / math.sin(math.radians(i))
    Rk = R0 * D / 78.7
    fm = (Ms * ml + Mg * he / 1.33) / (Ms + Mg)
    gN = (21.4e3) ** 2 / (R0 * KPC) * fm
    gobs = (V * 1e3) ** 2 / (Rk * KPC)
    s = math.sqrt(((2 / math.log(10)) * 2.0 / 26.9) ** 2 + 0.10 ** 2)
    return math.log10(gobs / law_g(gN, A0[foot])), s


AGC = {}
for f in FEET:
    c, s = agc114905(f, i=31.0, D=78.7, ml=0.5)
    j, _ = agc114905(f, i=29.0, D=77.2, ml=0.5)
    rec = q9["reading"]["R4"][f]
    e = max(abs(c - rec["central"]), abs(c + 2 * s - rec["plus2s"]), abs(j - rec["J"]), abs(s - rec["s"]))
    chk(f"[{f}] AGC 114905 R4 reproduced: central {c:+.4f}, +2 s {c + 2 * s:+.4f} (s {s:.5f}), J {j:+.4f} vs QW9 "
        f"{rec['central']:+.4f} / {rec['plus2s']:+.4f} / {rec['J']:+.4f}", e < 1e-9, f"max |diff| {e:.1e}")
    AGC[f] = (c, s, j)

# ZUD1 (information; not a D10c reading): re-derive its frozen words from its stored ends
zud = json.load(open(R(ZUD + "/zud1.json")))
ZW = {}
for f in FEET:
    w = zud["words"][f]
    rep = (w["U_P"] < LINE) and (w["U_Z"] < LINE)
    notrep = (w["L_P"] > LINE) and (w["L_Z"] > LINE)
    word = "REPLICATES" if rep else ("DOES NOT REPLICATE" if notrep else "NO VERDICT")
    if rep:
        word += ", ROBUST" if not w["corners_reaching"] else ", FRAGILE"
    chk(f"[{f}] ZUD1 word re-derived from its stored ends: U(P) {w['U_P']:+.4f}, U(Z) {w['U_Z']:+.4f} -> {word}",
        word == w["word"], f"recorded {w['word']}")
    ZW[f] = w

# ------------------------------------------------------------------------------------------------ 4. grade
P("")
P("== 4. grade per footing under the adopted rules (PRX1 s.5 + decision 2026-12-09b item 6)")


def g10c_word(datum_present, hud_upper, agc_plus2):
    """PREREG_OPEN_ROWS.md:203-211, form B column: no D10c -> FAILS; else PASSES only if both reach."""
    if not datum_present:
        return "FAILS (no D10c)"
    return "PASSES" if (hud_upper >= LINE and agc_plus2 >= LINE) else "FAILS (D10c reads STANDS)"


# grader controls (the outcome table)
chk("grader: no D10c -> FAILS", g10c_word(False, 0.0, 0.0).startswith("FAILS"))
chk("grader: both reach -> PASSES", g10c_word(True, -0.05, -0.05) == "PASSES")
chk("grader: HUD reaches, AGC stands -> FAILS", g10c_word(True, -0.05, -0.20).startswith("FAILS"))
chk("grader: HUD stands, AGC reaches -> FAILS", g10c_word(True, -0.20, -0.05).startswith("FAILS"))

n_strict, n_perm, floor = q10["N_strict"], q10["N_permissive"], q10["floor"]
frd1_dir = R("closure_2026_11_19/FRD1_frida_udg_sealed_prediction")
frida_ii_graded = [fn for fn in os.listdir(frd1_dir) if "grade" in fn.lower() and fn.endswith((".out", ".json")) and "mut" not in fn.lower()]
count_met = (n_strict >= floor) or bool(frida_ii_graded)
dist_present = q10["agc_clause"]["clause"] != "ABSENT"
dist_classes = sorted({d[2] for d in q10["agc_clause"]["distances"]})
P(f"  count: strict {n_strict} / permissive {n_perm} against {floor}; FRIDA II graded output on record: "
  f"{frida_ii_graded if frida_ii_graded else 'none'} -> count clause met: {count_met}")
P(f"  AGC 114905 distance: {q10['agc_clause']['clause']} (classes on record: {', '.join(dist_classes)}); "
  f"inclination present: {q10['agc_clause']['i_present']}")
datum = count_met and dist_present
WORD = {}
for f in FEET:
    up = R1[f][1]["ci95"][1]
    p2 = AGC[f][0] + 2 * AGC[f][1]
    WORD[f] = g10c_word(datum, up, p2)
    hyp = g10c_word(True, up, p2)
    P(f"  [{f}] today: {WORD[f]};  if D10c were present with today's numbers: {hyp} "
      f"(HUD upper {up:+.4f}, AGC +2 s {p2:+.4f}, line {LINE})")
    chk(f"[{f}] re-derived word equals the card word (FAILS)", WORD[f].startswith("FAILS"))
    chk(f"[{f}] with the datum present the reading still FAILS (the offset, not the count, binds)", hyp.startswith("FAILS"))
    P(f"  [{f}] FRIDA II route (decision 2026-12-09b item 6): its objects are rows of the 105: "
      f"{len(set(names) & T2)}; the 105-row statistic substitutes nothing, so its HUD reading stays R1 "
      f"(upper {up:+.4f}) unless Carl's decision says how non-105 objects enter it")

# ------------------------------------------------------------------------------------------------ 5. price
P("")
P("== 5. what a pass would cost (information; arithmetic on the reading above)")
PRICE = {}
for f in FEET:
    x1, b1 = R1[f]
    up = b1["ci95"][1]
    c, s, j = AGC[f]
    sh_h = LINE - up
    sh_a_p2 = LINE - (c + 2 * s)
    sh_a_c = LINE - c
    above = int((x1 >= LINE).sum())
    # rows that would have to move: lowest k rows of the 105 set to +10 dex, or set on the law (0.0)
    kmin = {}
    for tag, val in (("+10 dex", 10.0), ("on the law (0.0)", 0.0)):
        order = np.argsort(x1)
        k_found = None
        for k in range(1, 106):
            xx = x1.copy()
            xx[order[:k]] = val
            if boot_median(xx, S)["ci95"][1] >= LINE:
                k_found = k
                break
        kmin[tag] = k_found
    ceil = {}
    for k in (1, 2, 12):  # MGL7's one- and two-row ceilings, and twelve, on the frozen boot_median (with row noise)
        xx = x1.copy()
        xx[np.argsort(x1)[:k]] = 10.0
        bk = boot_median(xx, S)
        ceil[k] = bk
        P(f"  [{f}] lowest {k:2d} row(s) of R1 -> +10 dex, frozen boot_median: {bk['median']:+.4f} "
          f"[{bk['ci95'][0]:+.4f}, {bk['ci95'][1]:+.4f}] -> {'reaches' if bk['ci95'][1] >= LINE else 'stands'}")
    # AGC 114905: inclination and distance that bring the +2 s end, and the central value, to the line
    sin31 = math.sin(math.radians(31.0))
    i_p2 = math.degrees(math.asin(sin31 * 10 ** (-sh_a_p2 / 2)))
    i_c = math.degrees(math.asin(sin31 * 10 ** (-sh_a_c / 2)))
    D_p2 = 78.7 * 10 ** (-sh_a_p2)
    D_c = 78.7 * 10 ** (-sh_a_c)
    # round trips through the function itself
    rt_i = agc114905(f, i=i_p2, D=78.7, ml=0.5)[0] + 2 * s
    rt_D = agc114905(f, i=31.0, D=D_p2, ml=0.5)[0] + 2 * s
    chk(f"[{f}] AGC 114905 round trips: i {i_p2:.2f} deg -> +2 s {rt_i:+.6f}; D {D_p2:.2f} Mpc -> +2 s {rt_D:+.6f}",
        abs(rt_i - LINE) < 1e-9 and abs(rt_D - LINE) < 1e-9)
    vpec = {h0: CZ_114905 - h0 * D_p2 for h0 in (67.4, 70.0, 74.0)}
    P(f"  [{f}] AGC 114905 cz {CZ_114905:.0f} km/s (Leisman table): a distance of {D_p2:.1f} Mpc implies a peculiar velocity of "
      + ", ".join(f"{v:.0f} km/s at H0 {h0}" for h0, v in vpec.items()))
    l15 = agc114905(f, i=15.0, D=78.7, ml=0.5)[0]
    i25 = agc114905(f, i=25.0, D=78.7, ml=0.5)[0]
    PRICE[f] = dict(shift_hud=sh_h, shift_agc_plus2=sh_a_p2, shift_agc_central=sh_a_c, rows_above_line=above,
                    kmin=kmin, ceilings={str(k): v for k, v in ceil.items()}, i_plus2=i_p2, i_central=i_c, D_plus2=D_p2, D_central=D_c,
                    vpec_needed=vpec, lelli_i15_central=l15, lelli_i15_plus2=l15 + 2 * s, i25_central=i25, i25_plus2=i25 + 2 * s)
    P(f"  [{f}] HUD clause: uniform shift needed {sh_h:+.4f} dex; rows of the 105 already >= -0.10: {above}; "
      f"fewest rows that must move to reach the line: {kmin['+10 dex']} (to +10 dex), {kmin['on the law (0.0)']} (onto the law)")
    P(f"  [{f}] AGC clause: +2 s end needs {sh_a_p2:+.4f} dex (central {sh_a_c:+.4f}); i {i_p2:.1f} deg "
      f"(central {i_c:.1f}) against measured 25-37.7; or D {D_p2:.1f} Mpc (central {D_c:.1f}) against the flow 78.7")
    P(f"  [{f}] AGC at measured i 25 deg (the record's own C+D reduction): central {i25:+.4f}, +2 s {i25 + 2 * s:+.4f}; "
      f"at Lelli's fitted i 15 deg (not a measurement): central {l15:+.4f}, +2 s {l15 + 2 * s:+.4f}")

# ------------------------------------------------------------------------------------------------ 6. readings that are not admissible
P("")
P("== 6. readings on record that are not D10c readings (information; would need a rule change)")
r3 = q10["R3"]
for f in FEET:
    P(f"  [{f}] R3 resolved subset alone (n 10; PREREG:200-201 'Information only'): {r3[f]['median']:+.4f} "
      f"[{r3[f]['ci95'][0]:+.4f}, {r3[f]['ci95'][1]:+.4f}] -> {'reaches' if r3[f]['ci95'][1] >= LINE else 'stands'}")
    P(f"  [{f}] ZUD1 chain Z (112 Zhou UDGs, none of the 105; W20 + optical b/a): upper {ZW[f]['U_Z']:+.4f} -> "
      f"{'would reach' if ZW[f]['U_Z'] >= LINE else 'stands'}; chain P upper {ZW[f]['U_P']:+.4f} -> stands")
    jp = hcr["corner_JP"][f]["boot"] if "boot" in hcr["corner_JP"][f] else None
    if jp:
        P(f"  [{f}] HCR1 J+ corner (every red-team bracket end, information): {jp['median']:+.4f} "
          f"[{jp['ci95'][0]:+.4f}, {jp['ci95'][1]:+.4f}] -> {'reaches' if jp['ci95'][1] >= LINE else 'stands'}")
    any_agc = max(AGC[f][0] + 2 * AGC[f][1], PRICE[f]["i25_plus2"])
    P(f"  [{f}] even if the HUD clause were read on any of these, AGC 114905's best measured-i +2 s end is {any_agc:+.4f}: "
      f"{'reaches' if any_agc >= LINE else 'stands'} -> G10c {'could' if any_agc >= LINE else 'cannot'} pass by PREREG:203")

P("")
P("== 7. alt minus canonical in every reading (positive = alt nearer the line)")
pairs = [("HCR1 J corner median", BASE["alt"][1]["median"], BASE["canonical"][1]["median"]),
         ("D10c R1 median", R1["alt"][1]["median"], R1["canonical"][1]["median"]),
         ("D10c R1 upper end", R1["alt"][1]["ci95"][1], R1["canonical"][1]["ci95"][1]),
         ("AGC 114905 central", AGC["alt"][0], AGC["canonical"][0]),
         ("ZUD1 chain P upper", ZW["alt"]["U_P"], ZW["canonical"]["U_P"]),
         ("ZUD1 chain Z upper", ZW["alt"]["U_Z"], ZW["canonical"]["U_Z"])]
for nm, a, c in pairs:
    P(f"  {nm}: alt {a:+.4f} - canonical {c:+.4f} = {a - c:+.4f}")
chk("alt sits farther below the line than canonical in every reading", all(a - c < 0 for _, a, c in pairs))

# ------------------------------------------------------------------------------------------------ mutation plant 2
if MUT:
    P("")
    P("== MUTATE plant 2: datum present (N 12, distance PRESENT), both clauses moved past the line by margin x 1.1")
    for f in FEET:
        x1 = R1[f][0] + 1.1 * PRICE[f]["shift_hud"]
        up = boot_median(x1, S)["ci95"][1]
        p2 = AGC[f][0] + 2 * AGC[f][1] + 1.1 * PRICE[f]["shift_agc_plus2"]
        w = g10c_word(True, up, p2)
        P(f"  [{f}] planted: HUD upper {up:+.4f}, AGC +2 s {p2:+.4f} -> {w}")
        chk(f"[{f}] planted world re-derives the card word (FAILS)", w.startswith("FAILS"))

json.dump(dict(words=WORD, datum_present=datum, n_strict=n_strict, n_permissive=n_perm, floor=floor,
               distance_clause=q10["agc_clause"]["clause"],
               R1={f: R1[f][1] for f in FEET}, hcr1_J={f: BASE[f][1] for f in FEET},
               agc114905={f: dict(central=AGC[f][0], s=AGC[f][1], plus2s=AGC[f][0] + 2 * AGC[f][1], J=AGC[f][2]) for f in FEET},
               price=PRICE, zud1={f: ZW[f] for f in FEET}, nfail=NFAIL[0], mutate=MUT),
          open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
P("")
P(f"{NFAIL[0]} FAIL")
P("RHOC2 G10c; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if NFAIL[0] else 0)
