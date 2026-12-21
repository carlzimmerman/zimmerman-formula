#!/usr/bin/env python3
"""RHOC2 lane G15: can the registered Gaia DR4 wide-binary label pass, on either footing, with DR4 in hand?

Reads stored inputs only (no download, no catalogue re-fit):
  dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/{outcome_map_dr4.json, sigma_sys_dr4.json, pipeline_dr4.log}
  deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/S4_DR4_WB_ARITHMETIC.json
and the record's own frozen scorer dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py (imported, never edited;
no bytecode written). Every number is per footing; footings are never pooled.

Run (from anywhere):   nice -n 10 python3 -B g15_check.py            -> exit 0 if every check holds
Mutation mode:         G15_MUTATE=1 nice -n 10 python3 -B g15_check.py  -> plants four mutations; must exit 1

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import os, json, math, subprocess, importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MUT = os.environ.get("G15_MUTATE", "").strip() == "1"
os.environ.pop("DP3_MUTATE", None)          # the scorer must load with its frozen k = 3 and D5 on

REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
SCORER = "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"
spec = importlib.util.spec_from_file_location("dr4_outcome_map_g15", ROOT / SCORER)
om = importlib.util.module_from_spec(spec)
spec.loader.exec_module(om)

FOOT = ("canonical", "alt")
FLOOR = 0.020
CHECKS = []          # (name, ok, detail)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def lab_rows(g, s_b, A):
    """Steps 2 and 4 of the frozen label for a given total sigma_b (sigma_fit folded in)."""
    return om.rows(g, 0.0, s_b, A)[0]


def git_first(path):
    out = subprocess.run(["git", "-C", str(ROOT), "log", "--reverse", "--format=%h %ad %ct", "--date=iso", "--", path],
                         capture_output=True, text=True).stdout.strip().splitlines()
    if not out:
        return None, None
    parts = out[0].split()
    return " ".join(parts[:-1]), int(parts[-1])


# ---------------------------------------------------------------- inputs
filed = json.load(open(ROOT / REL / "outcome_map_dr4.json"))["footings"]
sysj = json.load(open(ROOT / REL / "sigma_sys_dr4.json"))
log = open(ROOT / REL / "pipeline_dr4.log").read()
fits = {}
for m in om.FIT_RE.finditer(log):
    fits["canonical" if m.group(1) == "canonical" else "alt"] = (float(m.group(2)), float(m.group(3)))
S4 = json.load(open(ROOT / "deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/S4_DR4_WB_ARITHMETIC.json"))

print("RHOC2 / G15 check" + ("  *** G15_MUTATE=1: four planted mutations ***" if MUT else ""))
print(f"scorer constants: K {om.K}  NEWTON {om.NEWTON}  ANCHOR {om.ANCHOR}  GUARD {om.GUARD}  GATE {om.GATE}  SYS_A {om.SYS_A}")
check("scorer loaded with its frozen constants", om.K == 3.0 and om.D5_ON and om.ANCHOR == {"canonical": 1.1614, "alt": 1.1917}
      and om.GUARD == 1.23 and om.SYS_A == 0.020)

IN = {}
for f in FOOT:
    g, sfit = fits[f]
    sysd = {k: sysj[f][k] for k in ("b", "a", "e", "g2")}
    IN[f] = dict(g=g, sfit=sfit, sysd=sysd, A=om.ANCHOR[f])

# ---------------------------------------------------------------- A. filed label reproduced
print("\n[A] the filed DR4 label, reproduced by the record's own scorer function from stored inputs")
for f in FOOT:
    x = IN[f]
    r = om.label(f, x["g"], x["sfit"], x["sysd"])
    keys = ["sigma_b", "edge_law_first_excluded_if_le", "edge_screened_excluded_if_ge", "edge_sub_newton_le",
            "z_from_newton", "z_below_anchor"]
    dmax = max(abs(r[k] - filed[f][k]) for k in keys)
    same = r["label"] == filed[f]["label"] and r["robustness"] == filed[f]["robustness"]
    print(f"  {f}: gamma_hat {x['g']} sigma_fit {x['sfit']} sigma_sys(b) {x['sysd']['b']!r} -> sigma_b {r['sigma_b']!r}; "
          f"LF edge {r['edge_law_first_excluded_if_le']:.10f}; SC edge {r['edge_screened_excluded_if_ge']:.10f}; "
          f"z_N {r['z_from_newton']:+.6f}; z_A {r['z_below_anchor']:+.6f}; label {r['label']}; robustness {r['robustness']}")
    print(f"     filed: label {filed[f]['label']}, robustness {filed[f]['robustness']}; max|d| over 6 floats = {dmax:.2e}")
    check(f"A {f}: filed label and floats reproduced exactly", dmax == 0.0 and same)
    IN[f]["s_b"] = r["sigma_b"]
    IN[f]["label"] = r["label"]


# ---------------------------------------------------------------- B-C. algebra and scans
def analyse(f, g, sfit, sysd, A, tag=""):
    """Every route to LAW_FIRST_EXCLUDED (G15 PASSES under PRX1 2(c)) at central value g, anchor A."""
    lo, hi, mid = (g - 1.0) / 3.0, (A - g) / 3.0, (A + 1.0) / 2.0
    out = dict(lo=lo, hi=hi, mid=mid, empty=not (lo < hi), floor_block=hi < FLOOR)
    # 1-D scan in sigma_b (sigma_fit folded in), 1e-4 .. 0.5
    grid = [1e-4 + i * 1e-5 for i in range(49991)]
    labs = [(s, lab_rows(g, s, A)) for s in grid]
    out["lf_at_or_above_floor"] = sum(1 for s, l in labs if s >= FLOOR and l == "LAW_FIRST_EXCLUDED")
    out["lf_anywhere"] = sum(1 for s, l in labs if l == "LAW_FIRST_EXCLUDED")
    seq, prev = [], None
    for s, l in reversed(labs):          # from large sigma_b down to small
        if l != prev:
            seq.append((l, s)); prev = l
    out["sequence"] = seq
    # full frozen label (gate, robustness), most favourable robustness (all four definitions equal), sigma_fit -> 0
    out["lf_full_label"] = sum(1 for s in grid if s >= FLOOR and
                               om.label(f, g, 0.0, {"b": s, "a": s, "e": s, "g2": s}, anchor=A)["label"] == "LAW_FIRST_EXCLUDED")
    # 2-D: sigma_fit in [0, filed], sigma_sys(b) in [0.020, gate); robustness as filed and as (b)
    n2, lf2 = 0, 0
    for i in range(101):
        sf = sfit * i / 100.0
        for j in range(201):
            sb = FLOOR + (om.GATE[f] - 1e-9 - FLOOR) * j / 200.0
            for rob in ({"a": sysd["a"], "e": sysd["e"], "g2": sysd["g2"]}, {"a": sb, "e": sb, "g2": sb}):
                n2 += 1
                d = dict(rob); d["b"] = sb
                if om.label(f, g, sf, d, anchor=A)["label"] == "LAW_FIRST_EXCLUDED":
                    lf2 += 1
    out["grid2_n"], out["grid2_lf"] = n2, lf2
    # one k for both rows (the frozen label uses one k): LF only needs z_A >= k > z_N
    s_b = math.sqrt(sfit ** 2 + sysd["b"] ** 2)
    zA, zN = (A - g) / s_b, (g - 1.0) / s_b
    out["zA"], out["zN"] = zA, zN
    out["k_lf"] = sum(1 for i in range(1, 10001) if zA >= i * 1e-3 > zN)
    return out


print("\n[B] algebra: a lone LAW_FIRST_EXCLUDED needs (gamma_hat - 1)/3 < sigma_b <= (A - gamma_hat)/3;")
print("    the interval is non-empty iff gamma_hat < (A + 1)/2; separately LF needs sigma_b <= (A - gamma_hat)/3, and the")
print("    frozen rule sigma_sys(b) = max(0.020, 1/2 spread) gives sigma_b >= 0.020 at any N (DP3 FROZEN_CRITERIA.md:15)")
AN = {}
for f in FOOT:
    x = IN[f]
    a = analyse(f, x["g"], x["sfit"], x["sysd"], x["A"])
    AN[f] = a
    smin_dr4 = math.sqrt(x["sfit"] ** 2 + FLOOR ** 2)
    print(f"  {f}: (g-1)/3 = {a['lo']!r}  (A-g)/3 = {a['hi']!r}  (A+1)/2 = {a['mid']!r}  gamma_hat = {x['g']}  "
          f"-> interval {'EMPTY' if a['empty'] else 'non-empty'}; (A-g)/3 < 0.020: {a['floor_block']}; "
          f"smallest sigma_b with DR4's sigma_fit at the floor = {smin_dr4:.6f}")
    check(f"B {f}: lone-LF interval empty at the filed gamma_hat (gamma_hat > (A+1)/2)", a["empty"])
    check(f"B {f}: LF itself impossible for every sigma_b >= 0.020 ((A-g)/3 < 0.020)", a["floor_block"])

print("\n[B2] step 5 (robustness) at the filed gamma_hat: does any filed definition read the boost side whatever the anchor?")
for f in FOOT:
    x = IN[f]
    for d in ("a", "e", "g2"):
        s = math.sqrt(x["sfit"] ** 2 + x["sysd"][d] ** 2)
        zn = (x["g"] - 1.0) / s
        print(f"  {f} ({d}): sigma {s:.6f}  z_N {zn:+.6f}  -> SC fires under ({d}) for every anchor: {zn >= 3.0}")
    zne = (x["g"] - 1.0) / math.sqrt(x["sfit"] ** 2 + x["sysd"]["e"] ** 2)
    IN[f]["e_veto"] = zne >= 3.0
check("B2 alt: robustness (e) reads SC at the filed gamma_hat (z_N >= 3), so a (b)-row LF would become UNDECIDED_ROBUSTNESS "
      "for any anchor", IN["alt"]["e_veto"])
check("B2 canonical: no filed robustness definition reads SC at the filed gamma_hat", not IN["canonical"]["e_veto"])

print("\n[C] numerical scans with the record's own label function")
for f in FOOT:
    a = AN[f]
    seq = "; ".join(f"{l} from sigma_b {s:.5f} down" for l, s in a["sequence"])
    print(f"  {f}: 1-D sigma_b scan 1e-4..0.5 (49,991 points): LAW_FIRST_EXCLUDED at sigma_b >= 0.020: {a['lf_at_or_above_floor']}; "
          f"anywhere: {a['lf_anywhere']}")
    print(f"     label sequence as sigma_b falls: {seq}")
    print(f"     full frozen label (gate + robustness, all four definitions equal, sigma_fit -> 0), sigma_b >= 0.020: "
          f"LF {a['lf_full_label']}")
    print(f"     2-D grid sigma_fit in [0, {IN[f]['sfit']}] x sigma_sys(b) in [0.020, {om.GATE[f]}) x two robustness sets: "
          f"{a['grid2_n']} labels, LF {a['grid2_lf']}")
    print(f"     one k for both rows: z_A {a['zA']:+.6f} < z_N {a['zN']:+.6f}, so no k gives z_A >= k > z_N; k-scan 0.001..10 hits: {a['k_lf']}")
    check(f"C {f}: no sigma_b >= 0.020 gives LAW_FIRST_EXCLUDED (1-D, full label, 2-D)",
          a["lf_at_or_above_floor"] == 0 and a["lf_full_label"] == 0 and a["grid2_lf"] == 0)
    check(f"C {f}: no sigma_b at all gives LAW_FIRST_EXCLUDED (below the floor it goes to BOTH_EXCLUDED)", a["lf_anywhere"] == 0)
    check(f"C {f}: no single k gives LAW_FIRST_EXCLUDED at the filed sigma_b", a["k_lf"] == 0)

# ---------------------------------------------------------------- D. registered and recorded alternatives
print("\n[D] every alternative reading on record, scored by the frozen rows (anchor A of the footing, k = 3)")
ALT = {}
for f in FOOT:
    x = IN[f]; A = x["A"]; sb_sys = x["sysd"]["b"]
    rows = []
    for d in ("a", "e", "g2"):
        s = math.sqrt(x["sfit"] ** 2 + x["sysd"][d] ** 2)
        rows.append((f"robustness ({d}) sigma_sys {x['sysd'][d]:.6f} [DP3 step 5: veto only]", x["g"], s, lab_rows(x["g"], s, A), "registered; cannot create a label"))
    for name, anc in om.GEXT.items():
        r = om.label(f, x["g"], x["sfit"], x["sysd"], anchor=anc[f])
        rows.append((f"A3 AQUAL anchor {anc[f]:.4f} at g_ext {name.split()[0]} [information]", x["g"], r["sigma_b"], r["label"], "registered information, no verdict weight"))
    st = math.sqrt(x["sfit"] ** 2 + 0.02 ** 2)
    rows.append((f"PREREG 1.5 / Arm C: z_N = (g-1)/sigma_tot = {(x['g'] - 1) / st:+.4f}; consistent with Newton needs |z| < 2", x["g"], st,
                 "NOT CONSISTENT" if abs((x["g"] - 1) / st) >= 2 else "CONSISTENT", "G2's line; Arm C information for form B (Carl 11-15)"))
    for key, v in sysj["fits"].items():
        if key.startswith(f + "|"):
            s = math.sqrt(v["sigma_fit"] ** 2 + sb_sys ** 2)
            rows.append((f"ladder rung {key.split('|')[1]} (N {v['N']}) [feeds sigma_sys(b) only]", v["gamma"], s, lab_rows(v["gamma"], s, A), "not a label"))
    se = sysj[f]["seed_mean_entry"]
    rows.append(("NSS-off seed-mean entry (Carl 11-05c) [feeds sigma_sys(b) only]", se, x["s_b"], lab_rows(se, x["s_b"], A), "not a label"))
    par = {"canonical": (1.0100, 0.0587), "alt": (1.0825, 0.0662)}[f]       # pipeline_dr4.log:137 / :166
    s = math.sqrt(par[1] ** 2 + sb_sys ** 2)
    smin = math.sqrt(par[1] ** 2 + FLOOR ** 2)
    rows.append((f"proj-PARALLEL sub-fit (frame defect, NOTE 12-02); min sigma_b at floor {smin:.4f} vs (A-g)/3 {(A - par[0]) / 3:.4f}", par[0], s, lab_rows(par[0], s, A), "anisotropy split, not a label"))
    rvq = {"canonical": (1.0475, 0.100), "alt": (1.0200, 0.095)}[f]          # DR4RVV2 RESULT Q2 list
    s = math.sqrt(rvq[1] ** 2 + FLOOR ** 2)
    rows.append(("DR4RVV2 Q2 RV-quiet list, 1,673 pairs (post hoc, NO WORD), sigma_sys at floor", rvq[0], s, lab_rows(rvq[0], s, A), "post hoc DR4 subset"))
    raw = {"canonical": (1.0683, 0.0339), "alt": (1.0757, 0.0333)}[f]        # RAW2 RESULT.md:12
    rows.append(("RAW2 raw-astrometry estimator, own sigma_b (post hoc, NOT ROBUST)", raw[0], raw[1], lab_rows(raw[0], raw[1], A), "post hoc; D15 co-estimator under EC only"))
    dlc = {"canonical": (1.1700, 0.0500), "alt": (1.1625, 0.0525)}[f]        # DLC1 RESULT.md:13
    s = math.sqrt(dlc[1] ** 2 + sb_sys ** 2)
    rows.append(("DLC1: frozen estimator on Devine's Tier 1 in-domain pairs, filed sigma_sys(b)", dlc[0], s, lab_rows(dlc[0], s, A), "post hoc DR4 sample"))
    for r4 in S4["rows"]:
        if r4["name"] in ("Devine T1", "Devine T3", "Bayraktar E2"):
            rows.append((f"{r4['name']} (Zenodo, DR4; S4 arithmetic, sigma_b {r4['sigma_b']})", r4["gamma"], r4["sigma_b"],
                         lab_rows(r4["gamma"], r4["sigma_b"], A), "BLOCKED: not D15 (QW13 10.11 / 11.5)"))
    ALT[f] = rows
    print(f"  {f} (anchor {A}):")
    for name, g, s, l, adm in rows:
        print(f"     {name}: gamma {g:.4f}, sigma {s:.5f} -> {l}  [{adm}]")

reg = {f: [r for r in ALT[f] if ("robustness" in r[0] or "AQUAL" in r[0] or "ladder" in r[0] or "NSS-off" in r[0] or "PARALLEL" in r[0])] for f in FOOT}
for f in FOOT:
    check(f"D {f}: no registered pre-release alternative (robustness, AQUAL anchors, ladder rungs, NSS-off entry, parallel sub-fit) reads LF",
          all(r[3] != "LAW_FIRST_EXCLUDED" for r in reg[f]))
# S4 rows reproduce the sweep's printed labels on the canonical anchor
s4ok = all(lab_rows(r["gamma"], r["sigma_b"], 1.1614) == r["label"] for r in S4["rows"])
check("D S4 sweep labels reproduced on the canonical anchor (information only)", s4ok)
raw_alt = [r for r in ALT["alt"] if r[0].startswith("RAW2")][0][3]
raw_can = [r for r in ALT["canonical"] if r[0].startswith("RAW2")][0][3]
check("D RAW2 labels reproduced (RESULT.md:14 UNDECIDED / LAW_FIRST_EXCLUDED)", raw_can == "UNDECIDED" and raw_alt == "LAW_FIRST_EXCLUDED")

# ---------------------------------------------------------------- E. ARA3:53 read literally (the SC words)
print("\n[E] ARA3 FROZEN_CRITERIA.md:53 read literally: 'bare law survives this test' is the SCREENED_EXCLUDED line")
for f in FOOT:
    x = IN[f]
    need = (x["g"] - 1) / 3
    ssys_need = math.sqrt(need ** 2 - x["sfit"] ** 2) if need > x["sfit"] else float("nan")
    print(f"  {f}: filed label {x['label']} (not SC); SC needs sigma_b <= {need:.6f}; with DR4's sigma_fit {x['sfit']} that is "
          f"sigma_sys <= {'impossible (sigma_fit alone exceeds it)' if math.isnan(ssys_need) else f'{ssys_need:.6f}'} against the floor 0.020")
    check(f"E {f}: no SC label with DR4 in hand at sigma_sys >= 0.020 (ARA3 literal reading)",
          math.isnan(ssys_need) or ssys_need < FLOOR)

# ---------------------------------------------------------------- F. which footing is nearer, and what moves
print("\n[F] distances per footing (filed sigma_b unless stated)")
for f in FOOT:
    x = IN[f]; A = x["A"]; g = x["g"]; s_b = x["s_b"]
    smin = math.sqrt(x["sfit"] ** 2 + FLOOR ** 2)
    gN = 1.0 + 0.5 * (20e3 * 1.495978707e11 / (24 * 3.0857e16)) ** 2
    print(f"  {f}: z_A {(A - g) / s_b:+.6f} (shortfall {3 - (A - g) / s_b:.6f} sigma_b); z_N {(g - 1) / s_b:+.6f}; "
          f"margin to the SC (FAIL) edge {(1 + 3 * s_b - g) / s_b:.6f} sigma_b")
    print(f"     gamma_hat a PASS needs: <= {A - 3 * s_b:.6f} at the filed sigma_b; <= {A - 3 * smin:.6f} at DR4's sigma_fit with "
          f"the floor; <= {A - 3 * FLOOR:.6f} at sigma_fit -> 0 ({(g - (A - 3 * FLOOR)) / x['sfit']:.3f} sigma_fit below today)")
    print(f"     anchor a PASS would need at the filed gamma_hat: A >= {g + 3 * s_b:.6f} (filed sigma_b) / {g + 3 * smin:.6f} "
          f"(floor, DR4 sigma_fit); guard {om.GUARD}; Arm A band top {1.1814 if f == 'canonical' else 1.2267}")
    print(f"     a datum on form B's sealed value (gamma - 1 = {gN - 1:.6e}, L* = 24 pc) at the filed sigma_b: "
          f"z_A {(A - gN) / s_b:+.6f} -> {lab_rows(gN, s_b, A)}; Newton-truth threshold sigma_b <= (A-1)/3 = {(A - 1) / 3:.6f}")

# ---------------------------------------------------------------- G. commit order
print("\n[G] commit order (first commit of each file; read-only git)")
CO = [("DP3 frozen criteria (label semantics, floor)", "dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md"),
      ("scorer dr4_outcome_map.py", SCORER),
      ("Carl's decision 11-15: form B's DR4 headline = 11-05 rows", "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md"),
      ("registered primary fit (gamma_hat on record)", REL + "/pipeline_dr4.log"),
      ("ARA3 frozen criteria (G15 row text)", "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md"),
      ("registered DR4 label (outcome map)", REL + "/outcome_map_dr4.out"),
      ("DR4RVV2 criteria (RV-quiet lists)", "closure_2026_12_07/DR4RVV2_revised_epoch_rv_veto_prereg/FROZEN_CRITERIA.md"),
      ("PRX1 (G15 PASS cell for D15)", "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"),
      ("Carl's decision 12-09b: PRX1 adopted", "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"),
      ("RAW2 criteria", "closure_2026_12_09/RAW2_g2_raw_gaia/FROZEN_CRITERIA.md"),
      ("Carl's decision 12-09d: RAW2 co-registered for D15, rule EC", "closure_2026_12_08/CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md"),
      ("QW13 DR5 pre-registration", "qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md")]
T = {}
for name, p in CO:
    s, t = git_first(p)
    T[name] = t
    print(f"  {s}  {name}  ({p})")
tfit = T["registered primary fit (gamma_hat on record)"]
check("G pre-data texts (DP3 criteria, scorer, Carl's 11-15 decision) precede the registered fit",
      all(T[n] is not None and T[n] < tfit for n in ("DP3 frozen criteria (label semantics, floor)", "scorer dr4_outcome_map.py",
                                                    "Carl's decision 11-15: form B's DR4 headline = 11-05 rows")))
check("G every post-release reading (DR4RVV2, PRX1, RAW2, 12-09d, QW13) follows the registered DR4 label",
      all(T[n] is not None and T[n] > T["registered DR4 label (outcome map)"] for n in
          ("DR4RVV2 criteria (RV-quiet lists)", "PRX1 (G15 PASS cell for D15)", "RAW2 criteria",
           "Carl's decision 12-09d: RAW2 co-registered for D15, rule EC", "QW13 DR5 pre-registration")))
print(f"  note: ARA3's row text follows the registered fit by {(T['ARA3 frozen criteria (G15 row text)'] - tfit) / 60:.0f} min "
      f"and precedes the label commit by {(T['registered DR4 label (outcome map)'] - T['ARA3 frozen criteria (G15 row text)']) / 60:.0f} min")

# ---------------------------------------------------------------- H. pins
print("\n[H] pins (file:line contains the excerpt)")
PINS = [
    ("closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md", 53, 'are those of survival for Arm A ("bare law survives this test")'),
    (SCORER, 39, '"LAW_FIRST_EXCLUDED": "Newton side: v3s survives (not confirmed)'),
    (SCORER, 40, '"SCREENED_EXCLUDED": "boost side: v3s EXCLUDED (screened / medium-first reading); bare law survives this test"'),
    ("dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md", 15, "computed as max(0.020,"),
    ("dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md", 25, "law-first anchor = Arm A floor 1.1614 canonical / 1.1917 alt"),
    ("dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md", 26, "k = 3."),
    ("dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md", 34, "5. Robustness (A3.2): if step 4 gave a verdict"),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 81, 'LAW_FIRST_EXCLUDED ("v3s survives", Newton side) if anchor - gamma-hat >= 3 sigma_b;'),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 97, "applied to a Gaia release after DR4 (DR5)."),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 99, "from DR4 data in hand is post hoc (DR4's gamma-hat is known) and reads as information only."),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 102, "same anchors (1.1614 / 1.1917) and k = 3"),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 121, "| LAW_FIRST_EXCLUDED (Newton side) | **PASSES**"),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 122, "| SCREENED_EXCLUDED (boost side) | **FAILS**"),
    ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 125, "| no D15 (today) | CANNOT BE DECIDED WITH DATA IN HAND"),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md", 9, "and its addendum A1 (4dc4ae0514) now bind."),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md", 7, "CO-REGISTERED for D15 beside the registered estimator, never replacing it."),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md", 8, "EC can only withhold a word the registered estimator would give, never give one it would not."),
    ("prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md", 34, "Form B's headline score on Gaia DR4 wide binaries is the 11-05 reading."),
    ("prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md", 37, "A Newton-side reading is survival for v3s and for form B on this row"),
    ("prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md", 40, "The settling-model rows are printed beside the headline as information, with no verdict weight for form B."),
    (REL + "/outcome_map_dr4.out", 6, "[canonical] LABEL: UNDECIDED"),
    (REL + "/outcome_map_dr4.out", 12, "[alt] robustness (A3.2): (a) UNDECIDED, (e) SCREENED_EXCLUDED, (g2) UNDECIDED"),
    (REL + "/outcome_map_dr4.out", 13, "[alt] LABEL: UNDECIDED"),
    (REL + "/pipeline_dr4.log", 126, "catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475"),
    (REL + "/pipeline_dr4.log", 155, "catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487"),
    (REL + "/pipeline_dr4.log", 137, "proj-PARALLEL gamma_inf = 1.0100 +- 0.0587"),
    (REL + "/pipeline_dr4.log", 166, "proj-PARALLEL gamma_inf = 1.0825 +- 0.0662"),
    (REL + "/NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md", 1, "the frozen pipeline's anisotropy split mixes two sky frames"),
    (REL + "/arm_c_dr4.out", 2, "z_C = (gamma_hat - 1.000)/sigma_tot = +2.99"),
    ("prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md", 626, '"**Consistent with H**" requires |z_H| < 2'),
    ("prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md", 646, "of sigma_sys may be used to claim it."),
    ("qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/REPORT.md", 20, "(`z_A = +0.380 / +0.598` against a"),
    ("qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/REPORT.md", 84, "| PASS edge `A - 3 sigma_b` | `0.9726665570` | `1.0201039336` |"),
    ("qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/REPORT.md", 88, "**`0.007966666667`** | **`0.011400000000`**"),
    ("qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/REPORT.md", 62, "| canonical | `0.045833333333333316` | `0.007966666666666677` | **NO** | `1.0807` | `1.1375` |"),
    ("qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/REPORT.md", 63, "| alt | `0.05249999999999999` | `0.011400000000000002` | **NO** | `1.09585` | `1.1575` |"),
    ("qwen_4_push/AGENTS_2026_12_12/QW12_G15_BOTH_READINGS/REPORT.md", 27, "**`79.26`** | **B favoured** |"),
    ("qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md", 489, "3. **No re-tuning.** The anchors `1.1614 / 1.1917`"),
    ("qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md", 491, "A change is a new dated registration before the data,"),
    ("qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md", 493, "4. **No use of the QW12 head-to-head as a DR5 input.**"),
    ("qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md", 513, "11. **No sample built from DR4 data in hand.**"),
    ("qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/FROZEN_CRITERIA.md", 536, "5. **The sample is not D15:** it is a Gaia release at or before DR4"),
    ("qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md", 1053, "**not before the end of 2030**"),
    ("qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md", 1308, "Two Zenodo-only Gaia DR4 wide-binary tests appeared"),
    ("deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md", 124, "not before the end of 2030."),
    ("closure_2026_12_09/RAW2_g2_raw_gaia/RESULT.md", 14, "| **RAW2 label, as frozen** | **UNDECIDED** | **LAW_FIRST_EXCLUDED** |"),
    ("closure_2026_12_09/RAW2_g2_raw_gaia/RESULT.md", 15, "**NOT ROBUST**"),
    ("closure_2026_12_08/DLC1_devine_catalogue_like_for_like/RESULT.md", 13, "**1.1700 +- 0.0500** (canonical) and **1.1625 +- 0.0525** (alt)"),
    ("closure_2026_12_07/DR4RVV2_revised_epoch_rv_veto_prereg/RESULT.md", 26, "| Q2 canonical | 1,673 | 1.0475 +- 0.100 |"),
    ("closure_2026_12_07/DR4RVV2_revised_epoch_rv_veto_prereg/RESULT.md", 27, "| Q2 alt | 1,673 | 1.0200 +- 0.095 |"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md", 143, "read PASSES for form B only by excluding form B (above)."),
    ("README.md", 29, "| G15 | NOT DECIDED |"),
]
if MUT:
    PINS.append(("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md", 121,
                 "| UNDECIDED (Newton side) | **PASSES**"))      # planted false pin (M4)
bad = 0
for p, ln, ex in PINS:
    try:
        line = (ROOT / p).read_text(encoding="utf-8").splitlines()[ln - 1]
    except Exception as e:      # noqa: BLE001
        line = f"<unreadable: {e}>"
    ok = ex in line
    bad += (not ok)
    if not ok:
        print(f"  MISS {p}:{ln}: expected {ex!r}; line is {line[:160]!r}")
check(f"H {len(PINS) - bad}/{len(PINS)} pins found at their lines", bad == 0)

# ---------------------------------------------------------------- I. mutations
if MUT:
    print("\n[I] planted mutations (each must flip a word; the checks above/below then fail, exit 1)")
    for f in FOOT:
        x = IN[f]; A = x["A"]; g = x["g"]; s_b = x["s_b"]
        margin = g - (A - 3 * s_b)
        g1 = g - 1.1 * margin                               # M1: gamma_hat moved past the LF edge by margin + 10 %
        l1 = om.label(f, g1, x["sfit"], x["sysd"])["label"]
        print(f"  M1 {f}: gamma_hat {g} -> {g1:.6f} (margin {margin:.6f} x 1.1): label {x['label']} -> {l1}"
              + ("  FLIP: G15 would read PASSES (PRX1 2(c))" if l1 == "LAW_FIRST_EXCLUDED" else ""))
        check(f"I/M1 {f}: the filed-type label stays off LAW_FIRST_EXCLUDED", l1 != "LAW_FIRST_EXCLUDED")
        A2 = g + 1.1 * 3 * s_b                              # M2: the line (anchor) moved past gamma_hat + 3 sigma_b by 10 %
        l2 = om.label(f, g, x["sfit"], x["sysd"], anchor=A2)["label"]
        print(f"  M2 {f}: anchor {A} -> {A2:.6f}: label {x['label']} -> {l2}"
              + ("  FLIP" if l2 == "LAW_FIRST_EXCLUDED" else
                 "  (no flip to LF: the (e) robustness veto of [B2] holds whatever the anchor)" if x.get("e_veto") else ""))
        if not x.get("e_veto"):
            check(f"I/M2 {f}: no anchor move makes the label LAW_FIRST_EXCLUDED", l2 != "LAW_FIRST_EXCLUDED")
        else:                                               # M2b on alt: the anchor AND sigma_sys(e) moved past their lines
            d2 = dict(x["sysd"]); sline = (g - 1.0) / 3.0            # SC fires under (e) while sigma_e <= sline
            se = math.sqrt(x["sfit"] ** 2 + x["sysd"]["e"] ** 2)
            se_new = se + 1.1 * (sline - se)                          # moved past the line by margin + 10 %
            d2["e"] = math.sqrt(se_new ** 2 - x["sfit"] ** 2)
            l2b = om.label(f, g, x["sfit"], d2, anchor=A2)["label"]
            print(f"  M2b {f}: anchor -> {A2:.6f} and sigma_sys(e) {x['sysd']['e']:.6f} -> {d2['e']:.6f} (past the SC line): label -> {l2b}"
                  + ("  FLIP" if l2b == "LAW_FIRST_EXCLUDED" else ""))
            check(f"I/M2b {f}: no anchor move plus (e) move makes the label LAW_FIRST_EXCLUDED", l2b != "LAW_FIRST_EXCLUDED")
        g3 = (A + 1) / 2 - 0.01                             # M3: gamma_hat planted below the midpoint
        a3 = analyse(f, g3, x["sfit"], x["sysd"], A)
        print(f"  M3 {f}: gamma_hat -> {g3:.6f} (< (A+1)/2): interval {'EMPTY' if a3['empty'] else 'non-empty'}, "
              f"LF hits at sigma_b >= 0.020: {a3['lf_at_or_above_floor']}" + ("  FLIP" if a3["lf_at_or_above_floor"] else ""))
        check(f"I/M3 {f}: the sigma_b scan stays free of LAW_FIRST_EXCLUDED", a3["lf_at_or_above_floor"] == 0 and a3["empty"])
    print("  M4: a false pin (PRX1:121 read as 'UNDECIDED ... PASSES') was appended to [H]")

# ---------------------------------------------------------------- words
print("\n[W] words (RHOC2 FROZEN_CRITERIA section 3)")
for f in FOOT:
    pa = IN[f]["label"] == "LAW_FIRST_EXCLUDED"
    word = "PASS-AVAILABLE" if pa else "NEEDS DATA (D15: Gaia DR5 through the frozen builder; ESA: not before the end of 2030)"
    print(f"  G15 {f}: card word NOT DECIDED (unchanged); RHOC2 word {word}")
    check(f"W {f}: no PASS-AVAILABLE with DR4 in hand", not pa)

nf = sum(1 for _, ok, _ in CHECKS if not ok)
print(f"\nCHECKS: {len(CHECKS) - nf} PASS / {nf} FAIL" + ("  (G15_MUTATE=1: failures are the planted flips)" if MUT else ""))
print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
sys.exit(1 if nf else 0)
