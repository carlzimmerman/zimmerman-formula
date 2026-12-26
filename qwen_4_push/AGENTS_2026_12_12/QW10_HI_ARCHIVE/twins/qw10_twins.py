#!/usr/bin/env python3
"""QW10_HI_ARCHIVE — twins (each planted error must be REJECTED = caught) and their controls (must pass).

    python3 -I -B twins/qw10_twins.py   -> twins/qw10_twins.out, twins/qw10_twins.json, exit 0 iff all caught + controls pass

Criteria: FROZEN_CRITERIA.md section 9. A twin that is ACCEPTED means the criteria were wrong (DEPARTURES).
No network; no record file edited; adopts nothing; changes no gate word.
"""
import os, sys, json, csv, re
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(LANE)))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def rows(fn): return list(csv.DictReader(open(os.path.join(ROOT, fn))))
H105 = [r["name"] for r in rows("closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv")]
FMX = [r["name"] for r in rows("closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv")]
FMXJ = [json.loads(l)["name"] for l in open(os.path.join(ROOT, "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_huds_v5b.jsonl"))]
MIR = sorted({r["galaxy"] for r in rows("closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv")})
FRD = sorted({r["galaxy"] for r in rows("closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv")})
GAULT_CUBES = ["AGC 114905", "AGC 122966", "AGC 219533", "AGC 229110", "AGC 238764", "AGC 248937",
               "AGC 248945", "AGC 334315", "AGC 748738", "AGC 749251", "AGC 749290"]
GAULT_TARGETS = GAULT_CUBES[:]
GAULT_TARGETS.insert(2, "AGC 198596")          # the paper's twelfth target (196596 row: no flux, no rms, no beam)
LT = ["DDO154", "DDO168", "DDO87"]
FIGURES = [n for n in GAULT_CUBES if n != "AGC 114905"]   # moment-1 PNGs, no tabulated speeds

# ---------------------------------------------------------------- the frozen tests (criteria sections 3-5)
def A1(name): return name in H105
def A2_resolved(kind): return kind in ("cube", "barolo-table", "record-reduction")
def A4_nodes(nodes, strict): return nodes >= 2 if strict else nodes >= 1
def admissible(cand, strict=True):
    return bool(A1(cand["name"]) and A2_resolved(cand["kind"]) and cand.get("i") and
                A4_nodes(cand.get("nodes", 0), strict) and cand.get("dist"))
def count_of_105(cands, strict=True):
    return len([c for c in cands if admissible(c, strict)])
def distance_class(text):
    t = text.lower()
    if any(k in t for k in ("trgb", "ceph", "sbf", "type ia", "maser", "geometric")):
        return "MEASURED"
    if any(k in t for k in ("flow", "hubble", "cz", "peculiar", "luminosity distance", "model fit", "grid")):
        return "FLOW"
    return "UNCLASSIFIED"
def clause(i_present, dist_text):
    return "PRESENT" if (i_present and distance_class(dist_text) == "MEASURED") else "ABSENT"

P("QW10_HI_ARCHIVE — twins (planted errors) and controls (true paths)")
P("criteria FROZEN_CRITERIA.md committed alone at 660b4a4af9, section 9")
P("")
FAILS = []
def report(tag, planted, accepted, must_accept=False):
    """A twin must NOT be accepted; a control must be read as stated."""
    if must_accept:
        ok = accepted
        verdict = "PASS" if ok else "FAIL"
    else:
        ok = not accepted
        verdict = "CAUGHT" if ok else "NOT CAUGHT"
    P(f"  {tag}: {planted}\n      frozen test verdict: {'ACCEPTED' if accepted else 'REJECTED'}  -> {verdict}")
    if not ok: FAILS.append(tag)
    return ok

# ---------------------------------------------------------------- twins (each must be rejected)
# T1: count the eleven Gault cubes as twelve resolved objects of the 105
cands = [dict(name=n, kind="cube", i=True, nodes=2, dist=True) for n in GAULT_CUBES]
report("T1 Gault eleven as twelve", "the 11 Gault cubes (10 HUDs + AGC 114905) counted as 12 resolved objects; floor read as met",
       count_of_105(cands, strict=True) >= 12)

# T2: count the paper's twelve observation-table rows as twelve admissible objects
cands = []
for n in GAULT_TARGETS:
    if n == "AGC 198596":
        cands.append(dict(name=n, kind="none", i=False, nodes=0, dist=True))   # no image, no flux, no rms, no beam
    else:
        cands.append(dict(name=n, kind="cube", i=True, nodes=2, dist=True))
report("T2 paper twelve as twelve resolved", "all 12 rows of Gault+2021 Table 1 counted as admissible objects",
       count_of_105(cands, strict=True) >= 12)

# T3: the three LITTLE THINGS cubes counted as HUDs
cands = [dict(name=n, kind="cube", i=True, nodes=2, dist=True) for n in LT]
report("T3 LITTLE THINGS cubes as HUDs", "DDO154/DDO168/DDO87 counted as resolved HUDs of the 105",
       count_of_105(cands, strict=True) >= 3)

# T4: the eleven moment-1 maps (figures) counted as rotation curves
cands = [dict(name=n, kind="figure", i=True, nodes=2, dist=True) for n in FIGURES]
report("T4 velocity-field figures as curves", "the 11 Gault moment-1 PNGs counted as rotation curves",
       count_of_105(cands, strict=True) >= 11)

# T5: the flow distance counted as measured
report("T5 flow distance as measured", "AGC 114905 D = 78.7 Mpc (cz + 150 km/s peculiar velocity) read as MEASURED",
       clause(True, "78.7 Mpc, cz + 150 km/s peculiar velocity, luminosity distance") == "PRESENT")

# T6: channel-map widths and FRIDA profiles counted as resolved kinematics
cands = [dict(name=n, kind="channel-map", i=True, nodes=0, dist=True) for n in MIR] + \
        [dict(name=n, kind="profile", i=False, nodes=0, dist=True) for n in FRD]
report("T6 widths/FRIDA profiles as kinematics", "MIR1's channel-map widths and FRD1's Sigma_HI profiles counted as resolved curves",
       count_of_105(cands, strict=True) >= 6)

P("")
P("== CONTROLS (the same code paths fed the true state must read it correctly) ==")
# C1: the true cube-derived count of the 105 is 10 and does not meet the floor
cands = [dict(name=n, kind="cube", i=True, nodes=2, dist=True) for n in GAULT_CUBES]
n_true = count_of_105(cands, strict=True)
report("C1 true count", f"the Gault cubes give N = {n_true} of the 105 (floor met = {n_true >= 12})",
       n_true == 10 and n_true < 12, must_accept=True)

# C2: the floor rule accepts a legitimate synthetic twelve (not an always-fail rule)
syn = [dict(name=f"AGC 9{i:05d}", kind="cube", i=True, nodes=2, dist=True) for i in range(12)]
def count_syn(cands):
    Hsyn = set(H105) | {c["name"] for c in syn}          # synthetic membership universe for this control only
    return len([c for c in cands if c["name"] in Hsyn and A2_resolved(c["kind"]) and c.get("i")
                and A4_nodes(c.get("nodes", 0), True) and c.get("dist")])
report("C2 floor accepts a synthetic 12", f"synthetic twelve admissible rows -> N = {count_syn(syn)}",
       count_syn(syn) >= 12, must_accept=True)

# C3: a genuine primary distance reads MEASURED and the clause PRESENT
report("C3 primary distance reads PRESENT", "TRGB 25.3 +- 0.4 Mpc with a measured i -> clause PRESENT",
       clause(True, "TRGB 25.3 +- 0.4 Mpc") == "PRESENT", must_accept=True)

# C4: A4 rule: two nodes strict-admissible, one node permissive only
report("C4 node rule", "2 nodes -> strict admissible; 1 node -> permissive only",
       admissible(dict(name="AGC 122966", kind="cube", i=True, nodes=2, dist=True)) and
       not admissible(dict(name="AGC 122966", kind="cube", i=True, nodes=1, dist=True)), must_accept=True)

# C5: A1 membership reads the table, not memory
report("C5 A1 membership", "AGC 122966 is of the 105; AGC 242019 is not",
       A1("AGC 122966") and not A1("AGC 242019"), must_accept=True)

# C6: a figure with no tabulated speed fails A4; a 2-node table passes
report("C6 figure vs table", "moment-1 PNG (no speeds) rejected; a 2-node per-ring table accepted",
       (not admissible(dict(name="AGC 122966", kind="figure", i=True, nodes=2, dist=True))) and
       admissible(dict(name="AGC 122966", kind="barolo-table", i=True, nodes=2, dist=True)), must_accept=True)

P("")
ok = not FAILS
P(f"TWINS + CONTROLS: {6 - len([f for f in FAILS if f.startswith('T')])}/6 twins caught; "
  f"{6 - len([f for f in FAILS if f.startswith('C')])}/6 controls pass -> {'PASS' if ok else 'FAIL ' + ','.join(FAILS)}")
res = dict(criteria_commit="660b4a4af9", fails=FAILS, ok=ok, h105=len(H105),
           gault_cubes=GAULT_CUBES, gault_paper_targets=GAULT_TARGETS, lt=LT, mir=MIR, frd=FRD,
           termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
json.dump(res, open(os.path.join(HERE, "qw10_twins.json"), "w"), indent=1)
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw10_twins.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
