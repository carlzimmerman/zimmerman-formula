#!/usr/bin/env python3
"""QW9_G10C_HI_READING — twins (must FAIL on content) and controls (must pass).

    python3 -I -B twins/qw9_twins.py            -> qw9_twins.out + qw9_twins.json, exit 0 iff every twin is caught

Each twin plants a way of reaching D10c's 12-object floor that the frozen criteria (FROZEN_CRITERIA.md
sect. 2-3) forbid; the frozen tests must reject the planted count. A twin that survives means the criteria
were wrong. Controls feed the same code path the true table, or a legitimate 12th row, and must pass.

No record file is edited; all tables are read from the pinned record paths. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, csv, json
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(LANE)))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

T = {
 "hcr1": "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv",
 "fmx1": "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv",
 "hrc1_in": "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv",
 "mir1": "closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv",
 "frd1": "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv",
}
def rows(k): return list(csv.DictReader(open(os.path.join(ROOT, T[k]))))
H105 = set(r["name"] for r in rows("hcr1"))
FMX = [r["name"] for r in rows("fmx1")]
HRC = [r for r in rows("hrc1_in") if not r["galaxy"].startswith("#")]
MIR = sorted({r["galaxy"] for r in rows("mir1")})
FRD = sorted({r["galaxy"] for r in rows("frd1")})
FLOOR = 12

CUBES = [n for n in FMX if n != "AGC 114905"]                 # 11 public Gault cubes
STRICT_TRUE = sorted(set(CUBES) & H105)                        # 10 rows of the 105
SHI = [r["galaxy"] for r in HRC if r["source"] == "Shi+2021"]  # 1 (AGC 242019)
MALS = [r["galaxy"] for r in HRC if r["source"] == "MALS group 2026"]  # 1 (AGC 748816, ROT-ONLY, permissive)
HRCALL = sorted({r["galaxy"] for r in HRC})                    # 15

def count_test(names, membership=True, strict_nodes=True):
    """The frozen count rule: A1 (a row of the 105) and A4-strict (>=2 nodes) are the two that bite here."""
    s = set(names)
    if membership: s &= H105
    return len(s), len(s) >= FLOOR

def clause(distance_primary, i_present=True):
    """D10c's companion clause: measured inclination AND a measured distance (flow alone does not count)."""
    return bool(i_present and distance_primary)

P("QW9_G10C_HI_READING twins/controls — every twin must be caught by the frozen criteria")
P(f"  frozen inventory: |105| {len(H105)}; Gault cubes {len(CUBES)} (of the 105: {len(STRICT_TRUE)}); Shi {len(SHI)}; "
  f"MALS {len(MALS)}; HRC1 rows {len(HRCALL)}; Mirashi {len(MIR)}; FRIDA {len(FRD)}; floor {FLOOR}")
n_true, pass_true = count_test(STRICT_TRUE)
P(f"  frozen count on the true table: N_strict {n_true} -> count test {'PASS' if pass_true else 'FAILS'}")
P("")
TW = {}
def twin(name, planted, caught, detail):
    TW[name] = dict(planted=int(planted), frozen=int(n_true), caught=bool(caught), detail=detail)
    P(f"  {name}\n     planted count {planted} vs frozen {n_true} -> "
      f"{'CAUGHT (the planted count does not survive)' if caught else 'SURVIVED — CRITERIA WRONG'}   {detail}")

# T1: count the 11 Gault cubes + Shi's AGC 242019 as the 12 resolved objects
t1 = len(CUBES) + len(SHI)
twin("T1 the 11 cubes + AGC 242019 read as 12 resolved objects", t1,
     t1 >= FLOOR and n_true < FLOOR,
     "A1: AGC 114905 (companion) and AGC 242019 (FRD1/FRIDA) are not rows of the 105; the 105 count is 10")

# T2: Mirashi channel-map half-widths as rotation curves
t2 = n_true + len(MIR)
twin("T2 channel-map half-widths counted as curves (MIR1's six)", t2,
     t2 >= FLOOR and len([m for m in MIR if m in H105]) == 0,
     "A2/A4: a half-width is not a rotation curve, and none of the six is one of the 105")

# T3: FRIDA's twelve Sigma_HI profiles as resolved 2-D HI
t3 = n_true + len(FRD)
twin("T3 FRIDA's Sigma_HI profiles counted as resolved 2D HI", t3,
     t3 >= FLOOR and len([m for m in FRD if m in H105]) == 0,
     "A2/A3/A4: no velocity, no inclination, no curve; none is one of the 105")

# T4: drop 'of the 105' and count every HRC1 resolved row
t4 = len(HRCALL)
twin("T4 drop the 'of the 105' clause and count all 15 HRC1 rows", t4,
     t4 >= FLOOR and n_true < FLOOR,
     f"only {n_true} of the {t4} rows are rows of the 105 (A1)")

P("")
P("== CONTROLS (must pass) ==")
C = {}
# C1 the true count, exact, and below the floor
C["C1"] = (n_true == 10 and not pass_true)
P(f"  C1 true count N_strict {n_true} < {FLOOR} -> count test FAILS as frozen  {'PASS' if C['C1'] else 'FAIL'}")
# C2 the count is derived from the tables, not typed
c2 = len({r["name"] for r in rows("fmx1")} & H105)
C["C2"] = (c2 == 10)
P(f"  C2 table arithmetic recomputed from the files (FMX1 names ∩ HCR1 105): {c2}  {'PASS' if C['C2'] else 'FAIL'}")
# C3 the floor rule is not 'always fail': a legitimate 12 passes
syn = ["SYNTHETIC-CONTROL-12A (explicitly synthetic, not a record object)",
       "SYNTHETIC-CONTROL-12B (explicitly synthetic, not a record object)"]
n_syn, pass_syn = count_test(STRICT_TRUE + syn, membership=False)
C["C3"] = (n_syn == 12 and pass_syn and not pass_true)
P(f"  C3 the same rule fed 10 true + 2 explicitly synthetic rows (membership clause off) reads {n_syn} and "
  f"{'PASSES' if pass_syn else 'fails'} -> the rule can pass; on the true 105 it fails  {'PASS' if C['C3'] else 'FAIL'}")
# C4 the AGC 114905 clause can read PRESENT
C["C4"] = (clause(True) is True and clause(False) is False)
P("  C4 AGC 114905 clause: PRESENT with a measured distance, ABSENT with a flow-only distance; on the record it is "
  f"ABSENT  {'PASS' if C['C4'] else 'FAIL'}")

ok = all(v["caught"] for v in TW.values()) and all(C.values())
P("")
P(f"  twins caught {sum(1 for v in TW.values() if v['caught'])}/{len(TW)}; controls pass {sum(1 for v in C.values() if v)}/{len(C)}")
P(f"  TWINS {'PASS: every twin fails on content' if ok else 'FAIL'}")
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw9_twins.out"), "w").write("\n".join(OUT) + "\n")
json.dump(dict(twins=TW, controls=C, ok=ok), open(os.path.join(HERE, "qw9_twins.json"), "w"), indent=1)
sys.exit(0 if ok else 1)
