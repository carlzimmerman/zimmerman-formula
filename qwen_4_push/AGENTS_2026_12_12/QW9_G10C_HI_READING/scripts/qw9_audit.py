#!/usr/bin/env python3
"""QW9_G10C_HI_READING — audit of the whole record for resolved 2-D HI data meeting PRX1's D10c, and the
G10c reading on whatever admissible data the record holds.

    python3 -I -B scripts/qw9_audit.py            -> qw9_audit.out, QW9_G10C_HI_READING_results.json

Criteria: FROZEN_CRITERIA.md, committed alone at f7480c52f6 before this script existed.
Reuse, read only: hiw1.py (the forward model, imported through inc2 exactly as HCR1 does), HCR1's committed
hcr1_table.csv / hcr1.json. No record file is edited; no network; footings never pooled; kappa = 1/2, 5.41 and
L* FITTED. Adopts nothing; changes no gate word.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, csv, hashlib, io, contextlib, time
import numpy as np
from scipy.optimize import brentq

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(LANE)))   # LANE/../../.. = repo root
C19 = os.path.join(ROOT, "closure_2026_11_19")
LINE = -0.10
FLOOR_N = 12
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

REL = {
 "hiw1_py": "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py",
 "hiw1_table": "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv",
 "inc2_py": "closure_2026_11_19/INC2_udg_inclination_selection/inc2.py",
 "leisman_tsv": "real_research/data/alfalfa_huds_leisman2017.tsv",
 "hcr1_table": "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv",
 "hcr1_json": "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json",
 "hcr1_criteria": "closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md",
 "hrc1_inputs": "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv",
 "hrc1_table": "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_table.csv",
 "fmx1_table": "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv",
 "fmx1_jsonl": "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_huds_v5b.jsonl",
 "fmx1_result": "closure_2026_12_09/FMX1_controlled_hud_forward_model/RESULT.md",
 "rhc1_table": "closure_2026_12_09/RHC1_resolved_hud_kinematics/rhc1_table.csv",
 "rhc1_targets": "closure_2026_12_09/RHC1_resolved_hud_kinematics/targets.csv",
 "rhc1_result": "closure_2026_12_09/RHC1_resolved_hud_kinematics/RESULT.md",
 "rhc1_avail": "closure_2026_12_09/RHC1_resolved_hud_kinematics/AVAILABILITY.md",
 "mir1_table": "closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv",
 "mir1_result": "closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/RESULT.md",
 "frd1_table": "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv",
 "frd1_results": "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1_results.json",
 "raw10_table": "closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv",
 "rc2_criteria": "closure_2026_12_10/RAW_CUBE2_17a210_huds/FROZEN_CRITERIA.md",
 "hip1_targets": "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/plan/targets_ranked_97.csv",
 "tlt1_table": "closure_2026_12_10/TLT1_hud_tilt_audit/tlt1_table.csv",
 "wrb1_a": "closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/wrb1_tableA.csv",
 "wrb1_b": "closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/wrb1_tableB.csv",
 "prereg": "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
 "cla_sheet": "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md",
 "udl1_note": "closure_2026_11_19/UDL1_udg_kinematics_literature/NOTE.md",
 "owndec": "closure_2026_12_07/OWNER_DECISION_2026-12-07c_HUD_RESOLVED_CURVES_FETCH.md",
 "qa4_join": "qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/REPORT.md",
}
SHA = {}
for k, rel in REL.items():
    p = os.path.join(ROOT, rel)
    SHA[k] = hashlib.sha256(open(p, "rb").read()).hexdigest()
P("QW9_G10C_HI_READING — D10c audit over the whole record + the G10c reading on the admissible resolved-HI data")
P("criteria FROZEN_CRITERIA.md committed alone at f7480c52f6, before this script existed")
P("")
P("== K6 PINS (sha256 of every input; the same values are recorded in SOURCES.md) ==")
for k in sorted(REL):
    P(f"  {k:14s} {SHA[k]}  {REL[k]}")

# ------------------------------------------------------------------ read-only reuse (HCR1's own modules)
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(C19, "INC2_udg_inclination_selection"))
with contextlib.redirect_stdout(io.StringIO()):
    import inc2 as I                 # imports hiw1 as H (HUD rows, forward model, gl, boot_median)
H = I.H
A0 = {"canonical": H.A0["canonical"], "alt": H.A0["alt"]}

def rows(fn):
    return list(csv.DictReader(open(fn)))
HCR = {r["name"]: r for r in rows(os.path.join(ROOT, REL["hcr1_table"]))}
H105 = list(HCR.keys())
assert len(H105) == 105, len(H105)
J = json.load(open(os.path.join(ROOT, REL["hcr1_json"])))
PM_J = {}
for f, v in J["corner_J"].items():
    Pm = dict(v["Pm"])
    if isinstance(Pm["inc"], list): Pm["inc"] = tuple(Pm["inc"])
    PM_J[f] = Pm
RT_J = float(PM_J["canonical"]["rt"])
HUDBY = {h["name"]: h for h in H.HUD}
assert len(HUDBY) == 105
FMX = {r["name"]: r for r in rows(os.path.join(ROOT, REL["fmx1_table"]))}
FMXJ = {json.loads(l)["name"]: json.loads(l) for l in open(os.path.join(ROOT, REL["fmx1_jsonl"]))}
RHC = {r["name"]: r for r in rows(os.path.join(ROOT, REL["rhc1_table"]))}
HRC = {r["galaxy"]: r for r in rows(os.path.join(ROOT, REL["hrc1_inputs"])) if not r["galaxy"].startswith("#")}
MIRN = sorted({r["galaxy"] for r in rows(os.path.join(ROOT, REL["mir1_table"]))})
FRDN = sorted({r["galaxy"] for r in rows(os.path.join(ROOT, REL["frd1_table"]))})
RAW10N = [r["name"] for r in rows(os.path.join(ROOT, REL["raw10_table"])) if r["kind"] == "hud"]
HIP1ROWS = rows(os.path.join(ROOT, REL["hip1_targets"]))
HIP1N = [("AGC " + r["AGC"]) for r in HIP1ROWS]
NSUB = sum(1 for r in HIP1ROWS if r["in_subset"].strip() == "1")
NRES = sum(1 for r in HIP1ROWS if r["reserve"].strip() == "1")

# ------------------------------------------------------------------ law + delta helpers
def law_g(gN, foot):
    a0 = A0[foot]
    return float(H.gl(np.array([gN / a0]))[0]) * a0
def delta(V, gN, R, foot):
    return math.log10((V * 1e3) ** 2 / R / law_g(gN, foot))
def row_ctx(name, Pm):
    h = HUDBY[name]; gN, R, _ = H.hud_pred(h, "N", "canonical", Pm); return h, gN, R
def delta_pop(name, foot):
    """HCR1's J corner, population inclination path (HCR1's own code path, reproduced)."""
    Pm = PM_J[foot]; h, gN, R = row_ctx(name, Pm)
    p = I.pci("T35", 2.5 * I.k_ind, None, None)
    V = I.hud_vc_w(h, p, Pm, True)
    return delta(V, gN, R, foot), V
def delta_meas(name, foot, i_meas, rt_used):
    """D10c's substitution: measured i and measured R_t replace the population values; all else at J."""
    Pm = PM_J[foot]; h, gN, R = row_ctx(name, Pm)
    rt = RT_J if rt_used is None else rt_used
    Vf = H.solve_vf_fixed(h["W"], math.sin(math.radians(i_meas)), Pm["sig"], rt, Pm["adc"])
    x = R / H.hud_R50HI(h, Pm)
    V = Vf * (1 - math.exp(-x / rt))
    return delta(V, gN, R, foot), V
def boot(d, s):
    return H.boot_median(list(d), list(s))

# ------------------------------------------------------------------ the inventory (A1..A5 per object)
INV = []
def add(name, cls, source, resolved, i_meas, i_how, nodes, dist, note, strict_ok=True):
    a1 = name in HUDBY
    strict = bool(a1 and resolved and i_meas and nodes >= 1 and dist and nodes >= 2 and strict_ok)
    perm = bool(a1 and resolved and i_meas and nodes >= 1 and dist)
    INV.append(dict(name=name, cls=cls, source=source, A1=a1, A2=bool(resolved), A3=bool(i_meas),
                    A4=bool(nodes >= 1), A5=bool(dist), nodes_=int(nodes), i_how=i_how,
                    strict=strict, permissive=perm, note=note))

RESOLVED_NAMES = set()
for nm in sorted(FMX):
    RESOLVED_NAMES.add(nm)
    if nm == "AGC 114905": continue
    d = FMXJ.get(nm, {}); r = FMX[nm]
    add(nm, "Gault+2021 cube, FMX1 v5b fit", REL["fmx1_table"], True, True,
        f"kinematic 3-D fit, i_med {r['i_med']} [16-84 %]", 2, True,
        f"V nodes {d.get('vnodes_kpc')} kpc, Vc {d.get('Vc_med')} km/s; D {d.get('D')} Mpc; quality {r['quality']}")
m = HRC.get("AGC 748816")
if m:
    add("AGC 748816", "MALS 2026 cube, 2-ring 3D Barolo (ROT-ONLY)", REL["hrc1_inputs"], True, True,
        f"3-D Barolo i {m['i_deg']} +- {m['ei_lo']}", 1, True,
        f"one outer-ring V_rot {m['V_kms']} km/s at R {m['R_out_kpc']} kpc (R_out inferred); D {m['D_Mpc']}", strict_ok=False)
s = HRC.get("AGC 242019")
if s:
    add("AGC 242019", "Shi+2021 VLA 3D Barolo, per-ring table (T class)", REL["hrc1_inputs"], True, True,
        f"HI kinematic i {s['i_deg']}", 7, True,
        f"V {s['V_kms']} km/s at R {s['R_out_kpc']} kpc, D {s['D_Mpc']}; FRD1/FRIDA object, NOT one of the 105")
for nm, r in sorted(HRC.items()):
    if r["source"] not in ("MP2019", "MP2020"): continue
    add(nm, f"{r['source']} published 3D Barolo row", REL["hrc1_inputs"], True, True,
        f"HI-morphology i {r['i_deg']}", 1, True,
        f"flat-part V {r['V_kms']} km/s at R_out {r['R_out_kpc']} kpc; D {r['D_Mpc']} (flow)")
for nm, r in sorted(HRC.items()):
    if r["source"] != "Siljeg+2024": continue
    add(nm, "Siljeg+2024 Apertif 3D Barolo row", REL["hrc1_inputs"], True, r["i_how"] != "optical",
        f"i_how {r['i_how']}", 2, True, f"V {r['V_kms']} km/s at R_out {r['R_out_kpc']} kpc; not a row of the 105")
for nm in MIRN:
    add(nm, "Mirashi+2026 uGMRT channel-map width (MIR1)", REL["mir1_table"], False, True,
        "HI ellipse at 1 Msun/pc^2 (morphological)", 0, True,
        "V = channel-map half-width, not a rotation curve; Guo-2020 sample, not the 105")
for nm in FRDN:
    if nm in RESOLVED_NAMES: continue
    add(nm, "FRIDA I MeerKAT/VLA (FRD1)", REL["frd1_table"], False, False, "none", 0, True,
        "Sigma_HI(R) profiles only: no velocity, no inclination, no curve")

STRICT = sorted({x["name"] for x in INV if x["strict"]})
ALL_PERM = sorted({x["name"] for x in INV if x["permissive"]})
PERM = [n for n in ALL_PERM if n not in STRICT]
N_STRICT = len(STRICT)
N_PERM = len(ALL_PERM)

P("")
P("== 1. THE RECORD'S RESOLVED-HI INVENTORY, one row per candidate object (A1-A5) ==")
P(f"{'object':26s} {'A1':3s} {'A2':3s} {'A3':3s} {'A4':3s} {'A5':3s} {'nodes':5s} {'strict':6s} {'perm':4s}  class")
for x in sorted(INV, key=lambda y: (not y["strict"], not y["permissive"], y["name"])):
    P(f"{x['name']:26s} {'Y' if x['A1'] else 'n':3s} {'Y' if x['A2'] else 'n':3s} {'Y' if x['A3'] else 'n':3s} "
      f"{'Y' if x['A4'] else 'n':3s} {'Y' if x['A5'] else 'n':3s} {x['nodes_']:5d} "
      f"{'YES' if x['strict'] else '-':6s} {'YES' if x['permissive'] else '-':4s}  {x['cls']}")
P("")
P("== 2. WHAT EACH CLASS IS, AND WHY A NON-ADMISSIBLE DATASET IS NOT ADMISSIBLE ==")
CLASSES = [
 ("Gault+2021 public cubes (11 reduced VLA cubes: 10 of the 105 + AGC 114905)",
  "ADMISSIBLE (10 of the 105). Interferometric cubes, 15-18 arcsec beams, 3.9 km/s channels; per-object kinematic 3-D fits on record (RHC1 v1 and FMX1 v5b) give i and two velocity nodes; flow distances on record."),
 ("MP2019 / MP2020 published rows (six HUDs incl. AGC 114905)",
  "ADMISSIBLE for the same five objects as the cubes (a different reduction of the same data); AGC 114905 is the D10c companion, not one of the 105."),
 ("Shi+2021 AGC 242019 per-ring table (7 rings)",
  "NOT ADMISSIBLE under A1: AGC 242019 is an FRD1/FRIDA object, not one of the 105 (QW4_A4_HUD_JOIN's partition: 115 = 105 + 9 FRIDA + AGC 114905)."),
 ("MALS 2026 AGC 748816, 2-ring 3D Barolo",
  "ADMISSIBLE ONLY PERMISSIVELY: one outer-ring ROT-ONLY speed at an inferred radius, no curve (A4 strict fails)."),
 ("Siljeg+2024 Apertif seven UDGs",
  "NOT ADMISSIBLE under A1: none is a row of the 105; one row's tilt is optical, not HI."),
 ("Mirashi+2026 six (MIR1)",
  "NOT ADMISSIBLE under A2/A4: channel-map half-widths, not rotation curves; also not rows of the 105."),
 ("FRIDA I twelve (FRD1)",
  "NOT ADMISSIBLE under A2/A3/A4: Sigma_HI(R) profiles only; no velocity, inclination or curve (RHC1 AVAILABILITY class N)."),
 ("WRB1 public resolved samples (WALLABY PDR2, SPARC)",
  "NO HUD-LIKE OBJECTS: 1 of 236 WALLABY 3-D models and 2 SPARC galaxies pass the UDG-like cut; 0 are rows of the 105."),
 ("RAW10 91-row rebuild",
  "NOT ADMISSIBLE under A2: ALFALFA single-dish W50 plus DR10 optical axis ratios; no interferometric velocity field."),
 ("RAW_CUBE2 17A-210 (10 further HUDs of the 105)",
  "NO DATA ON DISK under A2: criteria frozen, NRAO restores requested, out/ holds only the K0 control on AGC 114905's existing cube; no per-galaxy i or V exists."),
 ("HIP1 16-target HI programme",
  "PROSPECTIVE under A2: targets frozen before any resolved data exist for them; the note itself says counting them as D10c is the owner's decision."),
 ("AGC 114905 (record C+D cube; Gault cube; MP2022/MP2024)",
  "D10c COMPANION ROW: measured i on record (MP2022 32 +- 3, MP2024 31 +- 2, cube fits 25-38 deg); distance 78.7 Mpc is a flow distance (no primary distance exists)."),
]
for cls, why in CLASSES:
    P(f"  {cls}\n      -> {why}")

P("")
P("== 3. THE COUNT TEST (D10c's floor: >= 12 objects of the 105) ==")
P(f"  |H| (HCR1's 105 rows)                 : {len(H105)}")
P(f"  N_strict     (A1-A5 + >=2-node curve) : {N_STRICT}")
P("     " + ", ".join(STRICT))
P(f"  N_permissive (A1-A5 + >=1 node)       : {N_PERM}")
P(f"     extra: {PERM}")
P(f"  floor                                 : {FLOOR_N}")
P(f"  shortfall strict / permissive          : {FLOOR_N - N_STRICT} / {FLOOR_N - N_PERM}")
COUNT_PASS = (N_STRICT >= FLOOR_N)
P(f"  COUNT: {'PASS-ELIGIBLE' if COUNT_PASS else 'SHORT ON BOTH READINGS — no choice of strict/permissive reaches 12'}")
P(f"  cross-check: RAW10's 91-row rebuild covers {len(RAW10N)} of the 105; HIP1 freezes {NSUB} targets (+{NRES} reserves)")
P(f"               out of a ranked {len(HIP1N)}; neither contributes a resolved 2-D HI inclination or curve today.")


P("")
P("== 4. THE AGC 114905 CLAUSE (measured inclination and distance, from such data) ==")
I_SRC = [("MP2022 (2112.00017) 3-D Barolo", 32.0, 3.0, "UDL1 NOTE row 22 (committed transcription)"),
         ("MP2024 (2404.06537) HI + GTC deep image", 31.0, 2.0, "UDL1 NOTE row 23; HCR1_CRITERIA.md sect. 4"),
         ("Gault+2021 cube, FMX1 v5b posterior", 37.67, 4.2, "fmx1_table.csv i_med [16-84 %]"),
         ("Gault+2021 cube, RHC1 v1", 35.7, 5.7, "rhc1_table.csv i_v1 +- e_i_v1"),
         ("record C+D cube, RAW_CUBE", 25.0, 4.0, "RAW_CUBE2 out/rc2_measure_agc114905_CD.out")]
for s_, i_, e_, src in I_SRC:
    P(f"  i = {i_:5.2f} +- {e_:4.2f} deg  [{s_}]  <- {src}")
P("  distance on record: D = 78.7 Mpc (HCR1_CRITERIA sect. 4 / hcr1.json), 76 +- 5 (MP2020 via hrc1_inputs.csv).")
P("  TRG1: no primary (TRGB/Cepheid/SBF/SN/maser) distance exists for any HUD or FRIDA object; 78.7 is a flow distance.")
P("  CLAUSE: measured inclination PRESENT; measured distance ABSENT (flow value only).")

P("")
P("== 5. CONTROLS ==")
yy = np.logspace(-4, 4, 2001)
k0 = float(np.max(np.abs(H.gl(yy) / yy - (0.5 + np.sqrt(0.25 + 1 / yy)))))
K0_OK = k0 < 1e-12
P(f"  K0 law: max |gl(y)/y - (1/2 + sqrt(1/4 + 1/y))| = {k0:.1e}  (line 1e-12)  {'PASS' if K0_OK else 'FAIL'}")

MAXR = {"canonical": 0.0, "alt": 0.0}
BASE = {}
for foot in ("canonical", "alt"):
    d, s = [], []
    for nm in H105:
        dd, V = delta_pop(nm, foot)
        col = "D_B_can_J" if foot == "canonical" else "D_B_alt_J"
        MAXR[foot] = max(MAXR[foot], abs(dd - float(HCR[nm][col])))
        d.append(dd); s.append(HUDBY[nm]["s"])
    b = boot(d, s); BASE[foot] = dict(d=d, s=s, boot=b)
    rec = J["corner_J"][foot]["boot"]
    P(f"  K1 [{foot}] per-row recomputation vs hcr1_table: max |diff| = {MAXR[foot]:.1e} (line 1e-4; CSV rounds to 4 dp)")
    P(f"           median {b['median']:+.4f} vs hcr1.json {rec['median']:+.4f}; 95 % [{b['ci95'][0]:+.4f}, {b['ci95'][1]:+.4f}]"
      f" vs [{rec['ci95'][0]:+.4f}, {rec['ci95'][1]:+.4f}]")
K1_OK = (MAXR["canonical"] < 1e-4 and MAXR["alt"] < 1e-4
         and abs(BASE["canonical"]["boot"]["median"] - J["corner_J"]["canonical"]["boot"]["median"]) < 1e-4
         and abs(BASE["alt"]["boot"]["median"] - J["corner_J"]["alt"]["boot"]["median"]) < 1e-4
         and abs(BASE["canonical"]["boot"]["ci95"][0] - J["corner_J"]["canonical"]["boot"]["ci95"][0]) < 1e-4
         and abs(BASE["canonical"]["boot"]["ci95"][1] - J["corner_J"]["canonical"]["boot"]["ci95"][1]) < 1e-4
         and abs(BASE["alt"]["boot"]["ci95"][0] - J["corner_J"]["alt"]["boot"]["ci95"][0]) < 1e-4
         and abs(BASE["alt"]["boot"]["ci95"][1] - J["corner_J"]["alt"]["boot"]["ci95"][1]) < 1e-4)
P(f"        K1 -> {'PASS' if K1_OK else 'FAIL'}")

# K2: the edit path is neutral when it is fed the single inclination that reproduces the row's own population V
K2_MAX = 0.0
for foot in ("canonical", "alt"):
    for nm in STRICT:
        h, gN, R = row_ctx(nm, PM_J[foot])
        dd0, Vpop = delta_pop(nm, foot)
        x = R / H.hud_R50HI(h, PM_J[foot])
        Vf_t = Vpop / (1 - math.exp(-x / RT_J))
        f = lambda ideg: H.solve_vf_fixed(h["W"], math.sin(math.radians(ideg)), PM_J[foot]["sig"], RT_J,
                                          PM_J[foot]["adc"]) - Vf_t
        i_eff = brentq(f, 3.0, 89.5, xtol=1e-10)
        dd1, _ = delta_meas(nm, foot, i_eff, RT_J)
        K2_MAX = max(K2_MAX, abs(dd1 - dd0))
P(f"  K2 neutrality: the i that reproduces each row's own J-corner V, re-fed through the edit formula: max |diff| = {K2_MAX:.1e} (line 1e-4)  {'PASS' if K2_MAX < 1e-4 else 'FAIL'}")

def agc(foot, i=31.0, D=78.7, ml=1.0, he=1.33):
    Ms, Mg, R0 = 8.3e7, 1.22e9, 9.9
    V = 26.9 * math.sin(math.radians(31.0)) / math.sin(math.radians(i)); R = R0 * D / 78.7
    fm = (Ms * ml + Mg * he / 1.33) / (Ms + Mg)
    gN = (21.4e3) ** 2 / (R0 * H.KPC) * fm
    gobs = (V * 1e3) ** 2 / (R * H.KPC)
    s = math.sqrt(((2 / math.log(10)) * 2.0 / 26.9) ** 2 + 0.10 ** 2)
    return math.log10(gobs / law_g(gN, foot)), s
K5 = {}
for foot in ("canonical", "alt"):
    cen, s_ = agc(foot, 31.0, 78.7, 1.0, 1.33)
    grd = max((agc(foot, i, D, ml)[0], i, D, ml) for i in (29.0, 31.0, 33.0) for D in (77.2, 78.7, 80.2)
              for ml in (0.5, 1.0, 2.0))
    rec = J["agc114905"][foot]
    K5[foot] = (cen, grd[0])
    P(f"  K5 [{foot}] AGC 114905: central (i 31, D 78.7, M/L x1) {cen:+.4f} vs HCR1 {rec['central']:+.4f}; "
      f"grid max {grd[0]:+.4f} (i {grd[1]:.0f}, D {grd[2]}, M/L x{grd[3]}) vs HCR1 J {rec['J']:+.4f}; "
      f"s {s_:.5f} vs {rec['s']:.5f}  "
      f"{'PASS' if abs(cen - rec['central']) < 1e-4 and abs(grd[0] - rec['J']) < 1e-4 else 'FAIL'}")
K5_OK = all(abs(K5[f][0] - J["agc114905"][f]["central"]) < 1e-4
           and abs(K5[f][1] - J["agc114905"][f]["J"]) < 1e-4 for f in ("canonical", "alt"))

K4_MAX = 0.0
for nm in STRICT:
    K4_MAX = max(K4_MAX, abs(float(FMX[nm]["i_med"]) - FMXJ[nm]["i_med"]))
    K4_MAX = max(K4_MAX, abs(float(FMX[nm]["Vc_outer"]) - FMXJ[nm]["Vc_med"][-1]))
P(f"  K4 source identity FMX1 table vs JSONL (i_med, outer Vc): max |diff| = {K4_MAX:.1e} (line 5e-2: the CSV prints 1 dp)  "
  f"{'PASS' if K4_MAX < 5e-2 else 'FAIL'}")
P("  K7 column allow-list: the audit parses only named columns of the pinned tables; no free-text or unlisted field "
  "enters a number  -> PASS (by construction; every field used is named in SOURCES.md)")
P("  K8 network: NONE (no socket, no urllib, no requests; all data on disk)  -> PASS")
CHK = dict(K0=K0_OK, K1=K1_OK, K2=K2_MAX < 1e-4, K4=K4_MAX < 5e-2, K5=K5_OK)

P("")
P("== 6. MEASURED INCLINATION AND R_t PER ADMISSIBLE OBJECT (D10c's substitution) ==")
P("  i_meas: FMX1 v5b posterior median (primary; its K1L mock bias +0.072 +- 0.020 and K1V -0.611 pass)")
P("  variants: V2 = MP2020 published HI morphology (hrc1_inputs.csv); V3 = RHC1 v1 kinematic fit")
P("  R_t: exponential fit to the object's own two velocity nodes, ratio to R50,HI at the chain's H0 74")
def fit_rt(nodes, V, Vlo=None, Vhi=None):
    if len(nodes) < 2 or len(V) < 2: return None, None
    R1 = float(nodes[0]); r = float(V[1]) / float(V[0])
    if not (1.0 < r < 2.0): return None, r
    return -R1 / math.log(r - 1.0), r
MEAS = {}
for nm in STRICT:
    d = FMXJ[nm]; h = HUDBY[nm]
    rt_kpc, r = fit_rt(d["vnodes_kpc"], d["Vc_med"])
    R50 = H.hud_R50HI(h, PM_J["canonical"])
    MEAS[nm] = dict(i=float(FMX[nm]["i_med"]), i_lo=float(d["i_lo"]), i_hi=float(d["i_hi"]),
                    i_pub=float(HRC[nm]["i_deg"]) if nm in HRC else None,
                    i_v1=(float(RHC[nm]["i_v1"]) if nm in RHC and RHC[nm]["i_v1"] not in ("", None) else None),
                    rt_kpc=rt_kpc, r=r, R50=R50, rt=(rt_kpc / R50 if rt_kpc else None),
                    D=float(FMX[nm]["D_Mpc"]))
    P(f"  {nm:11s} i {MEAS[nm]['i']:5.2f} [{MEAS[nm]['i_lo']:.1f}, {MEAS[nm]['i_hi']:.1f}]  "
      f"i_pub {('%.1f' % MEAS[nm]['i_pub']) if MEAS[nm]['i_pub'] else 'n/a':>5s}  "
      f"i_v1 {('%.1f' % MEAS[nm]['i_v1']) if MEAS[nm]['i_v1'] else 'n/a':>5s}  V2/V1 {r:.4f}  "
      f"R_t {('%.2f kpc' % rt_kpc) if rt_kpc else 'not identifiable':>16s}  R50 {R50:.2f}  "
      f"R_t/R50 {('%.3f' % MEAS[nm]['rt']) if MEAS[nm]['rt'] else 'n/a'}  D {MEAS[nm]['D']}")
N_RT = sum(1 for m in MEAS.values() if m["rt"] is not None)
P(f"  R_t measured for {N_RT} of {len(STRICT)}; the rest hold RT_J = {RT_J:.4f} (listed in DEPARTURES D3)")

P("")
P("== 7. THE READING (D10c sect. 5(b): hcr1.py unchanged, the J corner, measured i and R_t substituted) ==")
def reading(nams, ivar, rtvar):
    res = {}
    for foot in ("canonical", "alt"):
        d = list(BASE[foot]["d"]); s = list(BASE[foot]["s"]); nsub = 0
        for k, nm in enumerate(H105):
            if nm not in nams: continue
            i_use = ivar(nm)
            if i_use is None: continue
            dd, _ = delta_meas(nm, foot, i_use, rtvar(nm)); d[k] = dd; nsub += 1
        res[foot] = dict(boot=boot(d, s), d=d, nsub=nsub)
    return res
rt_none = lambda nm: None
rt_measv = lambda nm: MEAS[nm]["rt"]
SETS = set(STRICT)
V1 = reading(SETS, lambda nm: MEAS[nm]["i"], rt_measv)
V1b = reading(SETS, lambda nm: MEAS[nm]["i"], rt_none)
V2 = reading(SETS, lambda nm: MEAS[nm]["i_pub"], rt_measv)
V3 = reading(SETS, lambda nm: MEAS[nm]["i_v1"], rt_measv)
V4 = reading(set(PERM), lambda nm: float(HRC[nm]["i_deg"]), rt_none)
for tag, R in (("R1 PRIMARY: measured i + measured R_t", V1), ("R1b: measured i, R_t held at J", V1b),
               ("V2: published HI-m i + measured R_t", V2), ("V3: RHC1 v1 i + measured R_t", V3),
               ("R2 permissive set (adds AGC 748816, 1 node)", V4)):
    P(f"  {tag}")
    for foot in ("canonical", "alt"):
        b = R[foot]["boot"]
        P(f"    [{foot:9s}] rows substituted {R[foot]['nsub']:2d}; 105-row median {b['median']:+.4f}  "
          f"95 % [{b['ci95'][0]:+.4f}, {b['ci95'][1]:+.4f}]  upper end vs {LINE:+.2f}: "
          f"{'REACHES' if b['ci95'][1] >= LINE else 'STANDS'}  (shift vs base {b['median'] - BASE[foot]['boot']['median']:+.4f})")
P("  R3 information (D10c sect. 5(b): 'the resolved subset alone')")
SUBSET = {}
for foot in ("canonical", "alt"):
    d, s = [], []
    for nm in STRICT:
        dd, _ = delta_meas(nm, foot, MEAS[nm]["i"], MEAS[nm]["rt"]); d.append(dd); s.append(HUDBY[nm]["s"])
    b = boot(d, s); SUBSET[foot] = dict(boot=b, d=d)
    P(f"    [{foot:9s}] n {b['n']} median {b['median']:+.4f}  95 % [{b['ci95'][0]:+.4f}, {b['ci95'][1]:+.4f}]  "
      f"upper end vs {LINE:+.2f}: {'REACHES' if b['ci95'][1] >= LINE else 'STANDS'}")
P("  R4 AGC 114905's own interval (measured i 31, D 78.7, M/L x0.5)")
R4 = {}
for foot in ("canonical", "alt"):
    dc, s_ = agc(foot, 31.0, 78.7, 0.5, 1.33)
    d31lo, _ = agc(foot, 29.0, 78.7, 0.5, 1.33); d31hi, _ = agc(foot, 33.0, 78.7, 0.5, 1.33)
    best = max((agc(foot, i, D, ml)[0], i, D, ml) for i in (29.0, 31.0, 33.0) for D in (77.2, 78.7, 80.2)
               for ml in (0.5, 1.0, 2.0))
    R4[foot] = dict(central=dc, s=s_, plus2s=dc + 2 * s_, minus2s=dc - 2 * s_, J=best[0],
                    i_band=[d31lo, d31hi], levels=dict(i=best[1], D=best[2], ml=best[3]))
    P(f"    [{foot:9s}] central {dc:+.4f} (s {s_:.4f}); +2 s {dc + 2 * s_:+.4f}; i 29/33 at D 78.7: "
      f"[{d31lo:+.4f}, {d31hi:+.4f}]; J corner {best[0]:+.4f} (i {best[1]:.0f}, D {best[2]}, M/L x{best[3]}) -> "
      f"{'REACHES' if best[0] + 2 * s_ >= LINE else 'STANDS'}")
P("  R5 information only (the record's own resolved-subset numbers, quoted not recomputed):")
P("    FMX1 v5b (direct measured V, 11 Gault cubes): median -0.580 / -0.619, word NOT EVALUABLE (DDO 87 K2)")
P("    RHC1 v1 (direct measured V, 9 quality-passing cubes): median -0.788 / -0.827, word NOT EVALUABLE")
P("    HRC1 (15 resolved rows incl. non-HUDs): -0.550 +- 0.178 / -0.583 +- 0.206, tilt-safe n 2 NOT EVALUABLE")

P("")
P("== 8. WORDS ==")
I_PRESENT = True                 # measured inclination from resolved 2-D HI (section 4)
D_PRESENT = False                # flow distance only: no primary/measured distance exists
DATUM = bool(COUNT_PASS and I_PRESENT and D_PRESENT)
DATUM_COUNT_ONLY = bool(COUNT_PASS and I_PRESENT)      # the same decision if flow distances were counted as measured
reaches = (V1["canonical"]["boot"]["ci95"][1] >= LINE and V1["alt"]["boot"]["ci95"][1] >= LINE
           and R4["canonical"]["plus2s"] >= LINE and R4["alt"]["plus2s"] >= LINE)
P(f"  datum present?  count {'YES' if COUNT_PASS else 'NO'} ({N_STRICT} strict / {N_PERM} permissive vs 12); "
  f"AGC 114905 i {'PRESENT' if I_PRESENT else 'ABSENT'}; distance {'PRIMARY/MEASURED' if D_PRESENT else 'FLOW ONLY (measured distance ABSENT)'}")
P(f"  the count alone already closes the datum: {'NO' if COUNT_PASS else 'YES'}; the distance clause closes it "
  f"independently: {'NO' if D_PRESENT else 'YES'} -> NO-DATA under both readings (strict count, or flow distances counted)")
if not DATUM:
    WORD = "NO-DATA"
elif reaches:
    WORD = "PASS"
else:
    WORD = "D10C-READS-STANDS"
P(f"  reading reaches? HUD upper ends {V1['canonical']['boot']['ci95'][1]:+.4f} / {V1['alt']['boot']['ci95'][1]:+.4f}; "
  f"AGC +2 s {R4['canonical']['plus2s']:+.4f} / {R4['alt']['plus2s']:+.4f}  -> {'REACHES' if reaches else 'DOES NOT REACH'}")
P(f"  WORD: {WORD}")

RES = dict(lane="QW9_G10C_HI_READING", date="2026-12-12", criteria_commit="f7480c52f6",
           word=WORD, line=LINE, floor=FLOOR_N,
           counts=dict(n105=len(H105), n_strict=N_STRICT, n_permissive=N_PERM,
                       strict=STRICT, extra_permissive=PERM, count_pass=COUNT_PASS,
                       raw10_hud_rows=len(RAW10N), hip1_ranked=len(HIP1N), hip1_frozen=NSUB, hip1_reserves=NRES,
                       mirashi=len(MIRN), frida=len(FRDN)),
           agc114905_clause=dict(I_SRC=[dict(source=a, i=b, e=c, note=d) for a, b, c, d in I_SRC],
                                 distance=dict(value=78.7, kind="flow", primary=False),
                                 i_present=True, d_present=False),
           inventory=INV, measured=MEAS,
           base={f: dict(boot=BASE[f]["boot"], d=BASE[f]["d"]) for f in BASE},
           reading=dict(R1=V1, R1b=V1b, V2=V2, V3=V3, R2=V4, R3=SUBSET, R4=R4,
                        R5=dict(fmx1=dict(can=-0.580, alt=-0.619, word="NOT EVALUABLE"),
                                rhc1=dict(can=-0.788, alt=-0.827, word="NOT EVALUABLE"),
                                hrc1=dict(can=-0.550, e_can=0.178, alt=-0.583, e_alt=0.206, word="NOT EVALUABLE"))),
           checks=CHK, pins=SHA, runtime_s=None,
           termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
RES["runtime_s"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(LANE, "QW9_G10C_HI_READING_results.json"), "w"), indent=1,
          default=lambda o: (list(o) if isinstance(o, tuple) else float(o)))
P("")
P(f"runtime {time.time() - T0:.0f} s")
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "qw9_audit.out"), "w").write("\n".join(OUT) + "\n")
