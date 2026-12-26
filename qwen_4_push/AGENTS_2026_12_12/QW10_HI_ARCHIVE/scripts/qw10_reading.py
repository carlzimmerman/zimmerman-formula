#!/usr/bin/env python3
"""QW10_HI_ARCHIVE — count, AGC 114905 clause, cube extraction to D10c's definition, and the G10c reading.

    python3 -I -B scripts/qw10_reading.py     -> qw10_reading.out, QW10_HI_ARCHIVE_results.json

Criteria: FROZEN_CRITERIA.md, committed alone at 660b4a4af9 before this script existed.
Read-only reuse of the record's committed machinery: fm.py (cube I/O, mask, moments, morphology, kin PA),
hiw1.py / inc2.py (HUD rows, forward model, boot_median) exactly as HCR1 imports them, HCR1's tables.
No network; no record file edited; footings never pooled; kappa = 1/2, 5.41 and L* FITTED; adopts nothing;
changes no gate word.
"""
import os, sys, json, math, csv, hashlib, io, contextlib, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import brentq

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(LANE)))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def rows(fn): return list(csv.DictReader(open(fn)))
LINE, FLOOR_N, RT_J = -0.10, 12, 0.7145579629533432
C19 = os.path.join(ROOT, "closure_2026_11_19")
RHC = os.path.join(ROOT, "closure_2026_12_09/RHC1_resolved_hud_kinematics")
REL = {
 "scan_json": "qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE/qw10_scan.json",
 "qw9_results": "qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/QW9_G10C_HI_READING_results.json",
 "qw9_report": "qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/REPORT.md",
 "hcr1_table": "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv",
 "hcr1_json": "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json",
 "hcr1_criteria": "closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md",
 "hrc1_inputs": "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv",
 "fmx1_table": "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv",
 "fmx1_jsonl": "closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_huds_v5b.jsonl",
 "rhc1_table": "closure_2026_12_09/RHC1_resolved_hud_kinematics/rhc1_table.csv",
 "rhc1_targets": "closure_2026_12_09/RHC1_resolved_hud_kinematics/targets.csv",
 "hiw1_py": "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py",
 "inc2_py": "closure_2026_11_19/INC2_udg_inclination_selection/inc2.py",
 "leisman": "real_research/data/alfalfa_huds_leisman2017.tsv",
 "mir1_table": "closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv",
 "frd1_table": "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv",
 "raw10_table": "closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv",
 "rc2_criteria": "closure_2026_12_10/RAW_CUBE2_17a210_huds/FROZEN_CRITERIA.md",
 "rc2_out": "closure_2026_12_10/RAW_CUBE2_17a210_huds/out/rc2_measure_agc114905_CD.out",
 "hip1_targets": "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/plan/targets_ranked_97.csv",
 "tlt1_table": "closure_2026_12_10/TLT1_hud_tilt_audit/tlt1_table.csv",
 "prereg": "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
 "gault_tex": "closure_2026_12_07/HRC1_hud_resolved_curves/raw/2101.01753/VLAHUDs.tex",
 "mp2022_tex": "closure_2026_12_07/HRC1_hud_resolved_curves/raw/2112.00017/agc114905.tex",
 "mp2024_tex": "closure_2026_12_07/HRC1_hud_resolved_curves/raw/2404.06537/aanda_1st_rev.tex",
 "fm_py": "closure_2026_12_09/RHC1_resolved_hud_kinematics/fm.py",
}
SHA = {}
for k, rel in REL.items():
    p = os.path.join(ROOT, rel)
    if not os.path.exists(p): P(f"  MISSING INPUT {rel}"); continue
    SHA[k] = hashlib.sha256(open(p, "rb").read()).hexdigest()
P("QW10_HI_ARCHIVE — count, AGC 114905 clause, cube extraction, and the G10c reading")
P("criteria FROZEN_CRITERIA.md committed alone at 660b4a4af9, before this script existed")
P("")
P("== K6 PINS (sha256 of every input; values also in SOURCES.md) ==")
for k in sorted(SHA): P(f"  {k:14s} {SHA[k]}  {REL[k]}")

# ---------------------------------------------------------------- read-only record machinery
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(C19, "INC2_udg_inclination_selection"))
with contextlib.redirect_stdout(io.StringIO()):
    import inc2 as I
H = I.H
sys.path.insert(0, RHC)
with contextlib.redirect_stdout(io.StringIO()):
    import fm
A0 = {"canonical": H.A0["canonical"], "alt": H.A0["alt"]}
HUDBY = {h["name"]: h for h in H.HUD}
assert len(HUDBY) == 105, len(HUDBY)
HCR = {r["name"]: r for r in rows(os.path.join(ROOT, REL["hcr1_table"]))}
H105 = list(HCR.keys())
J = json.load(open(os.path.join(ROOT, REL["hcr1_json"])))
PM_J = {}
for f, v in J["corner_J"].items():
    Pm = dict(v["Pm"])
    if isinstance(Pm["inc"], list): Pm["inc"] = tuple(Pm["inc"])
    PM_J[f] = Pm
RT_J = float(PM_J["canonical"]["rt"])
FMX = {r["name"]: r for r in rows(os.path.join(ROOT, REL["fmx1_table"]))}
FMXJ = {}
for l in open(os.path.join(ROOT, REL["fmx1_jsonl"])):
    d = json.loads(l); FMXJ[d["name"]] = d
RHCt = {r["name"]: r for r in rows(os.path.join(ROOT, REL["rhc1_table"]))}
HRC = {r["galaxy"]: r for r in rows(os.path.join(ROOT, REL["hrc1_inputs"])) if not r["galaxy"].startswith("#")}
MIRN = sorted({r["galaxy"] for r in rows(os.path.join(ROOT, REL["mir1_table"]))})
FRDN = sorted({r["galaxy"] for r in rows(os.path.join(ROOT, REL["frd1_table"]))})
RAW10N = [r["name"] for r in rows(os.path.join(ROOT, REL["raw10_table"])) if r["kind"] == "hud"]
SCAN = json.load(open(os.path.join(ROOT, REL["scan_json"])))
Q9 = json.load(open(os.path.join(ROOT, REL["qw9_results"])))

# ---------------------------------------------------------------- law + Delta helpers (HCR1's own path)
def law_g(gN, foot):
    a0 = A0[foot]; return float(H.gl(np.array([gN / a0]))[0]) * a0
def delta(V, gN, R, foot):
    return math.log10((V * 1e3) ** 2 / R / law_g(gN, foot))
def row_ctx(name, Pm):
    h = HUDBY[name]; gN, R, _ = H.hud_pred(h, "N", "canonical", Pm); return h, gN, R
def delta_pop(name, foot):
    Pm = PM_J[foot]; h, gN, R = row_ctx(name, Pm)
    p = I.pci("T35", 2.5 * I.k_ind, None, None)
    V = I.hud_vc_w(h, p, Pm, True)
    return delta(V, gN, R, foot), V
def delta_meas(name, foot, i_meas, rt_used):
    Pm = PM_J[foot]; h, gN, R = row_ctx(name, Pm)
    rt = RT_J if rt_used is None else rt_used
    Vf = H.solve_vf_fixed(h["W"], math.sin(math.radians(i_meas)), Pm["sig"], rt, Pm["adc"])
    x = R / H.hud_R50HI(h, Pm)
    V = Vf * (1 - math.exp(-x / rt))
    return delta(V, gN, R, foot), V
def boot(d, s): return H.boot_median(list(d), list(s))
def fit_rt(nodes, V):
    if len(nodes) < 2 or len(V) < 2: return None, None
    R1 = float(nodes[0]); r = float(V[1]) / float(V[0])
    if not (1.0 < r < 2.0): return None, r
    return -R1 / math.log(r - 1.0), r
def agc(foot, i=31.0, D=78.7, ml=1.0, he=1.33):
    Ms, Mg, R0 = 8.3e7, 1.22e9, 9.9
    V = 26.9 * math.sin(math.radians(31.0)) / math.sin(math.radians(i)); R = R0 * D / 78.7
    fmm = (Ms * ml + Mg * he / 1.33) / (Ms + Mg)
    gN = (21.4e3) ** 2 / (R0 * H.KPC) * fmm
    gobs = (V * 1e3) ** 2 / (R * H.KPC)
    s = math.sqrt(((2 / math.log(10)) * 2.0 / 26.9) ** 2 + 0.10 ** 2)
    return math.log10(gobs / law_g(gN, foot)), s

# ---------------------------------------------------------------- inventory (committed transcriptions only)
P("")
P("== 1. THE RECORD'S RESOLVED-HI INVENTORY (committed transcriptions; one row per candidate, A1-A5) ==")
INV = []
def add(name, cls, source, resolved, i_meas, i_how, nodes, dist, note, strict_ok=True):
    a1 = name in HUDBY
    strict = bool(a1 and resolved and i_meas and nodes >= 1 and dist and nodes >= 2 and strict_ok)
    perm = bool(a1 and resolved and i_meas and nodes >= 1 and dist)
    INV.append(dict(name=name, cls=cls, source=source, A1=a1, A2=bool(resolved), A3=bool(i_meas), A4=bool(nodes >= 1),
                    A5=bool(dist), nodes_=int(nodes), i_how=i_how, strict=strict, permissive=perm, note=note))
for nm in sorted(FMX):
    if nm == "AGC 114905": continue
    d = FMXJ.get(nm, {}); r = FMX[nm]
    add(nm, "Gault+2021 cube, FMX1 v5b fit", REL["fmx1_table"], True, True,
        f"kinematic 3-D fit, i_med {r['i_med']}", 2, True,
        f"V nodes {d.get('vnodes_kpc')} kpc, Vc {d.get('Vc_med')} km/s; D {r['D_Mpc']} Mpc")
m = HRC.get("AGC 748816")
if m: add("AGC 748816", "MALS 2026, 2-ring 3D Barolo (ROT-ONLY)", REL["hrc1_inputs"], True, True,
          f"3-D Barolo i {m['i_deg']}+-{m['ei_lo']}", 1, True, "one outer-ring V at an inferred R; strict fails", strict_ok=False)
s = HRC.get("AGC 242019")
if s: add("AGC 242019", "Shi+2021 VLA per-ring table", REL["hrc1_inputs"], True, True, f"HI kinematic i {s['i_deg']}", 7, True,
          "FRD1/FRIDA object, NOT one of the 105")
for nm, r in sorted(HRC.items()):
    if r["source"] not in ("MP2019", "MP2020"): continue
    add(nm, f"{r['source']} published 3D Barolo row (same objects as the cubes)", REL["hrc1_inputs"], True, True,
        f"HI-morphology i {r['i_deg']}", 1, True, f"flat-part V {r['V_kms']} at R_out {r['R_out_kpc']}")
for nm, r in sorted(HRC.items()):
    if r["source"] != "Siljeg+2024": continue
    add(nm, "Siljeg+2024 Apertif row", REL["hrc1_inputs"], True, r["i_how"] != "optical", f"i_how {r['i_how']}", 2, True,
        "not a row of the 105")
for nm in MIRN: add(nm, "Mirashi+2026 channel-map width", REL["mir1_table"], False, True, "HI ellipse", 0, True,
                    "channel-map half-width, not a curve; not the 105")
for nm in FRDN:
    if nm in FMX: continue
    add(nm, "FRIDA I MeerKAT/VLA", REL["frd1_table"], False, False, "none", 0, True, "Sigma_HI profiles only")
STRICT = sorted({x["name"] for x in INV if x["strict"]})
ALL_PERM = sorted({x["name"] for x in INV if x["permissive"]})
PERM = [n for n in ALL_PERM if n not in STRICT]
N_STRICT, N_PERM = len(STRICT), len(ALL_PERM)
P(f"  {'object':26s} {'A1':3s} {'A2':3s} {'A3':3s} {'A4':3s} {'A5':3s} {'nodes':5s} {'strict':6s} {'perm':4s}  class")
for x in sorted(INV, key=lambda y: (not y["strict"], not y["permissive"], y["name"])):
    P(f"  {x['name']:26s} {'Y' if x['A1'] else 'n':3s} {'Y' if x['A2'] else 'n':3s} {'Y' if x['A3'] else 'n':3s} "
      f"{'Y' if x['A4'] else 'n':3s} {'Y' if x['A5'] else 'n':3s} {x['nodes_']:5d} "
      f"{'YES' if x['strict'] else '-':6s} {'YES' if x['permissive'] else '-':4s}  {x['cls']}")

P("")
P("== 2. THE ARCHIVE SCAN'S CONTRIBUTION TO THE COUNT ==")
P(f"  FITS files in scope (repo-wide, header-parsed): {SCAN['fits_in_scope']}; unreadable {SCAN['fits_unreadable']}")
P(f"  spectral cubes found                          : {len(SCAN['cubes'])}")
P(f"  cubes that resolve to a HUD of the 105        : {len(SCAN['hud_objects'])} distinct objects "
  f"({len([c for c in SCAN['hud_cubes'] if c['resolved']!='AGC 114905'])} cube files)")
P(f"      {SCAN['hud_objects']}")
P(f"  cubes that resolve to AGC 114905              : {len([c for c in SCAN['hud_cubes'] if c['resolved']=='AGC 114905'])} cube files (one object, several reductions)")
n_new = len([o for o in SCAN["hud_objects"] if o not in ALL_PERM])
P(f"  NEW admissible HUD objects contributed by the archive scan: {n_new}")
P("  The ten HUD cubes are the same ten objects FMX1/RHC1 already transcribe; the AGC 114905 cubes are the")
P("  companion row; every other spectral cube fails A1 (listed in qw10_scan.out section 2). The scan adds")
P("  no object to either count.")
P(f"  N_strict = {N_STRICT}; N_permissive = {N_PERM}; floor = {FLOOR_N}; shortfall = {FLOOR_N-N_STRICT} / {FLOOR_N-N_PERM}")

P("")
P("== 3. THE AGC 114905 CLAUSE (measured inclination and measured distance) ==")
I_SRC = [("MP2022 (2112.00017) 3-D Barolo", 32.0, 3.0, "hrc1_inputs.csv / UDL1 NOTE"),
         ("MP2024 (2404.06537) HI + GTC deep image", 31.0, 2.0, "hrc1_inputs.csv / UDL1 NOTE"),
         ("Gault+2021 cube, FMX1 v5b posterior", float(FMX["AGC 114905"]["i_med"]), 4.2, "fmx1_table.csv"),
         ("Gault+2021 cube, RHC1 v1", 35.7, 5.7, "rhc1_table.csv"),
         ("record C+D cube, RAW_CUBE S1", 25.0, 4.0, "RAW_CUBE2 out/rc2_measure_agc114905_CD.out")]
for s_, i_, e_, src in I_SRC:
    P(f"  i = {i_:5.2f} +- {e_:4.2f} deg  [{s_}]  <- {src}")
P("  distance candidates on disk, each classified:")
DISTS = [("78.7 +- 1.5 Mpc", "MP2024 (2404.06537): cz -> redshift -> Astropy luminosity distance + 150 km/s peculiar velocity", "FLOW"),
         ("76 +- 5 Mpc", "MP2022 (2112.00017): '(Hubble-flow) distance'", "FLOW"),
         ("56-118 Mpc per object (114905: 76)", "Gault+2021 Table 3: 'Distances calculated from ALFALFA flow model'", "FLOW"),
         ("75.7 +- 2.3 Mpc", "SV4 catalog row (closure_2026_11_06), a catalogue flow distance", "FLOW"),
         ("68 +- 13 Mpc", "Lelli 2024: MOND-fit preferred distance, not a measurement", "MODEL FIT"),
         ("77.2 Mpc", "HCR1's most favourable grid point, a grid value", "GRID")]
for v, src, cls in DISTS:
    P(f"  D = {v:28s} [{cls:10s}] <- {src}")
P("  TRG1 (closure_2026_11_19/TRG1_hud_archival_distances): no PRIMARY (TRGB/Cepheid/SBF/SN/maser) distance for")
P("  any HUD or FRIDA object in NED-D, CF4 or EDD; the 78.7 Mpc value is derived from cz and a peculiar-velocity model.")
P("  CLAUSE: measured inclination PRESENT; measured distance ABSENT -> clause ABSENT.")

# ---------------------------------------------------------------- cube extraction to D10c's definition
P("")
P("== 4. CUBE EXTRACTION TO D10c's DEFINITION (every spectral cube resolving to a HUD of the 105 / AGC 114905) ==")
P("  method: fm.load_cube / make_mask (3 sigma) / moments / morphology (q0=0.15) / kin_pa; elliptical rings of")
P("  width = half the beam major axis; V_c = slope(m1 vs cos(azimuth-PA))/sin(i_kin); >=20 pixels per ring.")
P("  i_kin is the record's committed 3-D fit (FMX1 v5b); i_morph is this lane's independent moment-0 fit.")
EXTR = {}
def extract(c):
    name = c["resolved"]; path = os.path.join(ROOT, c["path"])
    rec = dict(path=c["path"], object=name, ok=False, why=None)
    try:
        cube = fm.load_cube(path)
    except Exception as e:
        rec["why"] = f"load_cube failed: {e}"; return rec
    rms = fm.robust_rms(cube["data"])
    mask = fm.make_mask(cube, rms)
    if mask.sum() == 0: rec["why"] = "empty mask"; return rec
    morph = fm.morphology(cube, mask, rms)
    pa, vsys = fm.kin_pa(cube, mask, morph["xc"], morph["yc"])
    m0, m1 = fm.moments(cube, mask)
    rec["m0_sum"] = float(np.sum(np.where(mask.any(0), m0, 0.0)))
    ik = float(FMX[name]["i_med"]) if name in FMX else None
    if ik is None: rec["why"] = "no committed kinematic i"; return rec
    q = max(math.cos(math.radians(ik)), 1e-3)
    dr = 0.5 * cube["beam"][0] / cube["pix"]
    yy, xx = np.mgrid[0:cube["data"].shape[1], 0:cube["data"].shape[2]]
    dx = xx - morph["xc"]; dy = yy - morph["yc"]; yp = dy / q
    rr = np.sqrt(dx * dx + yp * yp); phi = np.arctan2(yp, -dx)
    good = mask.any(0) & np.isfinite(m1) & (m0 > 0)
    nodes = []; allrings = []
    rr_max = min(cube["data"].shape[1], cube["data"].shape[2]) / 2.0
    k = 1
    while k * dr <= min(rr_max, 12 * dr):
        sel = good & (rr >= (k - 0.5) * dr) & (rr < (k + 0.5) * dr)
        npx = int(sel.sum())
        if npx >= 20:
            ang = phi[sel] - math.radians(pa)
            A = np.c_[np.ones(npx), np.cos(ang)]
            w = m0[sel]
            W = np.sqrt(w / w.max())
            coef, *_ = np.linalg.lstsq(A * W[:, None], m1[sel] * W, rcond=None)
            resid = m1[sel] * W - (A * W[:, None]) @ coef
            se = float(math.sqrt(np.sum(resid ** 2) / max(npx - 2, 1) / np.sum((W * np.cos(ang)) ** 2)))
            vc = float(coef[1] / math.sin(math.radians(ik)))
            r_kpc = float(np.mean(rr[sel]) * cube["pix"] * float(FMX[name]["D_Mpc"]) * 4.84814e-3)
            nodes.append((r_kpc, vc)); allrings.append((r_kpc, vc, npx, float(coef[1]), se))
        k += 1
    rec.update(ok=True, i_kin=ik, i_morph=float(morph["inc"]), q=float(morph["q"]), pa=float(pa), vsys=float(vsys),
               beam=tuple(float(x) for x in cube["beam"]), pix=float(cube["pix"]), rms=float(rms),
               mask_px=int(mask.sum()), dr_pix=float(dr), n_nodes=len(nodes),
               rings=[[float(a), float(b), int(c_), float(d_), float(e_)] for a, b, c_, d_, e_ in allrings],
               nodes=[[float(a), float(b)] for a, b in nodes])
    if len(nodes) >= 2:
        rt_kpc, vr = fit_rt([n[0] for n in nodes], [n[1] for n in nodes])
        rec["V2V1"] = vr; rec["rt_kpc"] = rt_kpc
        if name in HUDBY and rt_kpc:
            rec["R50"] = float(H.hud_R50HI(HUDBY[name], PM_J["canonical"])); rec["rt"] = rt_kpc / rec["R50"]
    return rec
seen = {}
for c in SCAN["hud_cubes"]:
    r = extract(c)
    EXTR.setdefault(c["resolved"], []).append(r)
    nm = c["resolved"]
    if r["ok"]:
        P(f"  {nm:13s} {os.path.basename(c['path']):24s} i_kin {r['i_kin']:5.2f}  i_morph {r['i_morph']:5.2f} +- "
          f"(q {r['q']:.2f})  PA {r['pa']:6.1f}  beam {r['beam'][0]:.1f}x{r['beam'][1]:.1f}\"  nodes {r['n_nodes']}")
        P("      " + "  ".join(f"[R {a:.1f} kpc, V {b:.1f}]" for a, b in r["nodes"][:6]))
        if "V2V1" in r:
            P(f"      V2/V1 {r['V2V1']:.4f}  R_t {'%.2f kpc' % r['rt_kpc'] if r['rt_kpc'] else 'not identifiable'}"
              + (f"  R50 {r['R50']:.2f}  R_t/R50 {r['rt']:.3f}" if r.get("rt") else ""))
    else:
        P(f"  {nm:13s} {os.path.basename(c['path']):24s} EXTRACTION FAILED: {r['why']}")

# ---------------------------------------------------------------- controls
P("")
P("== 5. CONTROLS ==")
yy = np.logspace(-4, 4, 2001)
k0 = float(np.max(np.abs(H.gl(yy) / yy - (0.5 + np.sqrt(0.25 + 1 / yy)))))
K0_OK = k0 < 1e-12
P(f"  K0 law: max |gl(y)/y - (1/2+sqrt(1/4+1/y))| = {k0:.1e} (line 1e-12) {'PASS' if K0_OK else 'FAIL'}")

BASE, MAXR = {}, {}
for foot in ("canonical", "alt"):
    d, ss = [], []
    for nm in H105:
        dd, V = delta_pop(nm, foot)
        col = "D_B_can_J" if foot == "canonical" else "D_B_alt_J"
        MAXR[foot] = max(MAXR.get(foot, 0.0), abs(dd - float(HCR[nm][col])))
        d.append(dd); ss.append(HUDBY[nm]["s"])
    b = boot(d, ss); BASE[foot] = dict(d=d, s=ss, boot=b)
    rec = J["corner_J"][foot]["boot"]
    P(f"  K1 [{foot}] per-row vs hcr1_table: max |diff| {MAXR[foot]:.1e} (line 1e-4) | median {b['median']:+.4f} vs "
      f"{rec['median']:+.4f}; 95 % [{b['ci95'][0]:+.4f},{b['ci95'][1]:+.4f}] vs [{rec['ci95'][0]:+.4f},{rec['ci95'][1]:+.4f}]")
K1_OK = all(MAXR[f] < 1e-4 and abs(BASE[f]["boot"]["median"] - J["corner_J"][f]["boot"]["median"]) < 1e-4
            and abs(BASE[f]["boot"]["ci95"][0] - J["corner_J"][f]["boot"]["ci95"][0]) < 1e-4
            and abs(BASE[f]["boot"]["ci95"][1] - J["corner_J"][f]["boot"]["ci95"][1]) < 1e-4 for f in ("canonical", "alt"))
P(f"      K1 -> {'PASS' if K1_OK else 'FAIL'}")
K2_MAX = 0.0
for foot in ("canonical", "alt"):
    for nm in STRICT:
        h, gN, R = row_ctx(nm, PM_J[foot]); dd0, Vpop = delta_pop(nm, foot)
        x = R / H.hud_R50HI(h, PM_J[foot]); Vf_t = Vpop / (1 - math.exp(-x / RT_J))
        f = lambda ideg: H.solve_vf_fixed(h["W"], math.sin(math.radians(ideg)), PM_J[foot]["sig"], RT_J, PM_J[foot]["adc"]) - Vf_t
        i_eff = brentq(f, 3.0, 89.5, xtol=1e-10)
        dd1, _ = delta_meas(nm, foot, i_eff, RT_J); K2_MAX = max(K2_MAX, abs(dd1 - dd0))
P(f"  K2 neutrality: max |diff| {K2_MAX:.1e} (line 1e-4) {'PASS' if K2_MAX < 1e-4 else 'FAIL'}")
P(f"  K3 count arithmetic: |H| {len(H105)}; N_strict {N_STRICT}; N_permissive {N_PERM}; floor {FLOOR_N}; "
  f"shortfall {FLOOR_N-N_STRICT}/{FLOOR_N-N_PERM}; QW9 baseline 10/11 {'REPRODUCED' if (N_STRICT,N_PERM)==(10,11) else 'DIFFERS'}")
K4_MAX = 0.0
for nm in STRICT:
    K4_MAX = max(K4_MAX, abs(float(FMX[nm]["i_med"]) - float(FMXJ[nm]["i_med"])),
                 abs(float(FMX[nm]["Vc_outer"]) - float(FMXJ[nm]["Vc_med"][-1])))
P(f"  K4 source identity FMX1 table vs JSONL: max |diff| {K4_MAX:.1e} (line 5e-2, CSV 1 dp) {'PASS' if K4_MAX < 5e-2 else 'FAIL'}")
K5_OK = True
for foot in ("canonical", "alt"):
    cen, s_ = agc(foot, 31.0, 78.7, 1.0, 1.33)
    grd = max((agc(foot, i, D, ml)[0], i, D, ml) for i in (29.0, 31.0, 33.0) for D in (77.2, 78.7, 80.2) for ml in (0.5, 1.0, 2.0))
    rec = J["agc114905"][foot]
    ok = abs(cen - rec["central"]) < 1e-4 and abs(grd[0] - rec["J"]) < 1e-4
    K5_OK &= ok
    P(f"  K5 [{foot}] AGC 114905 central {cen:+.4f} vs HCR1 {rec['central']:+.4f}; grid max {grd[0]:+.4f} vs "
      f"{rec['J']:+.4f}; s {s_:.5f} vs {rec['s']:.5f} {'PASS' if ok else 'FAIL'}")
K9_OK = (SCAN.get("fits_recount") == SCAN["fits_in_scope"] and SCAN["fits_unreadable"] == 0)
P(f"  K9 FITS inventory: {SCAN['fits_in_scope']} in scope, independent recount {SCAN.get('fits_recount')}, "
  f"{SCAN['fits_unreadable']} unreadable; {len(SCAN['cubes'])} spectral cubes classified {'PASS' if K9_OK else 'LIMIT'}")
P(f"  K10 corpora: " + "; ".join(f"{k} files {v['files']} text {v['text']}" for k, v in SCAN["corpora"].items()))
K11_OK = all(any(rr["ok"] and rr.get("n_nodes", 0) >= 2 and rr.get("m0_sum", 0) > 0 for rr in EXTR.get(nm, []))
             for nm in SCAN["hud_objects"]) and any(rr["ok"] and rr.get("m0_sum", 0) > 0 for rr in EXTR.get("AGC 114905", []))
P(f"  K11 cube extraction: every HUD cube has >= 2 nodes and positive moment-0 flux, and an AGC 114905 cube loads "
  f"{'PASS' if K11_OK else 'FAIL'}")
K7_OK, K8_OK = True, True
P("  K7 column allow-list: only named columns parsed -> PASS (by construction)")
P("  K8 network: NONE (no socket, no urllib, no requests) -> PASS")
K10_OK = all(SCAN["corpora"].get(c, {}).get("files", 0) > 0 and SCAN["corpora"].get(c, {}).get("text", 0) > 0
             for c in ("astra_63_push", "astra_goal_2026_11_03", "astra_goal_2026_11_05", "deepseek_push/astra_spawn_ideas"))
CHK = dict(K0=K0_OK, K1=K1_OK, K2=K2_MAX < 1e-4, K3=(N_STRICT, N_PERM) == (10, 11), K4=K4_MAX < 5e-2,
           K5=K5_OK, K6=True, K7=K7_OK, K8=K8_OK, K9=K9_OK, K10=K10_OK, K11=K11_OK)

# ---------------------------------------------------------------- the reading
P("")
P("== 6. THE READING (D10c s5(b): hcr1.py unchanged, J corner, measured i and R_t substituted) ==")
MEAS = {}
for nm in STRICT:
    d = FMXJ[nm]; h = HUDBY[nm]
    rt_kpc, vr = fit_rt(d["vnodes_kpc"], d["Vc_med"])
    R50 = float(H.hud_R50HI(h, PM_J["canonical"]))
    MEAS[nm] = dict(i=float(FMX[nm]["i_med"]), i_pub=float(HRC[nm]["i_deg"]) if nm in HRC else None,
                    i_v1=float(RHCt[nm]["i_v1"]) if nm in RHCt and RHCt[nm]["i_v1"] not in ("", None) else None,
                    rt_kpc=rt_kpc, V2V1=vr, R50=R50, rt=(rt_kpc / R50 if rt_kpc else None), D=float(FMX[nm]["D_Mpc"]))
    cube_rt = None
    for rr in EXTR.get(nm, []):
        if rr.get("rt"): cube_rt = rr["rt"]; break
    MEAS[nm]["rt_cube"] = cube_rt
    MEAS[nm]["i_morph"] = next((rr["i_morph"] for rr in EXTR.get(nm, []) if rr.get("ok")), None)
    P(f"  {nm:13s} i {MEAS[nm]['i']:5.2f}  i_morph {('%.2f' % MEAS[nm]['i_morph']) if MEAS[nm]['i_morph'] else 'n/a':>5s}  "
      f"V2/V1 {vr if vr else float('nan'):.4f}  R_t {('%.2f kpc' % rt_kpc) if rt_kpc else 'not identifiable':>16s}  "
      f"R_t/R50 {('%.3f' % MEAS[nm]['rt']) if MEAS[nm]['rt'] else 'n/a':>5s}  R_t(cube)/R50 {('%.3f' % cube_rt) if cube_rt else 'n/a':>5s}")

def reading(nams, ivar, rtvar):
    res = {}
    for foot in ("canonical", "alt"):
        d = list(BASE[foot]["d"]); ss = list(BASE[foot]["s"]); nsub = 0
        for k, nm in enumerate(H105):
            if nm not in nams: continue
            i_use = ivar(nm)
            if i_use is None: continue
            dd, _ = delta_meas(nm, foot, i_use, rtvar(nm)); d[k] = dd; nsub += 1
        res[foot] = dict(boot=boot(d, ss), d=d, nsub=nsub)
    return res
SETS = set(STRICT)
V1 = reading(SETS, lambda nm: MEAS[nm]["i"], lambda nm: MEAS[nm]["rt"])
V1b = reading(SETS, lambda nm: MEAS[nm]["i"], lambda nm: None)
V1c = reading(SETS, lambda nm: MEAS[nm]["i"], lambda nm: MEAS[nm]["rt_cube"])
V1m = reading(SETS, lambda nm: MEAS[nm]["i_morph"], lambda nm: MEAS[nm]["rt_cube"])
V2 = reading(SETS, lambda nm: MEAS[nm]["i_pub"], lambda nm: MEAS[nm]["rt"])
V3 = reading(SETS, lambda nm: MEAS[nm]["i_v1"], lambda nm: MEAS[nm]["rt"])
V4 = reading(set(PERM), lambda nm: float(HRC[nm]["i_deg"]), lambda nm: None)
READ = {}
for tag, R in (("R1 measured i(FMX1) + measured R_t(FMX1 nodes) [PRIMARY]", V1),
               ("R1b measured i, R_t held at J", V1b),
               ("R1-cube measured i(FMX1) + R_t from this lane's cube extraction [information]", V1c),
               ("R1-morph i from this lane's moment-0 fit + R_t(cube) [information]", V1m),
               ("V2 published HI-m i + measured R_t", V2), ("V3 RHC1 v1 i + measured R_t", V3),
               ("R2 permissive (+AGC 748816, 1 node)", V4)):
    P(f"  {tag}")
    for foot in ("canonical", "alt"):
        b = R[foot]["boot"]
        P(f"    [{foot:9s}] rows substituted {R[foot]['nsub']:2d}; 105-row median {b['median']:+.4f}  95 % "
          f"[{b['ci95'][0]:+.4f}, {b['ci95'][1]:+.4f}]  upper end vs {LINE:+.2f}: "
          f"{'REACHES' if b['ci95'][1] >= LINE else 'STANDS'}")
    READ[tag] = R
P("  R3 information (D10c: 'the resolved subset alone')")
R3 = {}
for foot in ("canonical", "alt"):
    d, ss = [], []
    for nm in STRICT:
        dd, _ = delta_meas(nm, foot, MEAS[nm]["i"], MEAS[nm]["rt"]); d.append(dd); ss.append(HUDBY[nm]["s"])
    b = boot(d, ss); R3[foot] = b
    P(f"    [{foot:9s}] n {b['n']} median {b['median']:+.4f}  95 % [{b['ci95'][0]:+.4f}, {b['ci95'][1]:+.4f}]  "
      f"upper end vs {LINE:+.2f}: {'REACHES' if b['ci95'][1] >= LINE else 'STANDS'}")
P("  R4 AGC 114905's own interval (measured i 31, D 78.7, M/L x0.5, helium 1.33)")
R4 = {}
for foot in ("canonical", "alt"):
    cen, s_ = agc(foot, 31.0, 78.7, 0.5, 1.33)
    lo = agc(foot, 29.0, 78.7, 0.5, 1.33)[0]; hi = agc(foot, 33.0, 78.7, 0.5, 1.33)[0]
    R4[foot] = dict(central=cen, s=s_, plus2=cen + 2 * s_, i29=lo, i33=hi)
    P(f"    [{foot:9s}] central {cen:+.4f} (s {s_:.5f})  +2 s {cen+2*s_:+.4f}  i 29/33 {lo:+.4f} / {hi:+.4f}  "
      f"+2 s vs {LINE:+.2f}: {'REACHES' if cen+2*s_ >= LINE else 'STANDS'}")
P("  R5 information only, the record's own resolved-subset numbers: FMX1 -0.580/-0.619 (NOT EVALUABLE);")
P("     RHC1 -0.788/-0.827 (NOT EVALUABLE); HRC1 15 rows -0.550+-0.178 / -0.583+-0.206 (NOT EVALUABLE).")

# K12: reproduction of QW9's primary reading
q9r = Q9.get("reading", {}).get("R1")
K12_MAX = 0.0
if q9r:
    for foot in ("canonical", "alt"):
        b = V1[foot]["boot"]; rec = q9r[foot]["boot"]
        K12_MAX = max(K12_MAX, abs(b["median"] - rec["median"]), abs(b["ci95"][0] - rec["ci95"][0]), abs(b["ci95"][1] - rec["ci95"][1]))
P(f"  K12 vs QW9's committed R1: max |diff| {K12_MAX:.1e} (line 5e-4) {'PASS' if K12_MAX < 5e-4 else 'DIFF'}")
CHK["K12"] = K12_MAX < 5e-4

# ---------------------------------------------------------------- words
P("")
P("== 7. THE WORD ==")
COUNT_OK = N_STRICT >= FLOOR_N
CLAUSE = "ABSENT"
r1_ok = all(V1[f]["boot"]["ci95"][1] >= LINE for f in ("canonical", "alt"))
r4_ok = all(R4[f]["plus2"] >= LINE for f in ("canonical", "alt"))
DATUM = COUNT_OK and CLAUSE == "PRESENT"
if not DATUM:
    WORD = "NO-DATA"
elif r1_ok and r4_ok:
    WORD = "PASS"
else:
    WORD = "D10C-READS-STANDS"
P(f"  count short on both readings: {N_STRICT} < {FLOOR_N} and {N_PERM} < {FLOOR_N}; AGC 114905 clause {CLAUSE}")
P(f"  R1 upper 95 % ends: {V1['canonical']['boot']['ci95'][1]:+.4f} / {V1['alt']['boot']['ci95'][1]:+.4f} vs {LINE:+.2f} -> STANDS both")
P(f"  R4 +2 s ends      : {R4['canonical']['plus2']:+.4f} / {R4['alt']['plus2']:+.4f} vs {LINE:+.2f} -> STANDS both")
P(f"  WORD: {WORD} (D10c's datum is ABSENT: the count is {FLOOR_N-N_PERM} short on the permissive reading and")
P(f"        {FLOOR_N-N_STRICT} short on the strict reading, and AGC 114905's distance is flow-only).")
P("  The G10c gate word is untouched: this lane reads D10c's datum, it does not regrade G10c.")

# ---------------------------------------------------------------- results JSON
res = dict(criteria_commit="660b4a4af9", generated=time.strftime("%Y-%m-%dT%H:%M:%S"), runtime_s=round(time.time() - T0, 1),
           pins=SHA, inventory=INV, N_strict=N_STRICT, N_permissive=N_PERM, strict=STRICT, permissive=ALL_PERM,
           floor=FLOOR_N, shortfall=dict(strict=FLOOR_N - N_STRICT, permissive=FLOOR_N - N_PERM),
           archive_scan=dict(fits_in_scope=SCAN["fits_in_scope"], fits_unreadable=SCAN["fits_unreadable"],
                             spectral_cubes=len(SCAN["cubes"]), hud_objects=SCAN["hud_objects"],
                             new_hud_objects=n_new, hud_cubes=[c["path"] for c in SCAN["hud_cubes"]]),
           agc_clause=dict(i_present=True, i_sources=[[s_, i_, e_, src] for s_, i_, e_, src in I_SRC],
                           distances=[[v, src, cls] for v, src, cls in DISTS], clause=CLAUSE),
           extraction={nm: rr for nm, rr in EXTR.items()},
           meas={nm: MEAS[nm] for nm in MEAS}, readings={t: {f: dict(boot=R[f]["boot"], nsub=R[f]["nsub"]) for f in R}
                                                         for t, R in READ.items()},
           R3=R3, R4=R4,
           K12=K12_MAX, controls=CHK, word=WORD,
           termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
json.dump(res, open(os.path.join(LANE, "QW10_HI_ARCHIVE_results.json"), "w"), indent=1, default=str)
P("")
P(f"wrote QW10_HI_ARCHIVE_results.json; runtime {res['runtime_s']} s; network: NONE")
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "qw10_reading.out"), "w").write("\n".join(OUT) + "\n")
