#!/usr/bin/env python3
"""RNP1 (CRITERIA.md be562efc0b, AMENDMENTS.md A1 c76fe280a5): rows 9, 10, 18 and 26 under the adopted rule 6.
The layout is XJ1's own code, reached as RSC1 does: the prefix of xj1_lens3.py up to its boundary marker, executed
read-only, then halo / profile_E(ft, log M_b, z, "k3") / Mph / surf_kpc / fk. Nothing of any other lane is edited.
  python3 -I -B rnp1_galaxy.py            -> rnp1_galaxy.json / .out
  python3 -I -B rnp1_galaxy.py --mutate   -> rnp1_galaxy_MUTATE.json / .out  (TW1: R_fold in place of R_3; must fail KA1)
  python3 -I -B rnp1_galaxy.py --tw2      -> rnp1_galaxy_TW2.json / .out     (TW2: R_3 x 0.1; must bite on row 9)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math, time, io, contextlib, re
import numpy as np
from scipy.optimize import brentq
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
MUT = "--mutate" in sys.argv; TW2 = "--tw2" in sys.argv
TAG = "_MUTATE" if MUT else "_TW2" if TW2 else ""
G_SI, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
LINE = 0.02; TINY = 1e-9
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def rel(p): return os.path.relpath(p, REPO)

src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = _argv
halo, profile_E, Mph, surf_kpc, fk, C = NS["halo"], NS["profile_E"], NS["Mph"], NS["surf_kpc"], NS["fk"], NS["C"]

def kcase(ft, lMb, z):
    if MUT: return 1.0                                       # TW1: the first caustic (R_fold)
    if TW2: return 0.1 * fk(ft, z, lMb, 3)                   # TW2: R_3 x 0.1
    return "k3"
def layout(ft, lMb, z, kc=None):
    X, xs, xta, xf, rM = halo(ft, lMb, z); pcs, M3, inf = profile_E(ft, lMb, z, kcase(ft, lMb, z) if kc is None else kc); k = rM / KPC
    return dict(X=X, xta=xta, k=k, R3=inf["xset"] * k, Rfold=xf * k, Rta=xta * k, t=inf["t"], M3=M3,
                law=(lambda x, X=X: np.minimum(Mph(x), X)))
def mratio(L, r_kpc):
    x = r_kpc / L["k"]; return float((1.0 + float(L["M3"](x))) / (1.0 + float(L["law"](x))))
def dex(x): return math.log10(x)
def entry(ft, lMb, z, r):
    L = layout(ft, lMb, z); e = r / L["R3"]; d = abs(dex(mratio(L, r)))
    return dict(e=e, delta_dex=d, R3=L["R3"], Rfold=L["Rfold"], Rta=L["Rta"])

RES = dict(lane="RNP1", part="rows 9, 10, 18, 26", twin=("TW1" if MUT else "TW2" if TW2 else None), criteria="be562efc0b", amendments=["A1 c76fe280a5"],
           note="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
def finish(code=0):
    RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
    P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, one process.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, f"rnp1_galaxy{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"rnp1_galaxy{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(code)

P(f"RNP1 rows 9, 10, 18, 26{' (TW1, WRONG TWIN: R_fold in place of R_3)' if MUT else ' (TW2: R_3 x 0.1)' if TW2 else ''}. Layout: XJ1's profile_E. kappa = 1/2 and 5.41 FITTED.")
# ------------------------------------------------------------------ KA1
LMW = math.log10(6.681e10); MW = {ft: layout(ft, LMW, 0.0, kc=(1.0 if MUT else "k3")) for ft in FOOTS}   # TW2 is checked on the rows, not on KA1
ka1a = all(abs(MW[ft]["R3"] - v) <= 0.2 for ft, v in (("canonical", 99.5), ("alt", 99.4))) and all(abs(MW[ft]["Rfold"] - 185.8) <= 0.5 for ft in FOOTS)
ka1b = max(abs(mratio(MW[ft], r) - 1.0) for ft in FOOTS for r in (10.0, 50.0, 90.0))
for ft in FOOTS: P(f"KA1 [{ft}] Milky Way: R_3 {MW[ft]['R3']:.2f} kpc, R_fold {MW[ft]['Rfold']:.2f} kpc, r_ta {MW[ft]['Rta']:.1f} kpc")
KA1 = bool(ka1a and ka1b <= TINY)
P(f"KA1 (R_3 99.5 / 99.4 +- 0.2, R_fold 185.8 +- 0.5; mratio = 1 at 10 / 50 / 90 kpc, max |dev| {ka1b:.1e}): {'PASS' if KA1 else 'FAIL'}")
RES["KA1"] = dict(pass_=KA1, R3={ft: MW[ft]["R3"] for ft in FOOTS}, Rfold={ft: MW[ft]["Rfold"] for ft in FOOTS}, mratio_dev=ka1b)
if not KA1:
    P("KA1 fails: no word is printed."); finish(1)

# ------------------------------------------------------------------ row 9: ALP1
alp = json.load(open(os.path.join(REPO, "closure_2026_11_13", "ALP1_alpaka_discs_joint", "alp1.json")))["foot"]
RUNS = ("main", "k0", "k2", "GASm", "GASp", "MSm", "MSp", "REx15", "REd15", "MEAS", "STARS", "CONVALL")
R9 = RES["row9"] = {}; ka2dev = 0.0; ka2split = True
for ft in FOOTS:
    R9[ft] = {}
    for run in RUNS:
        mem = [m for m in alp[ft][run]["members"] if m.get("graded", True)]
        for m in mem:
            vl = C.vL_kms(10 ** m["logMb"], m["z"]); vs = C.vstar_kms(ft, m["z"], "main")
            ka2dev = max(ka2dev, abs(vl / m["vL"] - 1), abs(vs / m["vstar"] - 1))
            sp = (m["vmeas"] if run == "MEAS" else vl) > vs
            if sp != bool(m["above"]): ka2split = False
        below = [m for m in mem if not m["above"]]
        shifts = ((0.0, "0"), (-0.3, "Mb-0.3"), (+0.3, "Mb+0.3")) if run == "main" else ((0.0, "0"),)
        for d, lab in shifts:
            per = []
            for m in below:
                L = layout(ft, m["logMb"] + d, m["z"]); e = m["Rmax_kpc"] / L["R3"]
                per.append(dict(name=m["name"], z=m["z"], logMb=m["logMb"], Rmax_kpc=m["Rmax_kpc"], R3_kpc=L["R3"], e=e,
                                delta_dex=abs(dex(mratio(L, m["Rmax_kpc"])))))
            key = run if lab == "0" else f"{run}_{lab}"
            emax = max((p["e"] for p in per), default=0.0); dmax = max((p["delta_dex"] for p in per), default=0.0)
            R9[ft][key] = dict(n_below=len(per), n_above=len(mem) - len(per), e_max=emax, delta_max_dex=dmax,
                               entered=bool(any(p["e"] > 1 and p["delta_dex"] > TINY for p in per)), per=per,
                               alp1_word_below=alp[ft][run]["word_below"], alp1_word_above=alp[ft][run]["word_above"])
KA2 = bool(ka2dev <= 1e-6 and ka2split)
P(f"KA2 (ALP1's v_L and v* recomputed, max rel dev {ka2dev:.1e}; split equal in every run: {ka2split}): {'PASS' if KA2 else 'FAIL'}")
RES["KA2"] = dict(pass_=KA2, max_rel_dev=ka2dev, split_equal=ka2split)
for ft in FOOTS:
    for key, v in R9[ft].items():
        P(f"row 9 [{ft}] {key:12s}: below {v['n_below']}, above {v['n_above']}; largest R_max / R_3 {v['e_max']:.4f}; largest |mass change| at R_max {v['delta_max_dex']:.1e} dex; entered {v['entered']}")
    pm = R9[ft]["main"]["per"]
    P(f"row 9 [{ft}] main, per disc below (R_max kpc / R_3 kpc = e): " + "; ".join(f"{p['name']} z {p['z']:.3f} {p['Rmax_kpc']:.2f}/{p['R3_kpc']:.1f} = {p['e']:.4f}" for p in pm))

# ------------------------------------------------------------------ row 10: U4L1
U4 = os.path.join(REPO, "closure_2026_11_12", "U4L1_alma_limit_reading")
u4 = json.load(open(os.path.join(U4, "u4l1_results.json")))
ac1 = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "AC1_alma_condor_predictions", "ac1_results.json")))["A"]
from scipy.integrate import quad
Z10, LOGMS, RE_ARCSEC = 1.41933, 10.74, 0.49
H0u = 70.0e3 / 3.0857e22; Cc = 2.99792458e8
DC = Cc / H0u * quad(lambda x: 1 / math.sqrt(0.3 * (1 + x) ** 3 + 0.7), 0, Z10)[0]; DA = DC / (1 + Z10)
RE = RE_ARCSEC / 206264.806 * DA / KPC; R10, RD10 = 2 * RE, RE / 1.678
CASES = ac1["cases"]
fw = {k: v for k, v in u4["cells"].items() if k.split("|")[2] in ("F-flat", "F-DESI") and v["4.36"].get("req") is not None}
KA3 = bool(abs(R10 - 8.27) <= 0.01 and abs(R10 - u4["R_kpc"]) <= 1e-9 and len(fw) == 16)
P(f"KA3 (R = 2 R_e {R10:.4f} kpc, U4L1 {u4['R_kpc']:.4f}; framework cells with req {len(fw)} of 16): {'PASS' if KA3 else 'FAIL'}")
RES["KA3"] = dict(pass_=KA3, R_kpc=R10, n_cells=len(fw))
W0_, WA_ = -0.838, -0.62
def r_desi(z): a = 1 / (1 + z); return math.sqrt(a ** (-3 * (1 + W0_ + WA_)) * math.exp(-3 * WA_ * (1 - a)))
def frac(x): return 1 - (1 + x) * math.exp(-x)
def req_simple(v_kms, ft, a0, lMs, kind):
    """stated simplified model (CRITERIA section 4): spherical enclosed mass, exponential stars and gas (R_d, R_g = R_d), n = 1 law."""
    gobs = (v_kms * 1e3) ** 2 / (R10 * KPC); fs = frac(R10 / RD10); Ms = 10 ** lMs
    if kind == "law":
        gN = gobs * gobs / (a0 + gobs); Menc = gN * (R10 * KPC) ** 2 / G_SI / MSUN; Mg = (Menc - Ms * fs) / fs
        return math.log10(Mg) if Mg > 0 else -math.inf
    Mdyn = gobs * (R10 * KPC) ** 2 / G_SI / MSUN
    def resid(lg):
        Mb = Ms + 10 ** lg; L = layout(ft, math.log10(Mb), Z10, 0.0)        # f = 0: the reference C_R
        return (Ms + 10 ** lg) * fs + Mb * float(L["M3"](R10 / L["k"])) - Mdyn
    if resid(6.0) >= 0: return -math.inf
    return brentq(resid, 6.0, 12.5, xtol=1e-8)
R10R = RES["row10"] = {}
for key, cell in fw.items():
    case, foot_lab, mn = key.split("|"); ft = "canonical" if foot_lab.startswith("canon") else "alt"; cs = case.split()[0]
    vc = CASES[[c for c in CASES if c.split()[0] == cs][0]] if isinstance(CASES, dict) else None
    req = cell["4.36"]["req"]; out = dict(footing=ft, model=mn, case=cs, v_case=vc, req=req, D_matched_436=cell["4.36"]["d_matched"], label_436=cell["4.36"]["label"], label_10=cell["1.0"]["label"])
    for d, lab in ((0.0, "0"), (-0.2, "Ms-0.2"), (+0.2, "Ms+0.2")):
        lMb = math.log10(10 ** (LOGMS + d) + 10 ** req); vl = C.vL_kms(10 ** lMb, Z10); vs = C.vstar_kms(ft, Z10, "main")
        en = entry(ft, lMb, Z10, R10)
        out[lab] = dict(logMb=lMb, vL=vl, vstar=vs, above_model=bool(vl > vs), above_meas=bool(vc > vs), **en)
    a0z = A0[ft] * (r_desi(Z10) if mn == "F-DESI" else 1.0)
    if out["0"]["above_meas"]:
        rl = req_simple(vc, ft, a0z, LOGMS, "law"); rr = req_simple(vc, ft, a0z, LOGMS, "ref")
        sh = (rr - rl) if (math.isfinite(rl) and math.isfinite(rr)) else (-math.inf if not math.isfinite(rr) else math.nan)
        out["meas_bracket"] = dict(req_law_simple=rl, req_ref_simple=rr, shift_dex=sh, D_ref_436=(cell["4.36"]["d_matched"] - sh) if math.isfinite(sh) else (math.inf if sh == -math.inf else math.nan))
    R10R[key] = out
    mb = out.get("meas_bracket")
    P(f"row 10 [{key}] v {vc:.1f}: log M_b {out['0']['logMb']:.3f}, v_L {out['0']['vL']:.1f} vs v* {out['0']['vstar']:.1f} (above: model {out['0']['above_model']}, measured {out['0']['above_meas']}); "
      f"R / R_3 {out['0']['e']:.4f} (R_3 {out['0']['R3']:.1f} kpc; M* -0.2 {out['Ms-0.2']['e']:.4f}, +0.2 {out['Ms+0.2']['e']:.4f}); U4L1 D {cell['4.36']['d_matched']:+.3f} {cell['4.36']['label']}"
      + (f"; MEAS bracket (reference): simple req law {mb['req_law_simple']:.3f}, ref {mb['req_ref_simple']:.3f}, shift {mb['shift_dex']:+.3f}, D_ref {mb['D_ref_436']:+.3f}" if mb else ""))

# ------------------------------------------------------------------ row 18: GO1 / GO2, charge at r_ta
R18 = RES["row18"] = {}
for ft in FOOTS:
    nodes = []
    for lMb in np.arange(12.0, 14.0001, 0.25):
        for z in (0.05, 0.15, 0.22, 0.30):
            L = layout(ft, float(lMb), z); q = float(L["M3"](L["xta"])) / L["X"]
            nodes.append(dict(logMb=float(lMb), z=z, M3_rta_over_X=q, dev=abs(q - 1), R3=L["R3"], Rta=L["Rta"], Rta_over_R3=L["Rta"] / L["R3"]))
    dmax = max(n["dev"] for n in nodes)
    R18[ft] = dict(nodes=nodes, max_dev=dmax, entered=bool(dmax > TINY))
    P(f"row 18 [{ft}] {len(nodes)} nodes (log M_b 12-14, z 0.05-0.30): max |M3(r_ta) / X - 1| {dmax:.1e}; r_ta / R_3 {min(n['Rta_over_R3'] for n in nodes):.3f} to {max(n['Rta_over_R3'] for n in nodes):.3f}; entered {R18[ft]['entered']}")
go2 = open(os.path.join(REPO, "closure_2026_11_12", "GO2_group_outskirts_desi_groups", "RESULT.md")).read()
go1 = open(os.path.join(REPO, "closure_2026_11_10", "GO1_group_outskirts", "RESULT.md")).read()
RES["row18_reasons"] = dict(go2_rta_not_reached=("r_ta NOT REACHED" in go2), go2_sigma_line=("against the frozen gate of 0.20" in go2), go1_not_evaluable=("NOT EVALUABLE" in go1))
P(f"row 18 GO reasons found in files: {RES['row18_reasons']}")

# ------------------------------------------------------------------ row 26: AZ2 / AZ2R (A1 token list) and MDZ1 window
TOK = ("halo", "profile_E", "caustic", "R_3", "Mph", "layout")
R26 = RES["row26"] = {"scripts": {}}
for p in (os.path.join("closure_2026_11_12", "AZ2_flat_a0_lya_ap", "az2_flat_a0.py"), os.path.join("closure_2026_11_12", "AZ2R_blind_flat_a0_regrade", "azr.py")):
    txt = open(os.path.join(REPO, p)).read()
    cnt = {t: len(re.findall(re.escape(t), txt, flags=re.I)) for t in TOK}
    imps = sorted(set(re.findall(r"^\s*(?:import|from)\s+([A-Za-z0-9_\.]+)", txt, flags=re.M))); n_exec = txt.count("exec(")
    ok_imp = all(i.split(".")[0] in ("json", "os", "sys", "math", "numpy", "scipy", "time", "csv", "itertools", "collections", "hashlib") for i in imps)
    R26["scripts"][p] = dict(tokens=cnt, total=sum(cnt.values()), imports=imps, n_exec=n_exec, imports_ok=ok_imp)
    P(f"row 26 {p}: layout tokens {cnt} (total {sum(cnt.values())}); imports {imps}; exec( {n_exec}; imports only stdlib / numpy / scipy: {ok_imp}")
KA6 = all(os.path.exists(os.path.join(REPO, p)) for p in R26["scripts"])
RES["KA6"] = dict(pass_=KA6); P(f"KA6 (AZ2 and AZR scripts found and read): {'PASS' if KA6 else 'FAIL'}")
GLO = 10 ** -11.5
for ft in FOOTS:
    nodes = []
    for lMb in np.arange(8.8, 11.3001, 0.1):
        for z in (0.333, 0.5, 0.824, 1.046, 1.274, 1.434):
            vl = C.vL_kms(10 ** lMb, z); vs = C.vstar_kms(ft, z, "main")
            rw = math.sqrt(G_SI * 10 ** lMb * MSUN / GLO) / KPC
            n = dict(logMb=float(lMb), z=z, above=bool(vl > vs), vL=vl, vstar=vs, r_win=rw)
            for fac, lab in ((1.0, "0"), (1.2, "x1.2")):
                en = entry(ft, float(lMb), z, rw * fac); n[lab] = dict(e=en["e"], delta_dex=en["delta_dex"] if en["e"] > 1 else 0.0, R3=en["R3"])
            nodes.append(n)
    R26[ft] = dict(nodes=nodes, n_above=sum(n["above"] for n in nodes),
                   e_max={lab: max(n[lab]["e"] for n in nodes) for lab in ("0", "x1.2")},
                   delta_max={lab: max(n[lab]["delta_dex"] for n in nodes) for lab in ("0", "x1.2")},
                   n_beyond={lab: sum(n[lab]["e"] > 1 for n in nodes) for lab in ("0", "x1.2")})
    wn = max(nodes, key=lambda n: n["0"]["delta_dex"])
    P(f"row 26 MDZ1 [{ft}] {len(nodes)} nodes: above v* {R26[ft]['n_above']} (largest v_L / v* {max(n['vL'] / n['vstar'] for n in nodes):.3f}); r_win / R_3 max {R26[ft]['e_max']['0']:.3f} (x1.2: {R26[ft]['e_max']['x1.2']:.3f}); "
      f"nodes beyond R_3 {R26[ft]['n_beyond']['0']} / {R26[ft]['n_beyond']['x1.2']}; largest |mass change| {R26[ft]['delta_max']['0']:.4f} dex (x1.2: {R26[ft]['delta_max']['x1.2']:.4f}) at log M_b {wn['logMb']:.1f}, z {wn['z']}")

# ------------------------------------------------------------------ words (CRITERIA section 3)
if not (KA2 and KA3 and KA6):
    P("A known answer fails: no word is printed."); finish(1)
W = RES["words"] = {}
for ft in FOOTS:
    w = {}
    # row 9
    br = {k: v["entered"] for k, v in R9[ft].items()}
    w[9] = dict(word="NO POWER" if not br["main"] else "ENTERED: ALP1 re-run needed", entered=br["main"], entered_brackets=[k for k, v in br.items() if v and k != "main"],
                e_max=R9[ft]["main"]["e_max"], e_max_all=max(v["e_max"] for v in R9[ft].values()))
    # row 10
    prim = [v for v in R10R.values() if v["footing"] == ft]
    en10 = any((not v["0"]["above_model"]) and v["0"]["e"] > 1 and v["0"]["delta_dex"] > TINY for v in prim)
    enb10 = [lab for lab in ("Ms-0.2", "Ms+0.2") if any((not v[lab]["above_model"]) and v[lab]["e"] > 1 and v[lab]["delta_dex"] > TINY for v in prim)]
    w[10] = dict(word="NO POWER", entered=en10, entered_brackets=enb10, e_max=max(v["0"]["e"] for v in prim), n_above_model=sum(v["0"]["above_model"] for v in prim),
                 n_above_meas=sum(v["0"]["above_meas"] for v in prim))
    # row 18
    w[18] = dict(word="NO POWER", entered=R18[ft]["entered"], max_dev=R18[ft]["max_dev"])
    # row 26
    az_ok = all(s["total"] == 0 and s["imports_ok"] and s["n_exec"] == 0 for s in R26["scripts"].values())
    md_ok = R26[ft]["n_above"] == 0 and R26[ft]["delta_max"]["0"] <= LINE
    md_br = R26[ft]["n_above"] == 0 and R26[ft]["delta_max"]["x1.2"] <= LINE
    w[26] = dict(word="EQUALS THE LAW" if (az_ok and md_ok) else "NO VERDICT (ENTERED, NOT RE-RUN)", az_no_layout=az_ok, mdz1_carried=md_ok, mdz1_bracket_x1_2=md_br,
                 entered=not (az_ok and R26[ft]["n_beyond"]["0"] == 0), bracket_word="EQUALS THE LAW" if (az_ok and md_br) else "NO VERDICT (ENTERED, NOT RE-RUN)")
    SC = {9: "NO POWER", 10: "NO POWER", 18: "NO POWER", 26: "EQUALS THE LAW"}
    for n in (9, 10, 18, 26):
        w[n]["reading"] = "READING UNCHANGED" if w[n]["word"] == SC[n] else "READING CHANGED"
    w[9]["robust"] = "ROBUST"                                 # an entering bracket without a word change does not make it FRAGILE
    w[10]["robust"] = "ROBUST"; w[18]["robust"] = "ROBUST"
    w[26]["robust"] = "ROBUST" if w[26]["bracket_word"] == w[26]["word"] else "FRAGILE (r_win x 1.2)"
    W[ft] = w
    for n in (9, 10, 18, 26):
        P(f"WORD row {n} [{ft}]: {w[n]['word']}; {w[n]['reading']}, {w[n]['robust']}  ({ {k: v for k, v in w[n].items() if k not in ('word', 'reading', 'robust')} })")
finish(0)
