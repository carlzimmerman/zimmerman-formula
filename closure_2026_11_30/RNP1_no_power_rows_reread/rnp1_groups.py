#!/usr/bin/env python3
"""RNP1 (CRITERIA.md be562efc0b, AMENDMENTS.md A1 c76fe280a5): row 17, the Lovisari groups' f_ret at R500 (RB1's gate
G-H) re-run under the adopted rule 6. As JNT2's jnt2_clusters.py: SRJ1's srj1.py is executed read-only from its own
path up to its CHECKS marker (RB1's loaders, statistics and gates; SRJ1's make_system and gate_c). R_3 comes from
XJ1's shell tables through XJ1's own fk / surf_kpc (the prefix of xj1_lens3.py executed read-only, as RSC1 does).
make_adopted below is a COPY of SRJ1's make_system (srj1.py lines 196-218) with one change, the junction (CRITERIA
section 1): inside R_set = min(R_3, r_ta) the law's own layout unscaled, C_in = C_B - rem min(r, r_ta) / r_ta; outside
C_in(R_set) + t [C_R(r) - C_R(R_set)], t = (T - C_in(R_set)) / (T - C_R(R_set)), T = C_R(r_ta); C_B itself if
R_set = r_ta. A group above v*(z) (JNT2's primary rule) keeps C_R.
  python3 -I -B rnp1_groups.py            -> rnp1_groups.json / .out
  python3 -I -B rnp1_groups.py --mutate   -> rnp1_groups_MUTATE.json / .out (TW1: R_fold in place of R_3; must fail KA1)
TW2 (R_3 x 0.1) is run inside the main run as a bite check (CRITERIA section 6).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
# ---- XJ1's layout prefix (R_3 and KA1)
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}; _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = _a
halo, profile_E, surf_kpc, fk = NS["halo"], NS["profile_E"], NS["surf_kpc"], NS["fk"]
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")); import jnt2_common as C
# ---- SRJ1's prefix (as jnt2_clusters.py)
SRJ = os.path.join(REPO, "closure_2026_11_12", "SRJ1_settled_joint_clusters")
SRC = os.path.join(SRJ, "srj1.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srj1_lib"}; _a = sys.argv; sys.argv = [SRC]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ================================================================== CHECKS")], SRC, "exec"), S)
sys.argv = _a
FOOTS = S["FOOTS"]; assert S["VST"] == C.VSTIFF
Gs, MSs, KPCs = S["G"], S["MS"], S["KPC"]
ORIG = S["make_system"]
solve_R200, m_native, FCOLD, VST, CS_IGM, R_COS = (S[k] for k in ("solve_R200", "m_native", "FCOLD", "VST", "CS_IGM", "R_COS"))
baryon_profile_xcop, baryon_profile_group, PHI0, phi_si, A0s, fld_kpc, cb_core, G, MS, KPC = (S[k] for k in (
    "baryon_profile_xcop", "baryon_profile_group", "PHI0", "phi_si", "A0", "fld_kpc", "cb_core", "G", "MS", "KPC"))
P(f"RNP1 row 17{' (TW1, WRONG TWIN: R_fold in place of R_3)' if MUT else ''}: RB1's G-H gate under the adopted rule. kappa = 1/2 and 5.41 FITTED.")

# ---- KA1 (as rnp1_galaxy.py)
LMW = math.log10(6.681e10); ka1 = True
for ft in FOOTS:
    X, xs, xta, xf, rM = halo(ft, LMW, 0.0); _, _, inf = profile_E(ft, LMW, 0.0, 1.0 if MUT else "k3"); k = rM / 3.0857e19
    r3 = inf["xset"] * k; rf = xf * k; ka1 = ka1 and abs(r3 - {"canonical": 99.5, "alt": 99.4}[ft]) <= 0.2 and abs(rf - 185.8) <= 0.5
    P(f"KA1 [{ft}] Milky Way R_3 {r3:.2f} kpc, R_fold {rf:.2f} kpc")
P(f"KA1: {'PASS' if ka1 else 'FAIL'}")
RES = dict(lane="RNP1", part="row 17", twin=("TW1" if MUT else None), criteria="be562efc0b", KA1=bool(ka1), foot={},
           note="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
def finish(code_):
    RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
    P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s, one process.")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    json.dump(RES, open(os.path.join(HERE, f"rnp1_groups{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"rnp1_groups{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code_)
if not ka1:
    P("KA1 fails: no word is printed."); finish(1)

# ---- the adopted layout (COPY of make_system with the exact junction)
VMG = {g["name"]: (math.sqrt(Gs * g["M5"] * MSs / (g["R5"] * KPCs)) / 1e3, g["z"]) for g in S["LOV"]}
CFG = dict(rule="model", r3fac=1.0, rem_inside=False)
LOG = []
def make_adopted(kind, key, a_r, a_Mb, z, foot, f, part="bar", twin=None, fold_mb=None):
    R2, M200, aerr = solve_R200(a_Mb, a_r, z); lg = math.log10(M200)
    CRf = lambda r: FCOLD * M200 * m_native(np.asarray(r, float) / R2, lg)
    share = float(CRf(np.array([R2]))[0]); m1 = float(m_native(np.array([1.0]), lg)[0])
    m_in = lambda r: m_native(np.minimum(np.asarray(r, float), R2) / R2, lg) / m1
    outside = lambda r: np.where(np.asarray(r, float) > R2, CRf(r) - share, 0.0)
    v = math.sqrt(G * M200 * MS / (R2 * KPC)) / 1e3
    fc = min(max(0.5 * (1 - (VST[foot] / v) ** 2), 0.0), 1.0); W = 1.5 * v * v / (1.5 * v * v + CS_IGM ** 2)
    Mbfun = baryon_profile_xcop(key, part) if kind == "xcop" else baryon_profile_group(key, R2, part)
    Mb_src = lambda r: Mbfun(np.minimum(np.asarray(r, float), R2))
    phi = PHI0 if twin == "newton" else phi_si(A0s[foot])
    Mbf = M200 / (1 + R_COS) if fold_mb is None else fold_mb
    Rfold = fld_kpc(foot, z, math.log10(Mbf)); rta = fld_kpc(foot, z, math.log10(Mbf), col=3)
    nm = key if kind == "xcop" else key["name"]; vst = C.vstar_kms(foot, z, "main")
    hi = (v if CFG["rule"] == "model" else VMG[nm][0]) > vst
    base = dict(R200=R2, M200=M200, anchor_err=aerr, v=v, fc=fc, W=W, Rfold=Rfold, rta=rta, Mb_fold=Mbf, CR=CRf, z=z, vstar=vst, above=hi, name=nm)
    if hi:
        base.update(Rset=0.0, R3=float("nan"), s=float("nan"), CB=CRf, CS=CRf); LOG.append(base); return base
    k3 = 1.0 if MUT else fk(foot, z, math.log10(Mbf), 3)
    R3 = CFG["r3fac"] * k3 * Rfold; Rset = min(R3, rta)
    CBf = lambda r: cb_core(r, share, fc, W, m_in, outside, Mb_src, phi, rta)
    E = (1 - fc) * share
    ph_ta = float(np.minimum(W * phi(Mb_src(np.array([rta])), np.array([rta])), E)[0]); rem = max(E - ph_ta, 0.0)
    Cin = CBf if CFG["rem_inside"] else (lambda r: CBf(r) - rem * np.minimum(np.asarray(r, float), rta) / rta)
    T = float(CRf(np.array([rta]))[0])
    if Rset >= rta:
        CSf = CBf; t = 1.0
    else:
        ci = float(Cin(np.array([Rset]))[0]); crs = float(CRf(np.array([Rset]))[0]); t = (T - ci) / (T - crs)
        CSf = lambda r: np.where(np.asarray(r, float) <= Rset, Cin(r), ci + t * (CRf(r) - crs))
    base.update(R3=R3, Rset=Rset, s=1.0, t=t, rem=rem, T=T, CB=CBf, CS=CSf, k3=k3); LOG.append(base); return base

# ---- KA4 (law mode and the junction)
RB1J = json.load(open(os.path.join(S["RB1D"], "rb1.json")))
JN = json.load(open(os.path.join(REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint", "jnt2_clusters.json")))["foot"]
def make_split(kind, key, a_r, a_Mb, z, foot, f, part="bar", twin=None, fold_mb=None):     # COPY of JNT2's (model rule)
    S0 = ORIG(kind, key, a_r, a_Mb, z, foot, 0.0, part, twin, fold_mb)
    if S0["v"] > C.vstar_kms(foot, z, "main"): return S0
    return ORIG(kind, key, a_r, a_Mb, z, foot, f, part, twin, fold_mb)
def trip(c): return [c["median"], c["lo"], c["hi"]]
ka4 = {}
for ft in FOOTS:
    S["make_system"] = ORIG; c0 = S["gate_c"](ft, 0.0); g1 = RB1J["gate1"][ft]["classes"]["G-H"]
    d0 = max(abs(a - b) for a, b in zip(trip(c0), trip(g1)))
    S["make_system"] = make_split; dj = 0.0
    for f in (0.75, 1.0):
        cj = S["gate_c"](ft, f); dj = max(dj, max(abs(a - b) for a, b in zip(trip(cj), JN[ft][f"model_f{f:.2f}"]["c"])))
    S["make_system"] = ORIG
    dsf = max(abs(surf_kpc(ft, g["z"], lm, 2) / fld_kpc(ft, g["z"], lm) - 1) for g in S["LOV"]
              for lm in [math.log10(ORIG("group", g, g["R5"], g["g5"] + float(S["kvm18"](g["M5"])), g["z"], ft, 0.0)["Mb_fold"])])
    LOG.clear(); S["make_system"] = make_adopted; CFG.update(rule="model", r3fac=1.0, rem_inside=False); S["gate_c"](ft, 0.0); S["make_system"] = ORIG
    jc, jT, mono = 0.0, 0.0, True
    for sy in [x for x in LOG if not x["above"]]:
        if sy["Rset"] < sy["rta"]:
            a = float(sy["CS"](np.array([sy["Rset"] * (1 - 1e-12)]))[0]); b = float(sy["CS"](np.array([sy["Rset"] * (1 + 1e-12)]))[0]); jc = max(jc, abs(b / a - 1))
        jT = max(jT, abs(float(sy["CS"](np.array([sy["rta"]]))[0]) / sy["T"] - 1))
        rr = np.geomspace(1.0, 1.5 * sy["rta"], 3000); cc = sy["CS"](rr); mono = mono and bool(np.all(np.diff(cc) >= -1e-9 * cc.max()))
    ok = d0 <= 1e-6 and dj <= 1e-6 and dsf <= 1e-6 and jc <= 1e-6 and jT <= 1e-9 and mono
    ka4[ft] = dict(ref_vs_rb1=d0, jnt2_f075_f100=dj, surf_vs_fld=dsf, continuity=jc, charge=jT, monotone=mono, pass_=bool(ok))
    P(f"KA4 [{ft}] f 0 vs rb1.json G-H {d0:.1e}; JNT2 f 0.75 / 1.00 'c' {dj:.1e}; surf col 2 vs fld_kpc {dsf:.1e}; continuity at R_set {jc:.1e} "
      f"(line 1e-6: steps of 1e-12 in r); charge at r_ta {jT:.1e}; non-decreasing {mono} -> {'PASS' if ok else 'FAIL'}")
RES["KA4"] = ka4
if not all(v["pass_"] for v in ka4.values()):
    P("KA4 fails: no word is printed."); finish(1)

# ---- runs
RUNSPEC = [("primary", dict(rule="model", r3fac=1.0, rem_inside=False), "M200"), ("B-REM", dict(rule="model", r3fac=1.0, rem_inside=True), "M200"),
           ("B-FOLD", dict(rule="model", r3fac=1.0, rem_inside=False), "Mb"), ("B-MEAS", dict(rule="measured", r3fac=1.0, rem_inside=False), "M200"),
           ("B-R3x0.8", dict(rule="model", r3fac=0.8, rem_inside=False), "M200"), ("B-R3x1.25", dict(rule="model", r3fac=1.25, rem_inside=False), "M200"),
           ("TW2-R3x0.1", dict(rule="model", r3fac=0.1, rem_inside=False), "M200")]
def word(lab_adopt, lab_ref):
    if lab_ref != "CONSISTENT": return "NO VERDICT"
    return "NO POWER" if lab_adopt == "CONSISTENT" else "FAILS UNDER THE ADOPTED RULE"
for ft in FOOTS:
    R = RES["foot"][ft] = {}
    S["make_system"] = ORIG; c0 = S["gate_c"](ft, 0.0); R["reference"] = dict(median=c0["median"], lo=c0["lo"], hi=c0["hi"], label=c0["label"])
    R["law_JNT2_f1"] = dict(zip(("median", "lo", "hi"), JN[ft]["model_f1.00"]["c"]))
    P(f"[{ft}] reference (RB1 G-H): q {c0['median']:.4f} [{c0['lo']:.4f}, {c0['hi']:.4f}] {c0['label']}; JNT2 law (f 1): {R['law_JNT2_f1']['median']:.4f} [{R['law_JNT2_f1']['lo']:.4f}, {R['law_JNT2_f1']['hi']:.4f}]")
    for name, cfg, fold in RUNSPEC:
        LOG.clear(); CFG.update(cfg); S["make_system"] = make_adopted
        c = S["gate_c"](ft, 0.0, fold=fold); S["make_system"] = ORIG
        per = []
        g5 = {g["name"]: g for g in S["LOV"]}
        for sy in LOG:
            g = g5[sy["name"]]; q = c["per_group"][sy["name"]]["q"]
            per.append(dict(name=sy["name"], z=sy["z"], v200=sy["v"], vstar=sy["vstar"], above=sy["above"], R500=g["R5"], R3=sy["R3"], Rset=sy["Rset"], rta=sy["rta"],
                            R500_over_R3=(g["R5"] / sy["R3"]) if sy["R3"] == sy["R3"] else None, t=sy.get("t"), q=q, q_ref=c["per_group"][sy["name"]]["q_ref"]))
        w = word(c["label"], c0["label"])
        R[name] = dict(median=c["median"], lo=c["lo"], hi=c["hi"], label=c["label"], word=w, n_above=sum(p["above"] for p in per), per=per)
        inn = [p for p in per if not p["above"]]
        P(f"[{ft}] {name:11s}: q {c['median']:.4f} [{c['lo']:.4f}, {c['hi']:.4f}] {c['label']} -> {w}; above v* {R[name]['n_above']}; "
          f"R500 / R_3 {min(p['R500_over_R3'] for p in inn):.3f} to {max(p['R500_over_R3'] for p in inn):.3f}; q / q_ref {min(p['q'] / p['q_ref'] for p in inn):.3f} to {max(p['q'] / p['q_ref'] for p in inn):.3f}")
    pr = R["primary"]
    P(f"[{ft}] primary per group: " + "; ".join(f"{p['name']} {'ABOVE' if p['above'] else ''} R500/R_3 {p['R500_over_R3'] if p['R500_over_R3'] is None else round(p['R500_over_R3'], 3)} q {p['q']:.3f} (ref {p['q_ref']:.3f})" for p in pr["per"]))
    brw = {n: R[n]["word"] for n, _, _ in RUNSPEC if n not in ("primary", "TW2-R3x0.1")}
    bite = abs(R["TW2-R3x0.1"]["median"] - pr["median"])
    R["bite_TW2"] = bite
    R["final"] = dict(word=pr["word"], reading="READING UNCHANGED" if pr["word"] == "NO POWER" else "READING CHANGED",
                      robust="ROBUST" if all(v == pr["word"] for v in brw.values()) else "FRAGILE (" + ", ".join(k for k, v in brw.items() if v != pr["word"]) + ")",
                      brackets=brw)
    P(f"[{ft}] TW2 bite: |median shift| {bite:.4f} (line 0.005)")
anybite = any(RES["foot"][ft]["bite_TW2"] > 0.005 for ft in FOOTS); RES["TW2_bites"] = anybite
P(f"TW2 (R_3 x 0.1) bites on row 17: {anybite}")
for ft in FOOTS:
    fn = RES["foot"][ft]["final"]
    if not anybite: fn.update(word="NO VERDICT (TWIN DOES NOT BITE)", reading="READING CHANGED")
    P(f"WORD row 17 [{ft}]: {fn['word']}; {fn['reading']}, {fn['robust']}  (brackets {fn['brackets']})")
finish(0)
