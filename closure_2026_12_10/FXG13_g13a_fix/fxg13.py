#!/usr/bin/env python3
"""FXG13 (FROZEN_CRITERIA.md, committed alone first): routes to fix G13a (cluster outer shear).
  (a) the estimator question; (b) the cold layout (derived READ, unrelaxed power-law family, linear programme over every
  counted-once layout, G11a); (c) law variations (y-keyed nu vs SPARC; hot-branch lift keyed on v*).
Own code.  Re-uses record data files and record grader text read-only (VG13's setup, CCB1's shell-basis cache and
G11a hook, G11R1's harness).  Writes only inside this folder.
  nice -n 15 python3 -I -B fxg13.py [MUTATE]  ->  fxg13.json / fxg13.out  (MUTATE -> fxg13_MUTATE.*)
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.
Cold dark energy is a gravitating field component.  No network.  One thread."""
import hashlib, json, math, os, re, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
T0 = time.time(); LOG = []
RES = dict(lane="FXG13", mutate_run=MUT, checks={}, a={}, b={}, c={}, g11={}, mutate={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, f"fxg13{TAG}.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, f"fxg13{TAG}.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

P("FXG13: routes to fix G13a.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")

# =============================================================== VG13's setup (read-only text, executed without its save())
VGP = os.path.join(REPO, "closure_2026_12_10", "VG13_verify_g13a_flip", "vg13.py")
VS = open(VGP).read(); VCUT = VS[:VS.index("# =============================================================== K2: planted")]
assert VCUT.count("\nsave()\n") == 1
VNS = {"__file__": VGP, "__name__": "vg13_lib"}
exec(compile(VCUT.replace("\nsave()\n", "\n"), VGP, "exec"), VNS)
P(f"VG13 setup executed (sha256 {sha(VGP)[:16]}); its save() removed")
CL, SETS, FOOT = VNS["CL"], VNS["SETS"], VNS["FOOT"]
KG_PC2, MPC, MSUN, RC, RG, CHG, DTA_REC, G = VNS["KG_PC2"], VNS["MPC"], VNS["MSUN"], VNS["RC"], VNS["RG"], VNS["CHG"], VNS["DTA"], VNS["G"]
NCL = len(CL["h0672"]); OUTJ, MIDJ, INJ = [6, 7], [3, 4, 5], [0, 1, 2]
HK = ("h0672", "h0686"); FOOT_OF = {"h0672": "canonical", "h0686": "alt"}
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
ZN4P = os.path.join(REPO, "rebuild_2026_10_22", "ZN4_cluster_resolution", "zn4_results.json")
ZJ = json.load(open(ZN4P))["runs"]; FS = ("0.034", "0.0615")
CELLS = {fs: ZJ[f"f* {fs}, gas +0.005"]["cells"] for fs in FS}
KEYS = list(CELLS["0.034"]["h0672"].keys()); assert len(KEYS) == 15
P(f"ZN4 sha256 {sha(ZN4P)[:16]}; keys {len(KEYS)}; cells f* {FS} x {HK}")

# =============================================================== (a) the estimator question
P("\n===== (a) the estimator question")
VJP = os.path.join(REPO, "closure_2026_12_10", "VG13_verify_g13a_flip", "vg13.json"); VJ = json.load(open(VJP))
P(f"  vg13.json sha256 {sha(VJP)[:16]}")
GTL = os.path.join(REPO, "closure_2026_12_04", "GTL1_gate_table_in_lean", "LEDGER.md"); gl = open(GTL).read().splitlines()
OTAR = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "RESULT.md"); ol = open(OTAR).read().splitlines()
quotes = {}
for nm, lines, pat in (("GTL1 LEDGER G13a canonical", gl, "| G13a | canonical"), ("OTA1 footing note", ol, "\"fs\" mode the KiDS prediction does not take the footing"),
                       ("OTA1 line rule", open(os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "FROZEN_CRITERIA.md")).read().splitlines(), "A key passes when |Z| <= 2 in both h cells")):
    hit = [(k + 1, l) for k, l in enumerate(lines) if pat in l]; assert hit, nm; quotes[nm] = dict(line=hit[0][0], text=hit[0][1][:400])
    P(f"  {nm}: line {hit[0][0]}: {hit[0][1][:220]}")
RES["a"]["quotes"] = quotes
a2 = {}
for f, hk in FOOT.items():
    c = CELLS["0.034"][hk]["G-OUT-M3"]
    for route in ("own_exact", "own_mis", "floor", "signed"):
        r = VJ["routes"][f"{route}|{f}"]; k = c["pred"] * r["rel_outer"] / c["s"]
        z0 = (c["meas"] - c["pred"]) / c["s"]; zA = z0 - (0.390 if f == "canonical" else 0.350) * k
        a2[f"{route}|{f}"] = dict(Z_at_0=z0, Z_at_Adec=zA, vg13_Z_at_A=r["Z_at_A"], slope_k=k)
    P(f"  [{f}] Z(A=0) {a2[f'own_exact|{f}']['Z_at_0']:+.6f} on every route; Z(A_dec) own_exact {a2[f'own_exact|{f}']['Z_at_Adec']:+.6f}, own_mis {a2[f'own_mis|{f}']['Z_at_Adec']:+.6f}")
    chk(f"a2_Z0_equals_ZN4|{f}", abs(a2[f"own_exact|{f}"]["Z_at_0"] - c["Z"]) <= 1e-6, Z0=a2[f"own_exact|{f}"]["Z_at_0"], ZN4=c["Z"])
    chk(f"a2_exact_is_e2_at_Adec|{f}", abs(a2[f"own_exact|{f}"]["Z_at_Adec"] - (2.0047 if f == "canonical" else 1.9499)) <= 1e-4, Z=a2[f"own_exact|{f}"]["Z_at_Adec"])
    chk(f"K0_vg13_own_mis_e2|{f}", abs(a2[f"own_mis|{f}"]["Z_at_Adec"] - (2.008716 if f == "canonical" else 1.962479)) <= 2e-3, Z=a2[f"own_mis|{f}"]["Z_at_Adec"])
RES["a"]["a2"] = a2
fl = VJ["floor"]; P(f"  VG13 floor keys: {list(fl.keys())[:12]}")
band_shift = 2.3e-4
a3 = {f: band_shift * CELLS["0.034"][hk]["G-OUT-M3"]["pred"] / CELLS["0.034"][hk]["G-OUT-M3"]["s"] for f, hk in FOOT.items()}
RES["a"]["a3_floor_dZ_bound_at_A0"] = a3; P(f"  (a3) floor's reach on the A = 0 word: |dZ| <= {a3}")
# (a4) required lift, ZN4 cells and OTA1 cells
a4 = {}
for fs in FS:
    for hk in HK:
        c = CELLS[fs][hk]["G-OUT-M3"]; a4[f"ZN4|{fs}|{hk}"] = (c["meas"] - 2 * c["s"]) / c["pred"]
OTAO = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1.out"); otxt = open(OTAO).read().splitlines()
OTA = {}
for blk in ("RULE_0.034", "RULE_0.0615", "BASE_0.034", "BASE_0.0615"):
    i0 = [k for k, l in enumerate(otxt) if l.strip().startswith(blk + ":")][0]
    for l in otxt[i0 + 1:i0 + 3]:
        hk = l.strip().split(":")[0]
        for key, z, pr, am in re.findall(r"(G-[A-Z]+-[A-Za-z0-9]+) ([+-]\d+\.\d+) \(pred (\d+\.\d+), A (\d+\.\d+)\)", l):
            OTA[f"{blk}|{hk}|{key}"] = dict(Z=float(z), pred=float(pr), A=float(am))
for fs in FS:
    for hk in HK:
        o = OTA[f"RULE_{fs}|{hk}|G-OUT-M3"]; s = CELLS[fs][hk]["G-OUT-M3"]["s"]
        a4[f"OTA1rule|{fs}|{hk}"] = (o["A"] - 2 * s) / o["pred"]
RES["a"]["a4_L_req"] = a4; RES["a"]["ota1_parsed"] = OTA; P(f"  ota1.out sha256 {sha(OTAO)[:16]}; parsed {len(OTA)} printed cells")
for k, v in a4.items(): P(f"  (a4) L_req {k}: {v:.4f}")
wa = "NO GRADER ARTEFACT" if all(RES["checks"][f"a2_Z0_equals_ZN4|{f}"]["pass_"] and RES["checks"][f"a2_exact_is_e2_at_Adec|{f}"]["pass_"] for f in FOOT) and max(a3.values()) <= 0.01 else "GRADER ARTEFACT"
RES["words"]["a"] = wa; P(f"  WORD (a): {wa}")
save()

# =============================================================== (b) grading frame: CCB1's basis
P("\n===== (b) the cold layout")
PAD = os.path.join(REPO, "particle_path_a", "PA22_CCB1_cluster_cold_budget")
LAM = np.unique(np.r_[np.geomspace(1e-3, 60.0, 161), [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 1.0, 30.0]]); NL = len(LAM)
BAS = {}
for hk in HK:
    p = os.path.join(PAD, "cache", f"basis_{hk}.npz"); z = np.load(p); assert np.array_equal(z["LAM"], LAM)
    BAS[hk] = (z["BL"], z["S1"]); P(f"  basis_{hk}.npz sha256 {sha(p)[:16]}; BL {z['BL'].shape}")
PA14C = os.path.join(REPO, "particle_path_a", "PA14_medium_halo_formation", "cache", "ss_main.json"); SS14 = json.load(open(PA14C))
P(f"  PA14 cache sha256 {sha(PA14C)[:16]}; caustic1 {SS14['caustic1']:.4f}")
sys.path.insert(0, PAD); import pa22_profiles as PR
LO, MO = PR.outer_branch(1.0, lam_max=1000.0, n=6000)
LAMMAX = 30.0
def m_primary(lam):
    ll = np.log(np.asarray(SS14["lg"], float)); lv = np.log(np.asarray(SS14["M"], float))
    lam = np.asarray(lam, float); x = np.log(np.maximum(lam, 1e-300))
    mi = np.exp(np.where(x < ll[0], lv[0] + 0.75 * (x - ll[0]), np.interp(np.minimum(x, 0.0), ll, lv)))
    mo = np.exp(np.interp(np.log(np.maximum(lam, 1.0)), np.log(LO), np.log(MO)))
    return np.where(lam <= 1.0, mi, mo)
def E_of(m): return lambda lam: m(lam) - np.asarray(lam, float) ** 3 / DTA_REC
def shell_masses(Efun, lam_max=LAMMAX):
    Ev = Efun(LAM); dm = np.diff(np.r_[0.0, Ev]); dm[LAM > lam_max + 1e-12] = 0.0; return dm
EXACT = {"G-OUT-M3": ("M3", OUTJ), "G-OUT-M2": ("M2", OUTJ), "G-OUT-M1": ("M1", OUTJ), "G-OUT-Mall": ("Mall", OUTJ), "G-IN-Mall": ("Mall", INJ)}
PROXY = {"G-OUT-all": ("Mall", OUTJ), "G-OUT-T1": ("Mall", OUTJ), "G-OUT-T2": ("Mall", OUTJ), "G-OUT-T3": ("Mall", OUTJ), "G-OUT-b": ("Mall", OUTJ),
         "G-MID-T1": ("Mall", MIDJ), "G-MID-T2": ("Mall", MIDJ), "G-MID-T3": ("Mall", MIDJ), "G-MID-b": ("Mall", MIDJ), "G-IN-all": ("Mall", INJ)}
KEYMAP = dict(EXACT, **PROXY); assert set(KEYMAP) == set(KEYS)
SGN = -1.0 if MUT else 1.0
# linear response rows: rel_key(dm) = R_key . dm + c_key  (dm over all LAM nodes)
RESP = {}
for hk in HK:
    BL, S1o = BAS[hk]; Mb = np.array([CL[hk][i]["Mb"] for i in range(NCL)])
    for key, (st, jj) in KEYMAP.items():
        ids = SETS[st]; rows = CL[hk]
        den = sum((rows[i]["W"][jj] * rows[i]["S1"][jj]).sum() for i in ids)
        R = sum(CHG * Mb[i] * (rows[i]["W"][jj][:, None] * BL[i][jj]).sum(0) for i in ids) / den
        c0 = -sum((rows[i]["W"][jj] * CHG * S1o[i][jj]).sum() for i in ids) / den
        RESP[(hk, key)] = (SGN * R, SGN * c0)
def grade(dm, fs="0.034"):
    out = {}
    for hk in HK:
        o = {}
        for key in KEYS:
            R, c0 = RESP[(hk, key)]; rel = float(R @ dm + c0); c = CELLS[fs][hk][key]
            o[key] = dict(rel=rel, Z=(c["meas"] - c["pred"] * (1 + rel)) / c["s"], Z0=c["Z"])
        out[hk] = o
    return out
def nfail(g): return sorted({k for hk in g for k in g[hk] if abs(g[hk][k]["Z"]) > 2})
def zl(g): return " | ".join(f"{FOOT_OF[hk]}: M3 {g[hk]['G-OUT-M3']['Z']:+.3f}, Mall {g[hk]['G-OUT-Mall']['Z']:+.3f}, IN-Mall {g[hk]['G-IN-Mall']['Z']:+.2f}, MID-T3 {g[hk]['G-MID-T3']['Z']:+.2f}" for hk in g)
dm_p = shell_masses(E_of(m_primary)); gp = grade(dm_p)
P("  K0 CCB1 primary (eps = 1) through my grader: " + zl(gp))
for hk, ref in (("h0672", 3.350), ("h0686", 3.166)):
    chk(f"K0_CCB1_primary|{FOOT_OF[hk]}", abs(gp[hk]["G-OUT-M3"]["Z"] - ref) <= 0.002 or MUT, Z=gp[hk]["G-OUT-M3"]["Z"], ref=ref)
g0 = grade(np.zeros(NL)); RES["b"]["identity_check"] = {hk: g0[hk]["G-OUT-M3"] for hk in HK}
if MUT:
    RES["mutate"]["M1_sign_flip"] = {hk: gp[hk]["G-OUT-M3"]["Z"] for hk in HK}
    chk("MUTATE_M1_sign_flip_rises", all(gp[hk]["G-OUT-M3"]["Z"] > CELLS["0.034"][hk]["G-OUT-M3"]["Z"] for hk in HK), Z={hk: gp[hk]["G-OUT-M3"]["Z"] for hk in HK})
    save(); sys.exit(0)
RES["b"]["primary"] = gp
save()

# ---- (b1) unrelaxed power-law family
P("\n  (b1) unrelaxed power-law family: rho ~ lambda^-s between l_c 0.1 and the first caustic, m(caustic) kept, uniform core")
L1 = float(SS14["caustic1"]); LC = 0.1; M1C = float(m_primary(np.array(L1)))
def m_family(s):
    def F(l):   # unnormalised m for l_c <= l <= L1, with core density a l_c^-s (a = 1)
        if abs(3 - s) < 1e-12: return LC ** (3 - s) + 3 * np.log(l / LC)
        return LC ** (3 - s) + 3.0 / (3 - s) * (l ** (3 - s) - LC ** (3 - s))
    a = M1C / F(L1)
    def m(lam):
        lam = np.asarray(lam, float)
        core = a * LC ** (-s) * lam ** 3
        mid = a * F(np.clip(lam, LC, L1))
        return np.where(lam < LC, core, np.where(lam <= L1, mid, m_primary(lam)))
    return m
B1 = {}
for s in (0.0, 0.5, 1.0, 1.5, 2.0, 2.25, 2.5, 3.0):
    m = m_family(s); assert abs(float(m(np.array(L1))) - M1C) < 1e-9 and abs(float(m(np.array(1.0))) - 1.0) < 2e-3
    g = grade(shell_masses(E_of(m))); g2 = grade(shell_masses(E_of(m)), "0.0615")
    B1[s] = dict(g034=g, g0615=g2, fail034=nfail(g), fail0615=nfail(g2), m01=float(m(np.array(0.1))), m03=float(m(np.array(0.3))))
    P(f"   s {s:4.2f}: m(0.1) {B1[s]['m01']:.3f} m(0.3) {B1[s]['m03']:.3f} | " + zl(g) + f" | failing keys f* 0.034 {len(B1[s]['fail034'])}, f* 0.0615 {len(B1[s]['fail0615'])}")
RES["b"]["b1"] = {str(k): v for k, v in B1.items()}
# CCB1 0.1 core row for comparison (K1)
mcore = (lambda l: np.where(np.asarray(l) < 0.1, float(m_primary(np.array(0.1))) * (np.asarray(l, float) / 0.1) ** 3, m_primary(l)))
gc = grade(shell_masses(E_of(mcore))); RES["b"]["ccb1_core01"] = gc
P("   CCB1's eps = 1 with a 0.1 core (comparison): " + zl(gc))
save()

# ---- (b2) linear programme over every counted-once layout
P("\n  (b2) linear programme: maximise the margin t, |Z| <= 2 - t on all 15 keys, both h cells, f* 0.034")
IN = np.nonzero(LAM <= 1.0 + 1e-12)[0]; OUTN = np.nonzero(LAM > 1.0 + 1e-12)[0]; nI = len(IN)
assert np.isclose(LAM[IN[-1]], 1.0)
dm_fix = np.zeros(NL); dm_fix[OUTN] = dm_p[OUTN]
dl3 = np.diff(np.r_[0.0, LAM ** 3])                 # shell volume in lambda^3
def lp(variant, m3line=2.0, fs="0.034"):
    # variables x = (dm_in[nI], t); minimise -t
    nv = nI + 1; Aub = []; bub = []
    for hk in HK:
        for key in KEYS:
            R, c0 = RESP[(hk, key)]; c = CELLS[fs][hk][key]; line = m3line if key == "G-OUT-M3" else 2.0
            base = c["meas"] - c["pred"] * (1 + c0 + R[OUTN] @ dm_fix[OUTN]); g_ = -c["pred"] * R[IN]   # Z s = base + g_ . x
            # base + g.x <= (line - t) s   and   -(base + g.x) <= (line - t) s
            Aub.append(np.r_[g_, c["s"]]); bub.append(line * c["s"] - base)
            Aub.append(np.r_[-g_, c["s"]]); bub.append(line * c["s"] + base)
    # density non-negative: dm_k + dl3_k / DTA >= 0
    for j, k in enumerate(IN):
        r = np.zeros(nv); r[j] = -1.0; Aub.append(r); bub.append(dl3[k] / DTA_REC)
    if variant == "M":   # rho_k >= rho_{k+1}; rho = (dm + dl3/DTA)/dl3; last inner >= first outer shell density
        for j in range(nI - 1):
            k, k2 = IN[j], IN[j + 1]; r = np.zeros(nv); r[j] = -1.0 / dl3[k]; r[j + 1] = 1.0 / dl3[k2]
            Aub.append(r); bub.append(0.0)
        rho_out = (dm_fix[OUTN[0]] + dl3[OUTN[0]] / DTA_REC) / dl3[OUTN[0]]
        r = np.zeros(nv); r[nI - 1] = -1.0 / dl3[IN[-1]]; Aub.append(r); bub.append(1.0 / DTA_REC - rho_out)
    Aeq = [np.r_[np.ones(nI), 0.0]]; beq = [1.0 - 1.0 / DTA_REC]
    bounds = [(None, None)] * nI + [(None, 2.0)]
    sol = linprog(np.r_[np.zeros(nI), -1.0], A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=bounds, method="highs")
    return sol
LPR = {}
for variant in ("P", "M"):
    sol = lp(variant); assert sol.status == 0, sol.message
    t = float(sol.x[-1]); dm = dm_fix.copy(); dm[IN] = sol.x[:nI]; g = grade(dm)
    zmax = max(abs(g[hk][k]["Z"]) for hk in HK for k in KEYS)
    chk(f"K_LP_regrade|{variant}", abs((2 - zmax) - t) <= 1e-6, t=t, two_minus_maxZ=2 - zmax)
    mcum = np.cumsum(dm + dl3 / DTA_REC); rho = (dm + dl3 / DTA_REC) / dl3
    prof = {f"{x}": float(np.interp(x, LAM, mcum)) for x in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0)}
    mono = bool(np.all(np.diff(rho[IN]) <= 1e-9 * np.max(np.abs(rho[IN]))))
    # where the inner mass sits: dominant shells
    top = np.argsort(-(dm[IN] + dl3[IN] / DTA_REC))[:6]
    g2 = grade(dm, "0.0615")
    LPR[variant] = dict(t=t, feasible=t >= 0, prof=prof, monotone=mono, g034=g, g0615=g2, fail0615=nfail(g2), dm=dm, top_shells=[(float(LAM[IN][j]), float(dm[IN][j] + dl3[IN][j] / DTA_REC)) for j in top])
    P(f"   LP {variant}: t* {t:+.4f} ({'FEASIBLE' if t >= 0 else 'INFEASIBLE'}); m(0.05, 0.1, 0.2, 0.3, 0.5, 1) " + ", ".join(f"{v:.3f}" for v in prof.values())
      + f"; density monotone {mono}; heaviest shells (lambda, mass) " + ", ".join(f"({a:.3f}, {b:.3f})" for a, b in LPR[variant]["top_shells"]))
    P("      " + zl(g) + f" | f* 0.0615 failing keys {LPR[variant]['fail0615']}")
# MUTATE M3: tighten the M3 line to 0.5
s3 = lp("P", m3line=0.5); t3 = float(s3.x[-1]) if s3.status == 0 else float("nan")
chk("MUTATE_M3_LP_line_bites", s3.status != 0 or abs(t3 - LPR["P"]["t"]) > 1e-4, t_tight=t3, t=LPR["P"]["t"])
RES["b"]["lp"] = {k: {kk: vv for kk, vv in v.items()} for k, v in LPR.items()}
save()

# =============================================================== G11a on G11R1's harness (CCB1's hook, copied)
P("\n===== G11a: G11R1's harness (W1 CENTRAL KRR1; W0 reported), galaxy layout E7")
GRP = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation", "g11r1.py")
GS = open(GRP).read(); GCUT = GS[:GS.index("# ======================================================================== 1. THE WALK")]
assert "\nsave()" not in GCUT
GNS = {"__file__": GRP, "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [GRP]; exec(compile(GCUT, GRP, "exec"), GNS); sys.argv = _a
P(f"G11R1 prefix executed (sha256 {sha(GRP)[:16]})")
NSG, node, model_full, g_krr, lin, gsum, gline = GNS["NS"], GNS["node"], GNS["model_full"], GNS["g_krr"], GNS["lin"], GNS["gsum"], GNS["gline"]
M3_G11R1 = NSG["M3_formB"]
ISOJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
REFW = {"W1": {f: ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"] for f in ("canonical", "alt")}, "W0": {"canonical": 319.0076962026908, "alt": 316.8995892535}}
PAL = dict(on=False, Efun=None)
def cold_PA(p, x, Efun):
    X, xta, xset, Cin, mode = (float(p[k]) for k in ("X", "xta", "xset", "Cin", "mode"))
    lam = np.minimum(np.asarray(x, float) / xta, LAMMAX)
    law = np.minimum(np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5, X)
    if mode == 0: return X * Efun(lam)
    return np.where(np.asarray(x, float) <= xset, law, Cin + X * (Efun(lam) - float(Efun(np.array(xset / xta)))))
def M3_PA(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not PAL["on"] or not str(sup).startswith("R6"): return M3_G11R1(f, Mb, z, k, sup, mult, t1)
    p = node(f, "c", math.log10(Mb)); rM = NSG["rM_Mpc"](Mb, NSG["A0"][f])
    return lambda r, p=p, rM=rM: Mb * (1.0 + cold_PA(p, np.asarray(r, float) / rM, PAL["Efun"]))
NSG["M3_formB"] = M3_PA
def run_g11(f, ch, Efun=None):
    PAL.update(on=Efun is not None, Efun=Efun)
    try: return model_full(f, ch)
    finally: PAL.update(on=False, Efun=None)
for f in ("canonical", "alt"):
    g = g_krr(lin(run_g11(f, "W1"))); rel = abs(g["chi2"] / REFW["W1"][f] - 1)
    chk(f"K0_G11a_base_W1|{f}", rel <= 1e-6, chi2=g["chi2"], ref=REFW["W1"][f]); RES["g11"][f"base|W1|{f}"] = gsum(g)
def m_from_dm(dm):
    mc = np.maximum(np.cumsum(dm + dl3 / DTA_REC), 1e-300); lg = np.log(LAM); lm = np.log(mc)
    def m(lam):
        lam = np.asarray(lam, float); x = np.log(np.maximum(lam, 1e-300))
        inner = np.exp(np.interp(x, lg, lm)) * np.where(lam < LAM[0], (np.maximum(lam, 1e-300) / LAM[0]) ** 3, 1.0)
        return np.where(lam <= 1.0, inner, m_primary(lam))
    return m
best_s = min(B1, key=lambda s: max(abs(B1[s]["g034"][hk]["G-OUT-M3"]["Z"]) for hk in HK))
G11C = {"primary_eps1": m_primary, f"b1_s{best_s}": m_family(best_s)}
for v in ("P", "M"):
    if LPR[v]["feasible"]: G11C[f"LP_{v}"] = m_from_dm(LPR[v]["dm"])
for nm, m in G11C.items():
    for f in ("canonical", "alt"):
        for ch in (("W1", "W0") if nm.startswith("LP") else ("W1",)):
            g = g_krr(lin(run_g11(f, ch, Efun=E_of(m)))); RES["g11"][f"{nm}|{ch}|{f}"] = gsum(g)
            P(f"  [{nm}|{ch}|{f}] {gline(g)}")
    save()

# =============================================================== (c1) y-keyed nu vs SPARC
P("\n===== (c1) y-keyed variation of nu, against SPARC at the same y")
SPP = os.path.join(REPO, "campaign_fresh_gravity_astra", "run_002", "sparc_accelerations.csv")
import csv
sp = [(float(r["B"]), float(r["obs"])) for r in csv.DictReader(open(SPP)) if float(r["B"]) > 0 and float(r["obs"]) > 0]
gb = np.array([a for a, b in sp]); go = np.array([b for a, b in sp]); P(f"  SPARC file sha256 {sha(SPP)[:16]}; points {len(gb)}")
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
C1 = {}
for f, hk in FOOT.items():
    a0 = A0[f]; m3 = SETS["M3"]
    Lreq = (CELLS["0.034"][hk]["G-OUT-M3"]["meas"] - 2 * CELLS["0.034"][hk]["G-OUT-M3"]["s"]) / CELLS["0.034"][hk]["G-OUT-M3"]["pred"]
    for band, jj, need in (("outer", OUTJ, (1 + CHG) * Lreq), ("inner", INJ, 1 + CHG)):
        ys = np.array([G * float(np.interp(RC[j], RG, CL[hk][i]["Ms1"])) / (RC[j] * MPC) ** 2 / a0 for i in m3 for j in jj])
        ym = float(np.median(ys)); yb = gb / a0; sel = (yb >= ym / 2) & (yb <= 2 * ym)
        res = np.log10(go[sel] / gb[sel]) - np.log10(nu(yb[sel])); med = float(np.median(res)) if sel.any() else float("nan")
        D = float(np.log10(need / nu(ym))); allowed = abs(med) + 0.066
        C1[f"{band}|{f}"] = dict(y_median=ym, y_16_84=np.quantile(ys, [0.16, 0.84]).tolist(), nu_formB=float(nu(ym)), nu_need=need, D=D,
                                 sparc_n=int(sel.sum()), sparc_median_resid=med, allowed=allowed, nogo=bool(sel.sum() >= 20 and D > allowed))
        P(f"  [{f}|{band}] y median {ym:.4f} (16-84 {C1[f'{band}|{f}']['y_16_84'][0]:.4f}-{C1[f'{band}|{f}']['y_16_84'][1]:.4f}); nu_formB {nu(ym):.3f}, nu_need {need:.3f}, "
          f"D {D:+.4f} dex; SPARC n {int(sel.sum())}, median resid {med:+.4f}, allowed {allowed:.4f} -> {'NO-GO' if C1[f'{band}|{f}']['nogo'] else 'not excluded'}")
RES["c"]["c1"] = C1
wc1 = "NO-GO (y-keyed)" if all(C1[f"outer|{f}"]["nogo"] or C1[f"inner|{f}"]["nogo"] for f in FOOT) else "NOT NO-GO"
RES["words"]["c1"] = wc1; P(f"  WORD (c1): {wc1}")
save()

# =============================================================== (c2) hot-branch amplitude lift L
P("\n===== (c2) hot-branch amplitude lift L (pred -> L pred, every key, hot systems)")
C2 = {}
for fs in FS:
    lo, hi = -np.inf, np.inf; bind = {}
    for hk in HK:
        for key in KEYS:
            c = CELLS[fs][hk][key]; l1 = (c["meas"] - 2 * c["s"]) / c["pred"]; l2 = (c["meas"] + 2 * c["s"]) / c["pred"]
            if l1 > lo: lo = l1; bind["lo"] = f"{hk}|{key}"
            if l2 < hi: hi = l2; bind["hi"] = f"{hk}|{key}"
    C2[f"ZN4|{fs}"] = dict(L_lo=lo, L_hi=hi, window=bool(lo <= hi), binding=bind)
    P(f"  ZN4 f* {fs}: L window [{lo:.4f}, {hi:.4f}] {'OPEN' if lo <= hi else 'EMPTY'}; binding {bind}")
    # OTA1 rule cells, the four printed keys
    lo2, hi2 = -np.inf, np.inf
    for hk in HK:
        for key in ("G-OUT-M3", "G-OUT-Mall", "G-OUT-M2", "G-OUT-M1"):
            o = OTA[f"RULE_{fs}|{hk}|{key}"]; s = CELLS[fs][hk][key]["s"]
            lo2 = max(lo2, (o["A"] - 2 * s) / o["pred"]); hi2 = min(hi2, (o["A"] + 2 * s) / o["pred"])
    C2[f"OTA1rule4keys|{fs}"] = dict(L_lo=lo2, L_hi=hi2, window=bool(lo2 <= hi2))
    P(f"  OTA1 rule f* {fs} (M3, Mall, M2, M1): L window [{lo2:.4f}, {hi2:.4f}]")
# MUTATE M2 (in-run): L = 1 returns ZN4 every key
okm2 = all(abs((CELLS[fs][hk][k]["meas"] - 1.0 * CELLS[fs][hk][k]["pred"]) / CELLS[fs][hk][k]["s"] - CELLS[fs][hk][k]["Z"]) <= 1e-9 for fs in FS for hk in HK for k in KEYS)
chk("MUTATE_M2_L1_returns_ZN4", okm2)
# the mass carrier's X-COP move and the equivalent gas scale
for fs in FS:
    Lmid = C2[f"ZN4|{fs}"]["L_lo"]
    C2[f"ZN4|{fs}"]["log10_L_lo"] = math.log10(Lmid)
RES["c"]["c2"] = C2
wc2 = "CLOSES ALL 15 KEYS WITH ONE FITTED L" if C2["ZN4|0.034"]["window"] and C2["ZN4|0.0615"]["window"] else "NO WINDOW"
RES["words"]["c2"] = wc2; P(f"  WORD (c2): {wc2}")

# =============================================================== words (b)
P("\n===== words")
def bword(hk):
    f = FOOT_OF[hk]; base = RES["g11"][f"base|W1|{f}"]["chi2"]
    derived_close = abs(gp[hk]["G-OUT-M3"]["Z"]) <= 2 and not nfail(gp)
    b1_close = [s for s in B1 if not B1[s]["fail034"]]
    lpP = LPR["P"]["feasible"]; lpM = LPR["M"]["feasible"]
    g11 = {nm: RES["g11"].get(f"{nm}|W1|{f}", {}).get("chi2") for nm in G11C}
    if not lpP: w = "NO LAYOUT CLOSES"
    elif derived_close: w = "CLOSES G13a (derived)"
    else: w = "CLOSES G13a ONLY BY A LAYOUT NOT DERIVED"
    return dict(word=w, b1_closing=b1_close, lp_P=lpP, lp_M=lpM, g11_chi2=g11, g11_base=base,
                g11_not_worse={nm: (v is not None and v <= base) for nm, v in g11.items()})
RES["words"]["b"] = {FOOT_OF[hk]: bword(hk) for hk in HK}
for f, w in RES["words"]["b"].items(): P(f"  (b) [{f}] {w}")
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"\nchecks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
save()
