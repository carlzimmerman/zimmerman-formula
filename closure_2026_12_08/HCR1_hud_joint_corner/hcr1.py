#!/usr/bin/env python3
"""HCR1: does G10c's HUD low survive when the red teams' justified corrections are combined (jointly, per object)?
Criteria: HCR1_CRITERIA.md (committed alone before this code; origin 6a8f40b3ae).

    nice -n 15 python3 -I -B hcr1.py            -> hcr1.out, hcr1.json, hcr1_table.csv
    nice -n 15 python3 -I -B hcr1.py --mutate   -> hcr1_MUTATE.out (nu = 1 through hiw1's own flag; all-off; word flip)

Reuse, read only (sha256-pinned, never edited, never run as a whole): inc2.py imported as a module (its own `import hiw1`
gives the HUD / FRIDA rows, the HI forward model, the law gl and boot_median); lcu1.py executed up to its main line;
mir1.py executed up to its evaluation section (ring-code disc force, FRIDA median Sigma_HI shape, 1D-averaged g_law);
hrc1.py read as text for Shi+2021's tilted-ring table. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark
energy is a gravitating field component, never a particle. Adopts nothing; changes no gate word."""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, csv, hashlib, io, contextlib, ast, time, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np
from scipy.optimize import curve_fit

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
C19 = os.path.join(ROOT, "closure_2026_11_19")
MUT = "--mutate" in sys.argv
TAG = "hcr1_MUTATE" if MUT else "hcr1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------- 0. pins
PIN = {
 "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py": "4a1440a956b6d38aff5d53aaf088a55b3f509d80c569063dbab08188133afd59",
 "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv": "7bcd6853fd23022180c82ea3d7da7d7c3c0c14ad85b5e236deb3313cea23656d",
 "closure_2026_11_19/INC2_udg_inclination_selection/inc2.py": "627d08dd977e9c3c665c98ac56bd6560a420a9a86975cf46ed5c07d6da267308",
 "closure_2026_11_19/LCU1_lcdm_on_hud_wall/lcu1.py": "3b0fc83d49c645a228798183f457f75a2313761c3749b866e93e13b45cde5d75",
 "closure_2026_11_19/LCU1_lcdm_on_hud_wall/lcu1.json": "44231212c7a1849974fc0905c11d56b41a877a1b5763516b81a26837e77383bb",
 "closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1.py": "976e1b3fcb85e82bfe3853141fb1337eb1c1a58f2fab4c72cf086abbc7938553",
 "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1.py": "ea0aaf3d5c15018467488b0b3867040c7ef1bb9627a2830818bba8feca1f482d",
 "real_research/data/alfalfa_huds_leisman2017.tsv": "b07be422ab7df813aacff68d7fd344b4215d2753b0beec538d17591edbdad562",
 "real_research/data/alfalfa_sdss_durbala2020_t1.tsv": "29a3ef06134279b3a611d5d1a5e69db40203865e6a376146f5466933a01beadc",
 "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv": "6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82",
 "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1_results.json": "347ffc7783d7cad84d1080114a2db9e21a4827f6e7355a4bd1c6cd4560b3bc6f"}
for rel, sha in PIN.items():
    got = hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()
    if got != sha:
        print(f"PIN MISMATCH {rel}: {got}"); sys.exit(2)

# ------------------------------------------------------------- 1. read-only reuse
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(C19, "INC2_udg_inclination_selection"))
with contextlib.redirect_stdout(io.StringIO()):
    import inc2 as I                  # imports hiw1 (MUT follows our argv: --mutate -> nu = 1)
H = I.H
assert H.MUT == MUT
LCU = os.path.join(C19, "LCU1_lcdm_on_hud_wall", "lcu1.py")
_s = open(LCU).read(); _s = _s[:_s.index("# ================================================================== main")]
LC = {"__file__": LCU, "__name__": "lcu1_lib"}
_argv = sys.argv[:]; sys.argv = [LCU]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(_s, LCU, "exec"), LC)
sys.argv = _argv
MIR = os.path.join(C19, "MIR1_mirashi_udgs_and_agc242019_distance", "mir1.py")
_s = open(MIR).read(); _s = _s[:_s.index("# ---------------- one evaluation")]
ML_ = {"__file__": MIR, "__name__": "mir1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(_s, MIR, "exec"), ML_)
disc_g, RG, XGM, SHAPE, HZ, g_law, invert = (ML_[k] for k in ("disc_g", "RG", "XG", "SHAPE", "HZ", "g_law", "invert"))
_hs = open(os.path.join(ROOT, "closure_2026_12_07", "HRC1_hud_resolved_curves", "hrc1.py")).read()
SHI = ast.literal_eval(_hs[_hs.index("SHI_CURVE = ") + len("SHI_CURVE = "):].split("\n")[0])

G, MSUN, KPC, A0, A0_MOND = H.G, H.MSUN, H.KPC, H.A0, H.A0_MOND
FEET = ("canonical", "alt")
LINE = -0.10
HUD0 = H.HUD
CEN = dict(H.CENTRAL)                 # inc stat, q0 0.35, rt 0.5, sig 8, adc on, H0 70, hi 1, he 1.33, ml 1, di 0
CEN.update(inc="cen", geom="point")

# ------------------------------------------------------------- 2. levels
def fit_rt():
    R = np.array([p[0] for p in SHI]); V = np.array([p[1] for p in SHI]); e = np.array([p[2] for p in SHI])
    f = lambda r, vf, rt: vf * (1 - np.exp(-r / rt))
    (vf, rt), cov = curve_fit(f, R, V, p0=(45.0, 4.0), sigma=e, absolute_sigma=True, maxfev=20000)
    return float(vf), float(rt), float(np.sqrt(cov[1, 1]))
VF_SHI, RT_SHI, ERT_SHI = fit_rt()
R50_242019 = H.T2["AGC 242019"][7]
RT_MEAS = min(RT_SHI / R50_242019, 1.0)

BETAS = {"SB": I.BETA_SB, "SBown": 2.5 * I.k_ind, "r": I.BETA_R, "FRIDA": I.BETA_FRIDA, "0": 0.0}
BAS = ("pop", 0.08, 0.15, 0.25)
INC_J = ["cen", "durbala"] + [(f, b, a) for f in ("T35", "O50", "R45") for b in BETAS for a in BAS]
INC_JP = INC_J + [("O20", b, a) for b in BETAS for a in BAS]
LEV_J = dict(inc=INC_J, rt=[0.25, 0.5, RT_MEAS], sig=[4.0, 6.0, 8.0, 10.0], H0=[67.0, 70.0, 74.0], ml=[0.5, 1.0, 2.0],
             he=[1.33, 1.36], geom=["point", "disc"])
LEV_JP = dict(LEV_J, inc=INC_JP, rt=[0.25, 0.5, RT_MEAS, 1.0], hi=[0.9, 1.0, 1.1])
ORDER_J = ["inc", "rt", "sig", "H0", "ml", "he", "geom"]
ORDER_JP = ["inc", "rt", "sig", "H0", "ml", "hi", "he", "geom"]
def lab(k, v):
    if k == "inc":
        if v == "cen": return "inc HIW1 stat q0 0.35 beta 0 pop"
        if v == "durbala": return "inc HIW1 Durbala b/a"
        return f"inc {v[0]} beta_{v[1]} ({BETAS[v[1]]:.2f}) {'pop' if v[2] == 'pop' else 'b/a s ' + str(v[2])}"
    return f"{k} {v}"

# ------------------------------------------------------------- 3. the joint chain
VC_CACHE, PR_CACHE = {}, {}
def vc_all(rows, tag, Pm):
    k = (tag, Pm["inc"], Pm["rt"], Pm["sig"], Pm["adc"], Pm["H0"], Pm["hi"])
    if k in VC_CACHE: return VC_CACHE[k]
    out = []
    for h in rows:
        inc = Pm["inc"]
        if inc == "cen":
            out.append(H.hud_vc(h, dict(Pm, inc="stat", q0=0.35), {(0.35, Pm["sig"], Pm["rt"], Pm["adc"], "stat"): 0.0}))
        elif inc == "durbala":
            out.append(H.hud_vc(h, dict(Pm, inc="durbala", q0=0.35), {}))
        else:
            fam, bk, ba = inc
            p = I.pci(fam, BETAS[bk], None if ba == "pop" else h["ba"], None if ba == "pop" else ba)
            out.append(I.hud_vc_w(h, p, Pm, True))
    VC_CACHE[k] = out
    return out
def gN_disc(h, Pm):
    dfac = 70.0 / Pm["H0"]
    Mg = Pm["he"] * Pm["hi"] * h["MHI"] * dfac ** 2; Ms = H.MLR * Pm["ml"] * h["Lr"] * dfac ** 2
    Rhi = 0.5 * 10 ** (0.506 * math.log10(Pm["hi"] * h["MHI"] * dfac ** 2) - 3.293)   # Wang+2016 (HIW1 / HRC1)
    Rd = h["rh"] * dfac / 1.678
    sg = Mg * np.interp(RG / Rhi, XGM, SHAPE, left=SHAPE[0], right=0.0) / (Rhi * KPC) ** 2 * MSUN
    ss = Ms * MSUN / (2 * math.pi * (Rd * KPC) ** 2) * np.exp(-RG / Rd)
    R = 3 * h["rh"] * dfac
    return float(disc_g(np.array([R]), RG, sg + ss, HZ)[0])
def pred_all(rows, tag, Pm):
    """per row: (gN, R [m], Ms, MHI) for the chain Pm."""
    k = (tag, Pm["H0"], Pm["ml"], Pm["hi"], Pm["he"], Pm["geom"])
    if k in PR_CACHE: return PR_CACHE[k]
    out = []
    for h in rows:
        gN, R, Mb = H.hud_pred(h, "N", "canonical", Pm)
        if Pm["geom"] == "disc": gN = gN_disc(h, Pm)
        dfac = 70.0 / Pm["H0"]
        out.append((gN, R, H.MLR * Pm["ml"] * h["Lr"] * dfac ** 2, Pm["hi"] * h["MHI"] * dfac ** 2))
    PR_CACHE[k] = out
    return out
def law_g(gN, law):
    if law == "N": return gN
    a0 = A0_MOND if law == "M" else A0[law]
    return float(H.gl(np.array([gN / a0]))[0]) * a0
def deltas(rows, tag, Pm, law):
    vc = vc_all(rows, tag, Pm); pr = pred_all(rows, tag, Pm)
    d, s = [], []
    for h, V, (gN, R, _, _) in zip(rows, vc, pr):
        if V is None: continue
        d.append(math.log10((V * 1e3) ** 2 / R / law_g(gN, law))); s.append(h["s"])
    return d, s
def med(rows, tag, Pm, law): return float(np.median(deltas(rows, tag, Pm, law)[0]))
def boot(rows, tag, Pm, law):
    d, s = deltas(rows, tag, Pm, law); return H.boot_median(d, s)

def corner(rows, tag, foot, LEV, ORDER, verbose=False):
    """frozen rule: one-at-a-time start, then coordinate ascent on the footing's median (at most 4 cycles)."""
    c0 = med(rows, tag, CEN, foot); single = {}
    start = dict(CEN)
    for k in ORDER:
        best_v, best_m = CEN[k], c0
        for v in LEV[k]:
            Pm = dict(CEN); Pm[k] = v; m = med(rows, tag, Pm, foot); single[(k, str(v))] = m
            if m > best_m + 1e-12: best_v, best_m = v, m
        start[k] = best_v
    cur = dict(start); cyc = 0
    for cyc in range(1, 5):
        changed = False
        for k in ORDER:
            vals = [(med(rows, tag, dict(cur, **{k: v}), foot), i, v) for i, v in enumerate(LEV[k])]
            mbest = max(x[0] for x in vals)
            vbest = next(x[2] for x in vals if x[0] == mbest)
            if mbest > med(rows, tag, cur, foot) + 1e-12 and vbest != cur[k]:
                cur[k] = vbest; changed = True
        if not changed: break
    gains = {k: max([single[(k, str(v))] for v in LEV[k]] + [c0]) - c0 for k in ORDER}
    return dict(Pm=cur, start=start, cycles=cyc, c0=c0, single=single, gains=gains)

def word_of(upper):
    return "REACHES THE LINE" if int(round(upper * 1000)) >= -100 else "STANDS"
def fmtb(b): return f"{b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] (n {b['n']})"
def picks(Pm, ORDER): return "; ".join(lab(k, Pm[k]) for k in ORDER if Pm[k] != CEN[k]) or "(all central)"

# ------------------------------------------------------------- FRIDA (HIW1's chain) and AGC 114905
FCEN = dict(H.CENTRAL)
F_LEV_J = dict(di=[-1.0, 0.0, 1.0], rt=[0.25, 0.5, RT_MEAS], sig=[4.0, 6.0, 8.0, 10.0], ml=[0.5, 1.0, 2.0], he=[1.33, 1.36])
F_LEV_JP = dict(F_LEV_J, di=[-2.0, -1.0, 0.0, 1.0], rt=[0.25, 0.5, RT_MEAS, 1.0], hi=[0.9, 1.0, 1.1])
F_ORDER_J = ["di", "rt", "sig", "ml", "he"]; F_ORDER_JP = ["di", "rt", "sig", "ml", "hi", "he"]
FC = {}
def frida_d(Pm, foot):
    k = (Pm["di"], Pm["rt"], Pm["sig"], Pm["ml"], Pm["hi"], Pm["he"], foot)
    if k not in FC:
        d, s = [], []
        for nm in H.FRN:
            V = H.frida_vc(nm, Pm); g, R = H.frida_pred(nm, "B", foot, Pm)
            d.append(math.log10((V * 1e3) ** 2 / R / g)); s.append(H.frida_s(nm))
        FC[k] = (d, s)
    return FC[k]
def frida_corner(foot, LEV, ORDER):
    m0 = float(np.median(frida_d(FCEN, foot)[0])); cur = dict(FCEN)
    for k in ORDER:
        vals = [(float(np.median(frida_d(dict(FCEN, **{k: v}), foot)[0])), v) for v in LEV[k]]
        mb = max(vals)[0]
        if mb > m0 + 1e-12: cur[k] = next(v for m, v in vals if m == mb)
    for _ in range(4):
        ch = False
        for k in ORDER:
            vals = [(float(np.median(frida_d(dict(cur, **{k: v}), foot)[0])), v) for v in LEV[k]]
            mb = max(vals)[0]; vb = next(v for m, v in vals if m == mb)
            if mb > float(np.median(frida_d(cur, foot)[0])) + 1e-12 and vb != cur[k]: cur[k] = vb; ch = True
        if not ch: break
    d, s = frida_d(cur, foot)
    return cur, H.boot_median(d, s)

def agc114905(foot, i=31.0, D=78.7, ml=1.0, he=1.33):
    Ms, Mg, R0 = 8.3e7, 1.22e9, 9.9
    V = 26.9 * math.sin(math.radians(31.0)) / math.sin(math.radians(i)); R = R0 * D / 78.7
    fm = (Ms * ml + Mg * he / 1.33) / (Ms + Mg)
    gN = (21.4e3) ** 2 / (R0 * KPC) * fm           # V_bar^2 ~ D and R ~ D: g_N independent of D
    gobs = (V * 1e3) ** 2 / (R * KPC)
    s = math.sqrt(((2 / math.log(10)) * 2.0 / 26.9) ** 2 + 0.10 ** 2)
    return math.log10(gobs / law_g(gN, foot)), s

# ------------------------------------------------------------- LCDM on a chain (LCU1's ingredients)
COMBOS = [(r, p) for r in ("R1", "R2", "R3", "R4") for p in ("NFW", "DC14")]   # LCU1 order (seeds 100 + i)
def lcdm_objs(rows, tag, Pm):
    vc = vc_all(rows, tag, Pm); pr = pred_all(rows, tag, Pm); objs = []
    dfac = 70.0 / Pm["H0"]
    for h, V, (gN, R, Ms, MHI) in zip(rows, vc, pr):
        if V is None: continue
        objs.append(dict(name=h["name"], R=np.array([R / KPC]), gbar=np.array([gN]), gobs=np.array([(V * 1e3) ** 2 / R]),
                         lMs=math.log10(Ms), lMHI=math.log10(MHI), lMb=math.log10(Ms + Pm["he"] * MHI), rh=h["rh"] * dfac, s=h["s"]))
    return objs
def lcdm_read(objs):
    res = {}
    for i, (rel, prof) in enumerate(COMBOS):
        r, dr, ref = LC["run_lcdm"](objs, rel, prof, {}, 100 + i)
        b = H.boot_median(r["D"], [o["s"] for o in objs])
        res[f"{rel}+{prof}"] = dict(median=r["median"], ci95=b["ci95"], p_low=r["p_low"], word=r["word"], rows=r["D"])
    return res

# =================================================================== MUTATE
if MUT:
    P("HCR1 MUTATE (nu = 1 through hiw1's own flag)")
    J = json.load(open(os.path.join(HERE, "hcr1.json")))
    ok = True
    for foot in FEET:
        Pm = J["corner_J"][foot]["Pm"]; Pm["inc"] = Pm["inc"] if isinstance(Pm["inc"], str) else tuple(Pm["inc"])
        dB, _ = deltas(HUD0, "data", Pm, foot); dN, _ = deltas(HUD0, "data", Pm, "N")
        d = max(abs(a - b) for a, b in zip(dB, dN)); ok &= d < 1e-12
        P(f"K2a [{foot}] J corner: max |Delta_B - Delta_N| = {d:.2e}  {'PASS' if d < 1e-12 else 'FAIL'}; median B {np.median(dB):+.4f}")
    HT = {r["name"]: r for r in csv.DictReader(open(os.path.join(C19, "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))) if r["set"] == "HUD"}
    dN, _ = deltas(HUD0, "data", CEN, "N")
    dd = max(abs(a - float(HT[h["name"]]["D_N_central"])) for a, h in zip(dN, HUD0))
    P(f"K2b all elements off = central (Newton under nu = 1): max |diff| vs hiw1_table D_N_central {dd:.1e}  {'PASS' if dd < 2e-3 else 'FAIL'}")
    ok &= dd < 2e-3
    bad = 0
    for foot in FEET:
        up = J["corner_J"][foot]["boot"]["ci95"][1]; rec = J["words"][foot]
        flipped = "STANDS" if rec == "REACHES THE LINE" else "REACHES THE LINE"
        cons = word_of(up) == flipped
        P(f"K2c [{foot}] recorded word flipped to {flipped}; consistency check with upper {up:+.4f}: {'PASS' if cons else 'FAIL (bites)'}")
        bad += (not cons)
    ok &= bad == 2
    P(f"MUTATE {'PASS: every mutation bites' if ok else 'FAIL'}")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if ok else 1)

# =================================================================== MAIN
P(f"HCR1  HUD rows {len(HUD0)}; FRIDA rows {len(H.FRN)}; INC options J {len(INC_J)} / J+ {len(INC_JP)}; pins OK")
P(f"betas: SB {BETAS['SB']:.3f}, SB own-colour {BETAS['SBown']:.3f}, r {BETAS['r']:.3f}, FRIDA {BETAS['FRIDA']:.3f}, 0")
P(f"RT,meas: Shi+2021 AGC 242019 tilted rings {SHI}: V_f {VF_SHI:.1f} km/s, R_t {RT_SHI:.2f} +- {ERT_SHI:.2f} kpc; "
  f"R50,HI {R50_242019} kpc -> R_t / R50 = {RT_SHI / R50_242019:.3f} -> J level {RT_MEAS:.3f}")
CHK = {}
yy = np.logspace(-4, 4, 2001)
k0a = float(np.max(np.abs(H.gl(yy) / yy - (0.5 + np.sqrt(0.25 + 1 / yy)))))
CHK["K0a"] = k0a < 1e-12
P(f"\nK0a law: max |gl(y)/y - (1/2 + sqrt(1/4 + 1/y))| = {k0a:.1e}  {'PASS' if CHK['K0a'] else 'FAIL'}")
HT = {r["name"]: r for r in csv.DictReader(open(os.path.join(C19, "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))) if r["set"] == "HUD"}
dC, _ = deltas(HUD0, "data", CEN, "canonical")
d0 = max(abs(a - float(HT[h["name"]]["D_B_can_central"])) for a, h in zip(dC, HUD0)); m0 = float(np.median(dC))
CHK["K0b"] = d0 < 2e-3 and abs(m0 + 0.647) < 0.002
P(f"K0b all-central chain vs hiw1_table: max |diff| {d0:.1e}, median {m0:+.4f} (HIW1 -0.647)  {'PASS' if CHK['K0b'] else 'FAIL'}")
HB = dict(H.CENTRAL); HB.update(inc="durbala", rt=1.0, sig=10.0, H0=74.0, hi=0.9, ml=0.5, di=-1.0)
tf, _ = H.target_frac()
hc = H.run_chain(HB, tf, laws=("B",), feet=("canonical",))[("B", "canonical")]
CHK["K0c"] = (abs(hc["H"]["median"] + 0.419) < 0.003 and abs(hc["H"]["ci95"][0] + 0.530) < 0.003 and abs(hc["H"]["ci95"][1] + 0.303) < 0.003
              and abs(hc["F"]["ci95"][1] + 0.038) < 0.003)
P(f"K0c HIW1 corner: HUD {fmtb(hc['H'])} (HIW1 -0.419 [-0.530, -0.303]); FRIDA {fmtb(hc['F'])} (upper -0.038)  {'PASS' if CHK['K0c'] else 'FAIL'}")
with contextlib.redirect_stdout(io.StringIO()):
    rc = I.run("T35", I.BETA_SB, laws=("B",), feet=("canonical",))[("B", "canonical")]["H"]
    rf = I.run("O20", 2.5 * I.k_ind, use_ba=False, laws=("B",), feet=("canonical",))[("B", "canonical")]["H"]
CHK["K0d"] = abs(rc["median"] + 0.573) < 0.003 and abs(rf["median"] + 0.453) < 0.003 and abs(rf["ci95"][0] + 0.560) < 0.003 and abs(rf["ci95"][1] + 0.335) < 0.003
P(f"K0d INC2: central {fmtb(rc)} (-0.573); favourable {fmtb(rf)} (-0.453 [-0.560, -0.335])  {'PASS' if CHK['K0d'] else 'FAIL'}")
du = [math.log10((h["W"] / (2 * 0.866) * 1e3) ** 2 / R / law_g(gN, "canonical")) for h, (gN, R, _, _) in zip(HUD0, pred_all(HUD0, "data", CEN))]
r_l, _, _ = LC["run_lcdm"](LC["HOBJ"], "R1", "NFW", {}, 100)
CHK["K0e"] = abs(np.median(du) + 0.698) < 0.002 and abs(r_l["median"] + 0.661) < 0.005
P(f"K0e UDP1 i 60: {np.median(du):+.4f} (-0.698); LCU1 R1+NFW on its HUD objects {r_l['median']:+.4f} (-0.661)  {'PASS' if CHK['K0e'] else 'FAIL'}")

RES = dict(lane="HCR1", date="2026-12-08", criteria_origin="6a8f40b3ae", rt_meas=dict(vf=VF_SHI, rt_kpc=RT_SHI, ert=ERT_SHI, ratio=RT_SHI / R50_242019, level=RT_MEAS),
           betas=BETAS, corner_J={}, corner_JP={}, words={}, singles={}, frida={}, agc114905={}, lcdm={}, efe={}, other_laws={})
def ser(Pm): return {k: (list(v) if isinstance(v, tuple) else v) for k, v in Pm.items()}

# ---------------- one-at-a-time (per-correction numbers)
for foot in FEET:
    P(f"\n== [{foot}] one element at a time from central (105 HUDs; median, 95 % interval) ==")
    P(f"  central: {fmtb(boot(HUD0, 'data', CEN, foot))}")
    RES["singles"][foot] = {}
    for k in ORDER_JP:
        LV = LEV_JP[k] if k in LEV_JP else LEV_J[k]
        for v in LV:
            if v == CEN[k]: continue
            Pm = dict(CEN); Pm[k] = v; b = boot(HUD0, "data", Pm, foot)
            inJ = (k in LEV_J and v in LEV_J[k])
            RES["singles"][foot][lab(k, v)] = dict(b, J=inJ)
            if k != "inc" or inJ or v[0] == "O20":
                P(f"  {'J ' if inJ else 'J+'} {lab(k, v):52s} {fmtb(b)}  -> {word_of(b['ci95'][1])}")

# ---------------- corners
for foot in FEET:
    P(f"\n== [{foot}] JOINT CORNERS (frozen rule) ==")
    for name, LEV, ORD, key in (("J (justified)", LEV_J, ORDER_J, "corner_J"), ("J+ (every red-team bracket end; information)", LEV_JP, ORDER_JP, "corner_JP")):
        c = corner(HUD0, "data", foot, LEV, ORD)
        b = boot(HUD0, "data", c["Pm"], foot)
        sum_g = sum(c["gains"].values()); jg = b["median"] - c["c0"]
        RES[key][foot] = dict(Pm=ser(c["Pm"]), boot=b, start=ser(c["start"]), cycles=c["cycles"], c0=c["c0"], gains=c["gains"], joint_gain=jg)
        P(f"  {name}: {picks(c['Pm'], ORD)}")
        P(f"     start (one-at-a-time picks): {picks(c['start'], ORD)}; ascent cycles {c['cycles']}")
        P(f"     form B {foot}: {fmtb(b)}  -> {word_of(b['ci95'][1])}")
        P(f"     gain over central: joint {jg:+.3f}; sum of best single gains {sum_g:+.3f} (" +
          ", ".join(f"{k} {g:+.3f}" for k, g in c["gains"].items()) + ")")
        P(f"     uniform extra shift the line needs beyond this corner: {LINE - b['ci95'][1]:+.3f} dex")
    RES["words"][foot] = word_of(RES["corner_J"][foot]["boot"]["ci95"][1])

# ---------------- other laws, EFE (information) on the J corner
for foot in FEET:
    Pm = RES["corner_J"][foot]["Pm"]; Pm = dict(Pm, inc=Pm["inc"] if isinstance(Pm["inc"], str) else tuple(Pm["inc"]))
    RES["corner_J"][foot]["Pm_t"] = Pm
PJ = RES["corner_J"]["canonical"]["Pm_t"]
P("\n== Information on the canonical J corner ==")
for law, nm in (("N", "Newton (baryons only)"), ("M", "MOND a0 1.2e-10")):
    b = boot(HUD0, "data", PJ, law); RES["other_laws"][nm] = b
    P(f"  {nm:22s} {fmtb(b)}")
nb = sum(1 for x in deltas(HUD0, "data", PJ, "N")[0] if x < 0)
P(f"  HUDs below baryons-only Newton at the J corner: {nb} of 105 (central chain: "
  f"{sum(1 for x in deltas(HUD0, 'data', CEN, 'N')[0] if x < 0)})")
for e in (0.01, 0.05):
    for foot in FEET:
        Pm = RES["corner_J"][foot]["Pm_t"]; vc = vc_all(HUD0, "data", Pm); pr = pred_all(HUD0, "data", Pm)
        eN = invert(e)
        d = [math.log10((V * 1e3) ** 2 / R / float(g_law(np.array([gN]), A0[foot], eN)[0])) for V, (gN, R, _, _) in zip(vc, pr) if V is not None]
        b = H.boot_median(d, [h["s"] for h, V in zip(HUD0, vc) if V is not None]); RES["efe"][f"{foot}_{e}"] = b
        P(f"  EFE (MIR1 1D average, g_ext {e} a0, actual-field e_N {eN:.4f}) [{foot}]: {fmtb(b)}")

# ---------------- LCDM on the same chains
P("\n== LCDM (LCU1's 8 combinations) on the same chains; median, form-B-style 95 % interval, LCU1 p_low word ==")
for tagc, Pm in (("central", CEN), ("J corner (canonical)", PJ), ("J corner (alt)", RES["corner_J"]["alt"]["Pm_t"])):
    rr = lcdm_read(lcdm_objs(HUD0, "data", Pm)); RES["lcdm"][tagc] = {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in rr.items()}
    if tagc == "J corner (canonical)": LCDM_ROWS = rr["R1+NFW"]["rows"]
    P(f"  {tagc}:")
    for k, v in rr.items():
        P(f"     {k:10s} {v['median']:+.3f} [{v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}]  p_low {v['p_low']:.3g} -> {v['word']}")

# ---------------- FRIDA and AGC 114905
P("\n== FRIDA (HIW1's chain, reported; not in the word) ==")
for foot in FEET:
    f0 = H.boot_median(*frida_d(FCEN, foot))
    cJ, bJ = frida_corner(foot, F_LEV_J, F_ORDER_J); cP, bP = frida_corner(foot, F_LEV_JP, F_ORDER_JP)
    RES["frida"][foot] = dict(central=f0, J=dict(Pm=cJ, boot=bJ), JP=dict(Pm=cP, boot=bP))
    pf = lambda c, O: "; ".join(f"{k} {c[k]}" for k in O if c[k] != FCEN[k]) or "(central)"
    P(f"  [{foot}] central {fmtb(f0)}; J corner ({pf(cJ, F_ORDER_J)}) {fmtb(bJ)} -> {word_of(bJ['ci95'][1])}; "
      f"J+ ({pf(cP, F_ORDER_JP)}) {fmtb(bP)} -> {word_of(bP['ci95'][1])}")
P("\n== AGC 114905 (UDP1 resolved row; reported separately) ==")
for foot in FEET:
    dc, s = agc114905(foot)
    best = max(((agc114905(foot, i, D, ml)[0], i, D, ml) for i in (29.0, 31.0, 33.0) for D in (77.2, 78.7, 80.2) for ml in (0.5, 1.0, 2.0)))
    RES["agc114905"][foot] = dict(central=dc, J=best[0], levels=dict(i=best[1], D=best[2], ml=best[3]), s=s)
    P(f"  [{foot}] central {dc:+.3f}; J corner (i {best[1]:.0f}, D {best[2]}, M/L x{best[3]}) {best[0]:+.3f} (s {s:.3f}; "
      f"Delta + 2 s = {best[0] + 2 * s:+.3f}) -> {'reaches' if best[0] >= LINE else 'below'} the -0.10 line")

# ---------------- K1 planted law
P("\n== K1 planted law (per footing; W50 such that the central chain gives Delta = 0) ==")
k1 = True
for foot in FEET:
    rows = []
    for h, (gN, R, _, _) in zip(HUD0, pred_all(HUD0, "data", CEN)):
        Vt = math.sqrt(law_g(gN, foot) * R) / 1e3
        x = R / KPC / H.hud_R50HI(h, CEN); Vf = Vt / (1 - math.exp(-x / CEN["rt"]))
        W = H.wmedian(*H.stat_wmodel(Vf, CEN["sig"], CEN["rt"], CEN["adc"], 0.35, 0.0))
        rows.append(dict(h, W=W))
    tag = "plant_" + foot
    mc = med(rows, tag, CEN, foot); c = corner(rows, tag, foot, LEV_J, ORDER_J); b = boot(rows, tag, c["Pm"], foot)
    ok = abs(mc) < 0.01 and word_of(b["ci95"][1]) == "REACHES THE LINE"; k1 &= ok
    P(f"  [{foot}] planted central median {mc:+.4f}; planted J corner {fmtb(b)} -> {word_of(b['ci95'][1])}  {'PASS' if ok else 'FAIL'}")
CHK["K1"] = k1

# ---------------- words
P("\n== CHECKS ==")
for k, v in CHK.items(): P(f"  {k}: {'PASS' if v else 'FAIL'}")
allok = all(CHK.values())
nJ = {foot: len(deltas(HUD0, "data", RES["corner_J"][foot]["Pm_t"], foot)[0]) for foot in FEET}
P("\n== WORDS (105 HUDs; J corner upper 95 % end against -0.10) ==")
for foot in FEET:
    b = RES["corner_J"][foot]["boot"]
    w = RES["words"][foot] if (allok and nJ[foot] >= 100) else "NOT EVALUABLE"
    RES["words"][foot] = w
    P(f"  WORD [{foot}]: {w}   (J corner {fmtb(b)}; J+ upper {RES['corner_JP'][foot]['boot']['ci95'][1]:+.3f} -> "
      f"{word_of(RES['corner_JP'][foot]['boot']['ci95'][1])})")
RES["checks"] = CHK
for foot in FEET: RES["corner_J"][foot].pop("Pm_t", None)
P(f"\nruntime {time.time() - T0:.0f} s")
json.dump(RES, open(os.path.join(HERE, "hcr1.json"), "w"), indent=1, default=lambda o: list(o) if isinstance(o, tuple) else float(o))
with open(os.path.join(HERE, "hcr1_table.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "W50", "Vc_central", "Vc_Jcan", "D_B_can_central", "D_B_can_J", "D_B_alt_J", "D_N_J", "D_LCDM_R1NFW_J"])
    vc0 = vc_all(HUD0, "data", CEN); vcJ = vc_all(HUD0, "data", PJ)
    dcJ = deltas(HUD0, "data", PJ, "canonical")[0]; PA = dict(RES["corner_J"]["alt"]["Pm"]); PA["inc"] = PA["inc"] if isinstance(PA["inc"], str) else tuple(PA["inc"])
    daJ = deltas(HUD0, "data", PA, "alt")[0]; dnJ = deltas(HUD0, "data", PJ, "N")[0]
    for k, h in enumerate(HUD0):
        w.writerow([h["name"], h["W"], f"{vc0[k]:.2f}", f"{vcJ[k]:.2f}", f"{dC[k]:.4f}", f"{dcJ[k]:.4f}", f"{daJ[k]:.4f}", f"{dnJ[k]:.4f}", f"{LCDM_ROWS[k]:.4f}"])
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
