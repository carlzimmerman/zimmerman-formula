#!/usr/bin/env python3
"""CAG6: one axis for the cross-scale lensing / dynamical deficit. Criteria: FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt).
Reads on-disk products only (u10 ledger, ILC1 / HGE1 outputs, ESH1 results). kappa = 1/2 and X FITTED; cold dark energy,
never a particle; not theory closed. Run from this folder: python3 cag6.py  (writes cag6.out via tee, cag6_results.json)."""
import os, sys, re, json, math, hashlib
import numpy as np
from scipy import stats

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "hunt_2026"))
import u10_ledger as U  # read only
EV = os.path.join(ROOT, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence")
ESH = os.path.join(ROOT, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_results.json")
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19

checks = {}
def check(name, ok, msg):
    checks[name] = bool(ok); print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ---------------------------------------------------------------- frozen sha
h = hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
frozen = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
print(f"CAG6 criteria sha256 {h[:16]}... frozen {frozen[:16]}... ({'OK' if h == frozen else 'MISMATCH'})")
check("SHA", h == frozen, "criteria unchanged since freeze")

# ---------------------------------------------------------------- KA1: ILC1 amplitudes
ex = open(os.path.join(EV, "ilc1_extra.out")).read()
mE = float(re.search(r"host-free, early\s+30385 \| all 15 bins\s+\| law A ([\d.]+)", ex).group(1))
mL = float(re.search(r"host-free, late\s+10282 \| all 15 bins\s+\| law A ([\d.]+)", ex).group(1))
hg = open(os.path.join(EV, "hge1.out")).read()
k2 = re.search(r"K2 .*early ([\d.]+), late ([\d.]+)", hg)
alt_blk = hg.split("=== alt")[1]
aE = float(re.search(r"A_early\s+([\d.]+)", alt_blk).group(1)); aL = float(re.search(r"A_late\s+([\d.]+)", alt_blk).group(1))
check("KA1", abs(mE - 1.75) < 0.01 and abs(mL - 1.02) < 0.01 and abs(float(k2.group(1)) - mE) < 0.01
      and abs(float(k2.group(2)) - mL) < 0.01 and abs(aE - 1.60) < 0.01 and abs(aL - 0.93) < 0.01,
      f"ILC1 law A early {mE} late {mL} (HGE1 K2 {k2.group(1)} / {k2.group(2)}); alt {aE} / {aL}")
ILC = {"canonical": {"early": math.log10(mE), "late": math.log10(mL)},
       "alt": {"early": math.log10(aE), "late": math.log10(aL)}}
# LCDM per type (four SHMR variants printed; central = Mos+0.00/1)
lc = {}
for t, n in (("late", "10282"), ("early", "30385")):
    line = re.search(rf"host-free, {t}\s+{n} \| all 15 bins.*", ex).group(0)
    lc[t] = [(v, float(a)) for v, a in re.findall(r"(\w+[+-][\d.]+/\d) A ([\d.]+)", line)]

# ---------------------------------------------------------------- KA2: ESH1
e = json.load(open(ESH))["HZ_combined"]["formB"]["canonical|0.034|0.672"]["L"]
check("KA2", abs(e["v"] - 0.2392) < 1e-4 and abs(e["s"] - 0.0278) < 1e-4, f"ESH1 H-Z form B L_out {e['v']:+.4f} +- {e['s']:.4f}")

# ---------------------------------------------------------------- ledger + KA3, KA5
LED = {f: {r["name"]: r for r in U.ledger(f)} for f in ("canonical", "alt")}
c = LED["canonical"]
check("KA3", abs(c["xcop_0.5r500"]["B"] - 0.320) < 1e-3 and abs(c["erass1_groups"]["B"] - 0.420) < 1e-3
      and abs(c["atlas3d_chabrier"]["B"] - 0.094) < 1e-3, "u10 rows reproduce f22's printout")
check("KA5", abs(U.nu_s(0.5) - 1.97265) < 1e-5, f"nu_s(0.5) = {U.nu_s(0.5):.6f}")

# ---------------------------------------------------------------- the frozen table
ROWS = [  # id, class, members, f_hot (c, lo, hi), sigma_stat, env
    ("ilc1_late", "R", "ILC:late", (0.15, 0.05, 0.40), 0.085, "iso"),
    ("diskmass", "R", ["diskmass"], (0.00, 0.00, 0.02), 0.05, "iso"),
    ("mw_kz", "R", ["mw_kz"], (0.00, 0.00, 0.02), 0.05, "iso"),
    ("ilc1_early", "P", "ILC:early", (0.30, 0.10, 0.60), 0.015, "iso"),
    ("atlas3d", "P", ["atlas3d_chabrier"], (0.01, 0.00, 0.03), 0.05, "mixed"),
    ("pne", "P", ["pne_earlytypes"], (0.03, 0.01, 0.10), 0.05, "mixed"),
    ("sluggs_low", "P", ["sluggs_lowmass"], (0.02, 0.00, 0.06), 0.05, "mixed"),
    ("sluggs_massive", "P", ["sluggs_massive"], (0.15, 0.05, 0.30), 0.05, "mixed"),
    ("slacs", "P", ["slacs_lenses"], (0.01, 0.00, 0.03), 0.05, "mixed"),
    ("xray_ell", "P", ["xray_ellipticals"], (0.15, 0.05, 0.30), 0.05, "group"),
    ("pairs", "P", ["binary_pairs"], (0.20, 0.05, 0.50), 0.05, "iso"),
    ("kt_groups", "P", "KT", (0.60, 0.35, 0.85), 0.10, "group"),
    ("erass1_groups", "P", ["erass1_groups"], (0.75, 0.60, 0.85), 0.05, "group"),
    ("lovisari", "P", ["lovisari_r2500", "lovisari_r500"], (0.75, 0.60, 0.85), 0.05, "group"),
    ("xcop_core", "P", ["xcop_cores"], (0.60, 0.40, 0.80), 0.05, "cluster"),
    ("xcop_r500", "P", ["xcop_0.2r500", "xcop_0.5r500", "xcop_0.9r500"], (0.85, 0.80, 0.90), 0.05, "cluster"),
    ("erass1_cl", "P", ["erass1_clusters", "erass1_rich"], (0.83, 0.75, 0.90), 0.05, "cluster"),
    ("clash", "P", ["clash_lensing"], (0.70, 0.50, 0.85), 0.05, "cluster"),
    ("bullet", "P", ["bullet_bcg1", "bullet_bcg3"], (0.70, 0.50, 0.85), 0.05, "cluster"),
]
DWARFS = ["mw_ufd", "m31_satellites", "mw_classical_dsph", "coma_udgs", "lg_field_gaspoor", "lg_field_all",
          "ngc1052_df2", "ngc1052_df4", "tidal_dwarfs"]
MSTAR = {"early": 7.079e10, "late": 5.861e10}
A0 = U.A0

def build(foot, extra_dwarfs=False):
    L = LED[foot]; out = []
    for rid, cls, mem, fh, ss, env in ROWS:
        if isinstance(mem, str) and mem.startswith("ILC"):
            t = mem.split(":")[1]; D = ILC[foot][t]
            M = MSTAR[t]; y = G * M * MSUN / (200 * KPC) ** 2 / A0[foot]; r = 200.0
        elif mem == "KT":
            D = 0.196 if foot == "canonical" else 0.196 - 0.042
            M = 10 ** 11.4; y = G * M * MSUN / (300 * KPC) ** 2 / A0[foot]; r = 300.0
        else:
            D = float(np.mean([L[m]["B"] for m in mem]))
            M = 10 ** float(np.mean([math.log10(L[m]["M_enc_msun"]) for m in mem]))
            y = 10 ** float(np.mean([math.log10(L[m]["y"]) for m in mem]))
            r = float(np.mean([L[m]["r_kpc"] for m in mem]))
        out.append(dict(id=rid, cls=cls, D=D, sig=math.hypot(ss, 0.07), fh=fh, logM=math.log10(M), logy=math.log10(y),
                        r_kpc=r, env=env))
    if extra_dwarfs:
        for m in DWARFS:
            R = L[m]
            out.append(dict(id=m, cls="P" if R["support"] == "pressure" else "R", D=R["B"], sig=math.hypot(0.05, 0.07),
                            fh=(0.0, 0.0, 0.0), logM=math.log10(R["M_enc_msun"]), logy=math.log10(R["y"]),
                            r_kpc=R["r_kpc"], env="dwarf"))
    return out

def wls(D, s, X):
    W = 1 / s ** 2
    if X is None:
        return dict(chi2=float(np.sum(W * D ** 2)), k=0, beta=np.array([]), se=np.array([]))
    A = X * np.sqrt(W)[:, None]; b = D * np.sqrt(W)
    beta, *_ = np.linalg.lstsq(A, b, rcond=None)
    cov = np.linalg.pinv(A.T @ A)
    chi2 = float(np.sum((b - A @ beta) ** 2))
    return dict(chi2=chi2, k=X.shape[1], beta=beta, se=np.sqrt(np.diag(cov)))

def models(rows, fh_idx=0, D=None, P=None, fh=None, lm=None):
    D = np.array([r["D"] for r in rows]) if D is None else D
    s = np.array([r["sig"] for r in rows]); N = len(D); one = np.ones(N)
    P = np.array([1.0 if r["cls"] == "P" else 0.0 for r in rows]) if P is None else P
    fh = np.array([r["fh"][fh_idx] for r in rows]) if fh is None else fh
    lm = np.array([r["logM"] for r in rows]) if lm is None else lm
    ly = np.array([r["logy"] for r in rows])
    X = {"M0": None, "C": one[:, None], "H1": P[:, None], "H1b": np.c_[one, P], "H2": fh[:, None], "H2b": np.c_[one, fh],
         "H3m": np.c_[one, lm - 11], "H3y": np.c_[one, ly]}
    res = {}
    for k, x in X.items():
        f = wls(D, s, x); dof = N - f["k"]
        f["p"] = float(stats.chi2.sf(f["chi2"], dof)); f["bic"] = f["chi2"] + f["k"] * math.log(N); f["dof"] = dof
        res[k] = f
    return res

def grade(res):
    acc = {k: v for k, v in res.items() if v["p"] >= 0.05}
    best = min(acc, key=lambda k: acc[k]["bic"]) if acc else None
    bb = acc[best]["bic"] if best else None
    near = lambda k: k in acc and acc[k]["bic"] <= bb + 2
    w = {}
    h1 = [k for k in ("H1", "H1b") if near(k)]
    ok1 = False
    for k in h1:
        cc = res[k]["beta"][-1]
        if 0.12 <= cc <= 0.30 and (k == "H1" or abs(res[k]["beta"][0]) < 2 * res[k]["se"][0]): ok1 = True
    w["H1"] = ok1
    w["H2"] = any(near(k) and res[k]["beta"][-1] / res[k]["se"][-1] >= 3 for k in ("H2", "H2b"))
    w["H3"] = any(near(k) and abs(res[k]["beta"][-1] / res[k]["se"][-1]) >= 3 for k in ("H3m", "H3y"))
    return best, w

def show(res):
    for k, v in res.items():
        par = " ".join(f"{b:+.3f}+-{e:.3f}" for b, e in zip(v["beta"], v["se"]))
        print(f"    {k:4s} chi2 {v['chi2']:7.2f} / {v['dof']:2d}  p {v['p']:.3g}  BIC {v['bic']:7.2f}  {par}")

R = {"checks": checks, "footings": {}}
# ---------------------------------------------------------------- KA4 injection
rows0 = build("canonical")
Pv = np.array([1.0 if r["cls"] == "P" else 0.0 for r in rows0])
inj = models(rows0, D=0.20 * Pv)
b_inj, _ = grade(inj)
check("KA4", abs(inj["H1"]["beta"][0] - 0.2) < 1e-6 and inj["H1"]["p"] >= 0.05 and inj["H1"]["bic"] <= min(v["bic"] for v in inj.values()) + 1e-9,
      f"injected 0.20 P: H1 c = {inj['H1']['beta'][0]:.6f}, best {b_inj}")
allck = all(checks.values())

for foot in ("canonical", "alt"):
    rows = build(foot)
    print(f"\n=== {foot}: primary table (currency L, bare law on observed baryons)")
    print(f"  {'id':15s} cls     D    sig  f_hot(c,lo,hi)      logMb  logy   r_kpc  env")
    for r in rows:
        print(f"  {r['id']:15s} {r['cls']}  {r['D']:+.3f} {r['sig']:.3f}  {r['fh'][0]:.2f} ({r['fh'][1]:.2f},{r['fh'][2]:.2f})  "
              f"{r['logM']:6.2f} {r['logy']:+.2f} {r['r_kpc']:7.1f}  {r['env']}")
    FR = {}
    for i, lab in enumerate(("central", "lo", "hi")):
        res = models(rows, fh_idx=i); best, w = grade(res)
        print(f"  -- models, f_hot {lab}: best {best}")
        show(res)
        FR[lab] = dict(best=best, words=w, res={k: dict(chi2=v["chi2"], p=v["p"], bic=v["bic"], beta=list(v["beta"]), se=list(v["se"])) for k, v in res.items()})
    # within-P homogeneity
    Prow = [r for r in rows if r["cls"] == "P"]; Rrow = [r for r in rows if r["cls"] == "R"]
    cP = models(Prow)["C"]; cR = models(Rrow)["C"]
    print(f"  within-P constant: level {cP['beta'][0]:+.3f}+-{cP['se'][0]:.3f}, chi2 {cP['chi2']:.1f}/{cP['dof']}, p {cP['p']:.2g} -> {'HOMOGENEOUS' if cP['p']>=0.05 else 'NOT HOMOGENEOUS'}")
    print(f"  R rows constant: level {cR['beta'][0]:+.3f}+-{cR['se'][0]:.3f}, chi2 {cR['chi2']:.1f}/{cR['dof']}, p {cR['p']:.2g}")
    # words
    wc = FR["central"]["words"]
    h1 = wc["H1"] and cP["p"] >= 0.05
    h2n = sum(FR[l]["words"]["H2"] for l in FR)
    h2 = "SURVIVES" if h2n == 3 else ("FRAGILE" if h2n > 0 else "FAILS")
    h3 = wc["H3"]
    anyacc = FR["central"]["best"] is not None
    # MUTATE
    rng = np.random.default_rng(19)
    D = np.array([r["D"] for r in rows]); fhc = np.array([r["fh"][0] for r in rows]); lmv = np.array([r["logM"] for r in rows])
    base = models(rows)
    real = {"H1": base["C"]["chi2"] - base["H1b"]["chi2"], "H2": base["C"]["chi2"] - base["H2b"]["chi2"],
            "H3": base["C"]["chi2"] - base["H3m"]["chi2"]}
    sh = {"H1": [], "H2": [], "H3": []}
    for _ in range(10000):
        rp = rng.permutation(len(rows))
        m1 = models(rows, P=Pv[rp]); m2 = models(rows, fh=fhc[rp]); m3 = models(rows, lm=lmv[rp])
        sh["H1"].append(m1["C"]["chi2"] - m1["H1b"]["chi2"]); sh["H2"].append(m2["C"]["chi2"] - m2["H2b"]["chi2"])
        sh["H3"].append(m3["C"]["chi2"] - m3["H3m"]["chi2"])
    bites = {}
    for k in sh:
        a = np.array(sh[k]); p95, med = np.percentile(a, 95), np.median(a)
        bites[k] = bool(real[k] > p95 and med < real[k] / 2)
        print(f"  MUTATE {k}: real dchi2 {real[k]:.2f}, shuffles median {med:.2f}, 95th {p95:.2f}, frac >= real {np.mean(a >= real[k]):.4f} -> {'BITES' if bites[k] else 'DOES NOT BITE'}")
    word = {"H1": "SURVIVES" if h1 else "FAILS", "H2": h2, "H3": "SURVIVES" if h3 else "FAILS"}
    for k in word:
        if word[k] in ("SURVIVES", "FRAGILE") and not bites[k]: word[k] = "NO VERDICT (mutate does not bite)"
    if not allck: word = {k: "NO VERDICT (check failed)" for k in word}
    surv = [k for k in word if word[k] == "SURVIVES"]
    if not anyacc: overall = "H4 HETEROGENEOUS"
    elif len(surv) > 1: overall = "NOT SEPARATED (" + ", ".join(surv) + ")"
    elif len(surv) == 1: overall = surv[0] + " SURVIVES"
    else: overall = "NONE OF H1-H3 SURVIVES (best acceptable model: " + str(FR["central"]["best"]) + ")"
    print(f"  WORDS {foot}: H1 {word['H1']}; H2 {word['H2']}; H3 {word['H3']}; overall: {overall}")
    # secondary with dwarfs
    rd = build(foot, extra_dwarfs=True); resd = models(rd); bd, wd = grade(resd)
    print(f"  secondary (with {len(DWARFS)} dwarf rows, f_hot 0): best {bd}; acceptable: {[k for k,v in resd.items() if v['p']>=0.05]}")
    show(resd)
    R["footings"][foot] = dict(rows=rows, fits=FR, withinP=dict(level=cP["beta"][0], se=cP["se"][0], chi2=cP["chi2"], p=cP["p"]),
                               Rlevel=dict(level=cR["beta"][0], se=cR["se"][0]), mutate=dict(real=real, bites=bites),
                               words=word, overall=overall, secondary_best=bd)

# ---------------------------------------------------------------- T-LD
print("\n=== T-LD lensing vs dynamics (canonical)")
rows = {r["id"]: r for r in build("canonical")}
def pair(name, lens, dyn):
    lv = np.mean([x[0] for x in lens]); ls = math.sqrt(sum(x[1] ** 2 for x in lens)) / len(lens)
    dv = np.mean([x[0] for x in dyn]); ds = math.sqrt(sum(x[1] ** 2 for x in dyn)) / len(dyn)
    d = lv - dv; s = math.hypot(ls, ds); print(f"  {name}: lensing {lv:+.3f} - dynamics {dv:+.3f} = {d:+.3f} +- {s:.3f} (Z {d/s:+.2f})")
    return d, s
S = lambda k: (rows[k]["D"], rows[k]["sig"])
Lc = LED["canonical"]; SL = lambda m: (Lc[m]["B"], math.hypot(0.05, 0.07))
ld = {"a": pair("(a) inner early types: slacs - atlas3d", [S("slacs")], [S("atlas3d")]),
      "b": pair("(b) outer early types: ilc1_early - mean(sluggs_massive, xray_ell)", [S("ilc1_early")], [S("sluggs_massive"), S("xray_ell")]),
      "c": pair("(c) cluster inner: mean(clash, bullet) - mean(xcop_core, xcop_0.2r500)", [S("clash"), S("bullet")], [SL("xcop_cores"), SL("xcop_0.2r500")]),
      "d": pair("(d) currency R: ESH1 HSC form B - X-COP form B (sample caveat)", [(e["v"], e["s"])], [(0.013, 0.10)])}
nsplit = sum(1 for k in "abc" if ld[k][0] / ld[k][1] > 3)
tld = "LENSING EXCEEDS DYNAMICS" if nsplit >= 2 else "NO LENSING-DYNAMICS SPLIT"
print(f"  -> {tld} ({nsplit} of (a)-(c) > 3 sigma)")

# ---------------------------------------------------------------- T-MB
print("\n=== T-MB single missing-baryon component (canonical a0)")
from scipy.optimize import brentq
def mneed(D, y):
    f = lambda m: math.log10(U.nu_s(y * (1 + m)) * y * (1 + m)) - math.log10(U.nu_s(y) * y) - D
    return 0.0 if D <= 0 else brentq(f, 0, 1e4)
for r in rows.values():
    if r["D"] > 0: r["m"] = mneed(r["D"], 10 ** r["logy"])
    else: r["m"] = 0.0
hot_ids = ["kt_groups", "erass1_groups", "lovisari", "xcop_core", "xcop_r500", "erass1_cl", "clash", "bullet"]
for k in rows: print(f"  {k:15s} D {rows[k]['D']:+.3f}  y {10**rows[k]['logy']:.3g}  m = extra / observed baryons {rows[k]['m']:.2f}")
mE_, mL_ = rows["ilc1_early"]["m"], rows["ilc1_late"]["m"]; mH = float(np.median([rows[k]["m"] for k in hot_ids]))
need = {lab: mE_ * se + mH * sh_ + mL_ * 0.03 for lab, se, sh_ in (("central", 0.035, 0.05), ("lo", 0.025, 0.03), ("hi", 0.045, 0.08))}
def mbword(x): return "ALLOWED" if x <= 0.088 else "MARGINAL" if x <= 0.198 else "STRAINED" if x <= 0.308 else "EXCLUDED"
for lab, x in need.items(): print(f"  global share needed ({lab}): {x:.3f} of cosmic baryons -> {mbword(x)}")
par = mE_ / mL_ if mL_ > 0 else float("inf")
print(f"  parity: m_early {mE_:.2f} / m_late {mL_:.2f} = {par:.1f} (HGE1 eROSITA ceiling 2.62) -> {'PARITY OK' if par <= 2.62 else 'PARITY FAILS'}")
# ---------------------------------------------------------------- T-CAL and LCDM
print("\n=== T-CAL and LCDM (same rules)")
con = ILC["canonical"]["early"] - ILC["canonical"]["late"]
print(f"  law early-late contrast log(A_E/A_L) = {con:+.3f} (alt {ILC['alt']['early']-ILC['alt']['late']:+.3f})")
for (v1, a1), (v2, a2) in zip(lc["late"], lc["early"]):
    print(f"  LCDM {v1:10s}: D_late {math.log10(a1):+.3f}, D_early {math.log10(a2):+.3f}, contrast {math.log10(a2/a1):+.3f}")
ys = 10 ** rows["ilc1_early"]["logy"]
dsal = math.log10(U.nu_s(ys * 10 ** 0.25) * ys * 10 ** 0.25) - math.log10(U.nu_s(ys) * ys)
print(f"  Chabrier -> Salpeter (+0.25 dex M*) raises the early-type law prediction by {dsal:.3f} dex of {rows['ilc1_early']['D']:.3f}")
lcdm_rows = {"late (Mos+0.00/1)": math.log10(lc["late"][0][1]), "early (Mos+0.00/1)": math.log10(lc["early"][0][1]),
             "eRASS1xHSC LCDM-gas f_gas 0.131 (CAG1)": 0.2370, "eRASS1xHSC LCDM-HSE x0.8 (CAG1)": 0.0543,
             "ACTxHSC hydrostatic B=1 (OCS1)": 0.072, "eRASS1xHSC LCDM-cat (WL-calibrated, circular)": -0.0185}
for k, v in lcdm_rows.items(): print(f"  LCDM D {k:48s} {v:+.3f}")
lR = "LCDM R ~ 0" if abs(lcdm_rows["late (Mos+0.00/1)"]) < 0.1 else "LCDM R NOT ~ 0 (late types over-predicted)"
lP = "LCDM P deficit" if (lcdm_rows["early (Mos+0.00/1)"] > 0.1 or lcdm_rows["eRASS1xHSC LCDM-gas f_gas 0.131 (CAG1)"] > 0.1) else "no LCDM P deficit"
print(f"  LCDM words: {lR}; {lP} (from the gas-anchored cluster row)")
R.update(T_LD=dict(word=tld, pairs={k: list(v) for k, v in ld.items()}), T_MB=dict(need=need, words={k: mbword(v) for k, v in need.items()},
         m_early=mE_, m_late=mL_, m_hot_median=mH, parity=par), T_CAL=dict(contrast_law=con, salpeter_shift=dsal),
         LCDM=dict(rows=lcdm_rows, words=[lR, lP]))
print("\nchecks:", {k: ("PASS" if v else "FAIL") for k, v in checks.items()})
json.dump(R, open(os.path.join(HERE, "cag6_results.json"), "w"), indent=1, default=float)
