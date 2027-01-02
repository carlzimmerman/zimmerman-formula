"""MZV1: metals against the missing pull. Rules, words, checks: FROZEN_CRITERIA.md.
Run: python3 -I mzv1.py [--X1 | --X2]. Reads mzv1_oxygen.csv (copied values, with references).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, re, csv, math
import numpy as np
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
X1 = "--X1" in sys.argv; X2 = "--X2" in sys.argv
Gk = 4.30091e-6
A0 = {"alt": 3490.5, "canonical": 3490.5 * 9.3603e-11 / 1.1312e-10}
def glaw(gN, a0):
    x = gN / a0; return (x + math.sqrt(x * x + 4 * x)) / 2 * a0
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def norm(s): return re.sub(r"[^a-z0-9]", "", s.lower())

# ---- oxygen (copied values) ----
OX = {}
for r in csv.DictReader(open(os.path.join(HERE, "mzv1_oxygen.csv"))):
    if r["oh"].strip():
        OX.setdefault(r["sample"], {})[norm(r["galaxy"])] = dict(oh=float(r["oh"]), direct=bool(re.search(r"\b(Te|direct)\b", r["method"], re.I)), method=r["method"])
def ox(name, order):
    for s in order:
        v = OX.get(s, {}).get(norm(name))
        if v: return v
    return None

# ---- samples ----
def load_S(ups=0.5):
    B = []
    for ln in open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")):
        if len(ln) < 96: continue
        t = ln.split()
        try:
            name = t[0]; inc = float(t[5]); L = float(t[7]) * 1e9; MHI = float(t[13]) * 1e9; RHI = float(t[14]); Vf = float(t[15]); Q = int(t[17])
        except (ValueError, IndexError):
            continue
        if Vf <= 0 or RHI <= 0 or Q == 3 or inc < 30: continue
        B.append(dict(name=name, s="S", Ms=ups * L, Mg=1.33 * MHI, R=RHI, V=Vf))
    return B
def load_M(ups=0.5):
    D = os.path.join(ROOT, "real_research/data/faint_rotators_mcquinn2022/")
    t1, t2, pat = {}, {}, r"^(AGC|DDO|NGC|Sext|UGC|F564|HoII|WLM)"
    for ln in open(D + "apjac9285t1_mrt.txt"):
        if re.match(pat, ln): t1[ln[:9].strip()] = (10**float(ln[46:50]) * ups / 0.5, 10**float(ln[73:77]))
    for ln in open(D + "apjac9285t2_mrt.txt"):
        if re.match(pat, ln): t2[ln[:9].strip()] = (float(ln[33:36]), float(ln[52:54]))
    return [dict(name=n, s="M", Ms=t1[n][0], Mg=1.33 * t1[n][1], R=t2[n][0], V=t2[n][1]) for n in t1]
def load_H():
    B = []
    for r in csv.DictReader(open(os.path.join(ROOT, "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv"))):
        try: B.append(dict(name=r["galaxy"], s="H", Ms=10**float(r["logMstar"]), Mg=1.33 * 10**float(r["logMHI"]), R=float(r["R_out_kpc"]), V=float(r["V_kms"])))
        except (ValueError, KeyError, TypeError): pass
    return B
ORDER = {"S": ["B", "A"], "M": ["A", "B"], "H": ["H"]}
def bodies(ups=0.5, use=("S", "M", "H"), direct=False, mbmax=1e10):
    B = []
    for b in (load_S(ups) if "S" in use else []) + (load_M(ups) if "M" in use else []) + (load_H() if "H" in use else []):
        Mb = b["Ms"] + b["Mg"]
        if Mb >= mbmax: continue
        o = ox(b["name"], ORDER[b["s"]])
        if o is None or (direct and not o["direct"]): continue
        b.update(Mb=Mb, oh=o["oh"], direct=o["direct"]); B.append(b)
    return B
def yeff(oh, fg): return math.log10(11.8 * 10**(oh - 12) / math.log(1 / fg))

def grade(B, foot, rng_seed=1):
    a0 = A0[foot]; m, y, slow = [], [], []
    rng = np.random.default_rng(rng_seed)
    for b in B:
        gN = Gk * b["Mb"] / b["R"]**2; mm = math.log10(b["V"] / math.sqrt(glaw(gN, a0) * b["R"]))
        m.append(mm); y.append(yeff(b["oh"], b["Mg"] / b["Mb"])); slow.append(10**mm < 0.80)
    m, y, slow = np.array(m), np.array(y), np.array(slow)
    if X1: y = m + rng.normal(0, 0.1, len(m))
    if X2: y = -m + rng.normal(0, 0.1, len(m))
    rho, p2 = spearmanr(m, y)
    p_pos = p2 / 2 if rho > 0 else 1 - p2 / 2; p_neg = p2 / 2 if rho < 0 else 1 - p2 / 2
    w1 = "FCR1'S SIDE" if p_pos < 0.05 else "FXS1'S SIDE" if p_neg < 0.05 else "NO SIDE"
    ns, nl = int(slow.sum()), int((~slow).sum())
    if ns < 5 or nl < 2:
        w2, gap, err = "CANNOT TELL", float("nan"), float("nan")
    else:
        gap = y[slow].mean() - y[~slow].mean()
        bs = rng.integers
        draws = [y[slow][rng.integers(0, ns, ns)].mean() - y[~slow][rng.integers(0, nl, nl)].mean() for _ in range(10000)]
        err = float(np.std(draws))
        w2 = "FCR1'S SIDE" if gap < -2 * err else "FXS1'S SIDE" if gap > 2 * err else "NO SIDE"
    return dict(n=len(B), rho=rho, p_pos=p_pos, p_neg=p_neg, w1=w1, ns=ns, nl=nl, gap=gap, err=err, w2=w2, m=m, y=y)

# ---- checks ----
checks = []
checks.append((f"K1 SPARC cut gives {len(load_S())} discs before the mass cut (121 expected)", len(load_S()) == 121))
yv = 0.0105
ok = all(abs(10**yeff(12 + math.log10(yv * math.log(1 / f) / 11.8), f) / yv - 1) < 1e-12 for f in [0.2, 0.5, 0.9, 0.99])
checks.append(("K2 closed box gives its yield back to 1e-12", ok))
P("MZV1" + (" [SABOTAGE X1: log y_eff := m + scatter]" if X1 else "") + (" [SABOTAGE X2: log y_eff := -m + scatter]" if X2 else ""))
for n, okk in checks: P(("PASS " if okk else "FAIL ") + n)
B0 = bodies()
P(f"bodies with oxygen: {len(B0)} (S {sum(b['s']=='S' for b in B0)}, M {sum(b['s']=='M' for b in B0)}, H {sum(b['s']=='H' for b in B0)}); direct {sum(b['direct'] for b in B0)}")
words = {}
for foot in ["alt", "canonical"]:
    g = grade(B0, foot)
    P(f"\n=== {foot} ===")
    P(f"T1: rho = {g['rho']:+.3f} (n {g['n']}), one-sided p: rho>0 {g['p_pos']:.4f}, rho<0 {g['p_neg']:.4f}  ->  {g['w1']}")
    P(f"T2: slow {g['ns']}, lit {g['nl']}; gap in log y_eff (slow - lit) {g['gap']:+.3f} +- {g['err']:.3f}  ->  {g['w2']}")
    # shown only: dZ at fixed M*
    lm = np.array([math.log10(b["Ms"]) for b in B0]); oh = np.array([b["oh"] for b in B0])
    A = np.vstack([lm, np.ones_like(lm)]).T; c = np.linalg.lstsq(A, oh, rcond=None)[0]; dZ = oh - A @ c
    slow = 10**g["m"] < 0.8
    # shown only (departure 1): the null from shuffled oxygen, since f_gas alone moves log y_eff
    rng = np.random.default_rng(7); ohs = np.array([b["oh"] for b in B0]); fgs = np.array([b["Mg"] / b["Mb"] for b in B0])
    null = []
    for _ in range(2000):
        sh = rng.permutation(ohs); null.append(spearmanr(g["m"], [yeff(o, f) for o, f in zip(sh, fgs)])[0])
    null = np.array(null)
    P(f"   shown only: rho from shuffled oxygen: median {np.median(null):+.3f}, middle 90% {np.percentile(null,5):+.3f} to {np.percentile(null,95):+.3f}; share of shuffles at or beyond rho on its side {np.mean(null >= g['rho']) if g['rho'] > np.median(null) else np.mean(null <= g['rho']):.3f}")
    P(f"   shown only: O/H on M* slope {c[0]:.3f}; dZ slow - lit {dZ[slow].mean() - dZ[~slow].mean():+.3f}; rho(m, dZ) {spearmanr(g['m'], dZ)[0]:+.3f}")
    P("   bodies: sample name  log M*  f_gas  12+logO/H  direct  V/V_law  log y_eff")
    for b, mm, yy in sorted(zip(B0, g["m"], g["y"]), key=lambda z: z[1]):
        P(f"   {b['s']} {b['name'][:12]:<12} {math.log10(b['Ms']):5.2f} {b['Mg']/b['Mb']:5.2f} {b['oh']:6.2f} {'Te' if b['direct'] else '  '} {10**mm:5.2f} {yy:+6.3f}")
    rows = [("direct only", dict(direct=True)), ("M/L 0.35", dict(ups=0.35)), ("M/L 0.65", dict(ups=0.65)),
            ("H left out", dict(use=("S", "M"))), ("M left out", dict(use=("S", "H"))), ("M_b < 1e9", dict(mbmax=1e9))]
    f1 = f2 = False
    for lab, kw in rows:
        r = grade(bodies(**kw), foot)
        f1 |= r["w1"] != g["w1"]; f2 |= r["w2"] != g["w2"]
        P(f"  row {lab:<12} n {r['n']:3d}  rho {r['rho']:+.3f}  T1 {r['w1']:<12} T2 {r['w2']:<12} (gap {r['gap']:+.3f} +- {r['err']:.3f}, slow {r['ns']})")
    words[foot] = (g["w1"] + (", FRAGILE" if f1 else ""), g["w2"] + (", FRAGILE" if f2 else ""))
    P(f"WORDS {foot}: T1 {words[foot][0]};  T2 {words[foot][1]}")
P("\nInformation only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "mzv1_X1.out" if X1 else "mzv1_X2.out" if X2 else "mzv1.out"), "w").write("\n".join(out) + "\n")
