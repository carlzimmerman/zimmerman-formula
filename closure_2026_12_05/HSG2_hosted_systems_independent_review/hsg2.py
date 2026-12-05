"""HSG2 (criteria FROZEN_CRITERIA.md, committed alone first): independent re-computation of HSG1's hosted-row claims.

Written without opening HSG1's script or outputs. Inputs, all read-only from the record:
  RGK1 layout grid          closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz  (R_3, variant c, z 0)
  RB2 per-system values     closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json
  X1 Newton rows            rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv
  XF1 moving numbers        closure_2026_11_08/XF1_moving_host_field/xf1.json
  MVS1 globular inputs      closure_2026_12_04/MVS1_moving_sources_at_p9/mvs1.py:146-148 (numbers copied below)
  SPARC curves and table    real_research/data/sparc_data/*_rotmod.dat, real_research/data/SPARC_Lelli2016c.mrt
  group membership          campaign_fresh_gravity/CFG393_group_catalogue_rar/cfg393_match_table.csv and data/kt2017_*.tsv
Run: nice -n 17 python3 -I -B hsg2.py [--twin T1h|T1d|T2]
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
SUF = f"_TWIN_{TWIN}" if TWIN else ""
OUT = open(os.path.join(HERE, f"hsg2{SUF}.out"), "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.write(s + "\n")

# ------------------------------------------------------------------ SI constants
G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.085677581e19; KMS = 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
VSTAR = {"canonical": 668.5, "alt": 807.9}          # FORM6 FORM_B_SIX_RULES.md:40
FOOTS = ("canonical", "alt")
W_BRACKET = (50.0, 300.0)                            # km/s, the bracket HSG1 froze (an assumption in the record)
if TWIN == "T2": W_BRACKET = (5.0, 5.0)              # planted wrong host speed
P(f"HSG2 run{(' TWIN ' + TWIN) if TWIN else ''}. POST HOC, information only. Adopts nothing.")

# ------------------------------------------------------------------ R_3 from RGK1's grid (my own interpolation)
NPZ = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
LMG = NPZ["LMG"]; ZG = NPZ["ZG"]; IV = list(NPZ["variants"]).index("c"); IZ = int(np.argmin(abs(ZG)))
R3TAB = {f: np.log10(NPZ["R3_kpc"][list(NPZ["foots"]).index(f), IV, :, IZ]) for f in FOOTS}
FIT = {f: np.polyfit(LMG, R3TAB[f], 1) for f in FOOTS}                       # my power-law fit, for extrapolation
def R3(f, lM):
    if LMG[0] <= lM <= LMG[-1]: return float(10 ** np.interp(lM, LMG, R3TAB[f]))
    return float(10 ** np.polyval(FIT[f], lM))                               # EXTRAPOLATED
for f in FOOTS:
    P(f"[{f}] my grid fit: log R_3/kpc = {FIT[f][1]:+.4f} + {FIT[f][0]:.4f} log M_b (max resid "
      f"{np.max(abs(np.polyval(FIT[f], LMG) - R3TAB[f])):.4f} dex); JDB1: -1.636 / -1.635 + 0.3356")
def Mb_law(f, Vkms): return (Vkms * KMS) ** 4 / (G * A0[f]) / MSUN           # deep-law baryons for a flat speed
def Vlaw(f, Mb): return (G * Mb * MSUN * A0[f]) ** 0.25 / KMS

# ------------------------------------------------------------------ known answers KA1, KA2
KA = {}
mw = {f: R3(f, 10.825) for f in FOOTS}
KA["KA1"] = all(abs(mw[f] / r - 1) <= 0.005 for f, r in (("canonical", 99.49), ("alt", 99.45)))
P(f"KA1 MW R_3 at log M_b 10.825: {mw['canonical']:.2f} / {mw['alt']:.2f} kpc (JDB1 99.49 / 99.45; line 0.5 %) -> {'PASS' if KA['KA1'] else 'FAIL'}")
hosts = {}
for f in FOOTS:
    hosts[f] = dict(MW_Vc200=(Mb_law(f, 200.0), R3(f, math.log10(Mb_law(f, 200.0)))),
                    M31=(Mb_law(f, 230.0), R3(f, math.log10(Mb_law(f, 230.0)))),
                    N1052=(1e11, R3(f, 11.0)), N1035=(0.5e10, R3(f, math.log10(0.5e10))))
ref = {"canonical": dict(MW_Vc200=123.9, M31=149.4, N1052=113.9), "alt": dict(MW_Vc200=116.2, M31=140.1, N1052=113.8)}
KA["KA2"] = all(abs(hosts[f][k][1] / v - 1) <= 0.01 for f in FOOTS for k, v in ref[f].items())
for f in FOOTS:
    P(f"KA2 [{f}] host M_b (SI, V^4/(G a0)) and R_3: MW at 200 km/s {hosts[f]['MW_Vc200'][0]:.4e} Msun -> {hosts[f]['MW_Vc200'][1]:.1f} kpc; "
      f"M31 at 230 {hosts[f]['M31'][0]:.4e} -> {hosts[f]['M31'][1]:.1f}; NGC 1052 1e11 -> {hosts[f]['N1052'][1]:.1f}; NGC 1035 5e9 -> {hosts[f]['N1035'][1]:.1f}")
P(f"KA2 (RGD1 123.9/116.2, 149.4/140.1, 113.9/113.8; line 1 %) -> {'PASS' if KA['KA2'] else 'FAIL'}")
P(f"   beside: MW at V_c(R0) 229.8 km/s (MWD1) would give M_b {Mb_law('canonical', 229.8):.3e} / {Mb_law('alt', 229.8):.3e} Msun, "
  f"R_3 {R3('canonical', math.log10(Mb_law('canonical', 229.8))):.1f} / {R3('alt', math.log10(Mb_law('alt', 229.8))):.1f} kpc (information)")

MWR3 = {f: {"R3_JDB1": mw[f], "R3_Vc200": hosts[f]["MW_Vc200"][1]} for f in FOOTS}
if TWIN == "T1h": MWR3 = {f: {k: v * 0.5 for k, v in MWR3[f].items()} for f in FOOTS}
if TWIN == "T1d": MWR3 = {f: {k: v * 2.0 for k, v in MWR3[f].items()} for f in FOOTS}

# ------------------------------------------------------------------ the record's class statistic (rb2.py:158-163, :470-473)
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals, float); sds = np.asarray(sds, float); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5]); return dict(median=float(q[1]), lo=float(q[0]), hi=float(q[2]))
def label(st): return "B CONSISTENT" if st["lo"] <= 0 <= st["hi"] else ("B FAILS HIGH" if st["lo"] > 0 else "B FAILS LOW")

RB2 = json.load(open(os.path.join(ROOT, "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json")))
XF1 = json.load(open(os.path.join(ROOT, "closure_2026_11_08/XF1_moving_host_field/xf1.json")))
X1 = {}
for r in csv.DictReader(open(os.path.join(ROOT, "rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))):
    X1[(r["footing"], r["name"])] = r
GRADED = ("MW classical", "MW ultra-faint", "bright M31")
VH = {"MW": 200.0, "M31": 230.0}

# KA3 / KA4
ka3 = []; ka4 = []
for f in FOOTS:
    per = RB2["footings"][f]["per_system"]
    for cls in GRADED:
        rows = [p for p in per if p["cls"] == cls]
        st = boot_median([p["Delta"]["prim"] for p in rows], [p["sd"]["prim"] for p in rows])
        rec = RB2["footings"][f]["classes"][cls]["stats"]["prim"]
        ka3.append(max(abs(st["median"] - rec["median"]), abs(st["lo"] - rec["ci95"][0]), abs(st["hi"] - rec["ci95"][1])))
        P(f"KA3 [{f}] {cls} (n {len(rows)}) present convention: {st['median']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] {label(st)} "
          f"(rb2.json {rec['median']:+.3f} [{rec['ci95'][0]:+.3f}, {rec['ci95'][1]:+.3f}])")
    eps = XF1["footings"][f]["C2"]["MW classical"]["eps_used"]
    for cls, refv in (("MW classical", {"canonical": 1.208, "alt": 1.203}[f]), ("bright M31", 1.555)):
        rr = [X1[k] for k in X1 if k[0] == f and X1[k]["cls"] == cls]
        st = boot_median([float(r["Delta[Newton]"]) - math.log10(1 + eps) for r in rr], [float(r["sdMC[Newton]"]) for r in rr])
        ka4.append(abs(st["median"] - refv)); P(f"KA4 [{f}] {cls} XF1 moving column {st['median']:+.3f} (record {refv:+.3f})")
KA["KA3"] = max(ka3) <= 0.002; KA["KA4"] = max(ka4) <= 0.002
P(f"KA3 max |d| {max(ka3):.4f} (line 0.002) -> {'PASS' if KA['KA3'] else 'FAIL'}; KA4 max |d| {max(ka4):.4f} (line 0.002) -> {'PASS' if KA['KA4'] else 'FAIL'}")
if not all(KA.values()):
    P("A KNOWN ANSWER FAILED: no word printed."); OUT.close(); sys.exit(1)

# ------------------------------------------------------------------ dwarfs: moving sets and class words
def dwarf_state(f, p, mwR3, test, w):
    x = X1[(f, p["name"])]; host = p["host"]; d = float(x["d_host_kpc"]); Mb = 10 ** float(x["logMstar"])
    r12 = p["r12_pc"] / 1e3
    hR3 = mwR3 if host == "MW" else hosts[f]["M31"][1]
    inside = d < hR3
    own3 = R3(f, math.log10(Mb))
    if test == "A": rJ = p["rJ_over_r12"]["prim"] * r12
    else:
        Vh = VH[host] * KMS; dm = d * KPC; rJ = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
    own = own3 < rJ
    RA = 2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC
    moving = inside and (not own) and r12 > RA
    return dict(inside=inside, own=own, own3=own3, rJ=rJ, RA=RA, r12=r12, d=d, moving=moving)

def class_word(f, cls, mwR3, test, w, unc="rb2"):
    per = [p for p in RB2["footings"][f]["per_system"] if p["cls"] == cls]
    vals = []; sds = []; nmov = 0; names = []
    for p in per:
        s = dwarf_state(f, p, mwR3, test, w) if p["host"] in VH else None
        if s and s["moving"]:
            x = X1[(f, p["name"])]; sd = float(x["sdMC[Newton]"])
            vals.append(float(x["Delta[Newton]"])); sds.append(sd if unc == "rb2" else math.hypot(sd, 0.15)); nmov += 1; names.append(p["name"])
        else:
            vals.append(p["Delta"]["prim"]); sds.append(p["sd"]["prim"])
    st = boot_median(vals, sds); st.update(n=len(per), nmov=nmov, moved=names, label=label(st)); return st, vals, sds

RES = {"KA": KA, "R3": {f: dict(MW=MWR3[f], hosts={k: v[1] for k, v in hosts[f].items()}) for f in FOOTS}, "dwarfs": {}, "row37": {}}
P("\n=== dwarfs: per-system states (MW classical shown in full) ===")
for f in FOOTS:
    for p in [q for q in RB2["footings"][f]["per_system"] if q["cls"] == "MW classical"]:
        a = dwarf_state(f, p, MWR3[f]["R3_JDB1"], "A", 50); b = dwarf_state(f, p, MWR3[f]["R3_JDB1"], "B", 50)
        P(f"  [{f}] {p['name']:12s} d {a['d']:6.1f} kpc in MW R_3 {MWR3[f]['R3_JDB1']:.1f}/{MWR3[f]['R3_Vc200']:.1f}: "
          f"{'in' if a['d'] < MWR3[f]['R3_JDB1'] else 'out'}/{'in' if a['d'] < MWR3[f]['R3_Vc200'] else 'out'}; own R_3 {a['own3']:.2f} kpc; "
          f"r_J A {a['rJ']:.2f} ({'own' if a['own'] else 'none'}), B {b['rJ']:.3f} ({'own' if b['own'] else 'none'}); r_1/2 {a['r12']:.3f}; "
          f"R_A at 50 {a['RA']:.4f} / at 300 {dwarf_state(f, p, MWR3[f]['R3_JDB1'], 'A', 300)['RA']:.5f} kpc; "
          f"Newton {float(X1[(f, p['name'])]['Delta[Newton]']):+.3f}, B prim {p['Delta']['prim']:+.3f}")

P("\n=== class words under the proposed convention, reading L (literal), per footing, MW R_3, Jacobi test, speed end ===")
for f in FOOTS:
    RES["dwarfs"][f] = {}
    for R3k in ("R3_JDB1", "R3_Vc200"):
        for test in ("A", "B"):
            for w in W_BRACKET:
                for unc in ("rb2", "hsg1frozen"):
                    for cls in GRADED:
                        st, _, _ = class_word(f, cls, MWR3[f][R3k], test, w, unc)
                        key = f"{cls}|{R3k}|{test}|{w:.0f}|{unc}"
                        RES["dwarfs"][f][key] = st
                        P(f"  [{f}] {cls:14s} {R3k} ({MWR3[f][R3k]:.1f}) test {test} w {w:.0f} unc {unc:10s}: moving {st['nmov']:2d}/{st['n']:2d} "
                          f"{st['median']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] {st['label']}  {','.join(st['moved']) if cls == 'MW classical' else ''}")

# ------------------------------------------------------------------ seed scan of the row-37 lower end
P("\n=== seed scan (200 seeds) of the MW classical class lower end, test B, w 50 ===")
RES["seedscan"] = {}
for f in FOOTS:
    for R3k in ("R3_JDB1", "R3_Vc200"):
        for unc in ("rb2", "hsg1frozen"):
            _, vals, sds = class_word(f, "MW classical", MWR3[f][R3k], "B", W_BRACKET[0], unc)
            los = np.array([boot_median(vals, sds, seed=s)["lo"] for s in range(200)])
            RES["seedscan"][f"{f}|{R3k}|{unc}"] = dict(min=float(los.min()), max=float(los.max()), mean=float(los.mean()), sd=float(los.std()),
                                                     frac_pos=float((los > 0).mean()))
            P(f"  [{f}] {R3k} unc {unc:10s}: lower end over seeds mean {los.mean():+.4f} sd {los.std():.4f} range [{los.min():+.4f}, {los.max():+.4f}]; "
              f"lower end > 0 (FAILS HIGH) in {100 * (los > 0).mean():.1f} % of seeds")

# ------------------------------------------------------------------ Coma UDGs: HSG1's reading (hot host untouched) and the falling-clock reading
P("\n=== Coma UDGs ===")
RES["coma"] = {}
for f in FOOTS:
    cm = RB2["footings"][f]["coma"]; recp = cm["post"]["prim"]["main"]["post"]
    reg = XF1["footings"][f]["C2"]["Coma_UDGs"]["regraded"]["main"]["post"]
    states = []
    for g in cm["per_galaxy"]:
        Mb = g["Ms"]; r12 = 4.0 / 3.0 * g["Re_kpc"]; own3 = R3(f, math.log10(Mb))
        rJA = g["rJ_over_r12"]["prim"] * r12
        Vh = 1400.0 * KMS; dm = g["d_mean"] * KPC; rJB = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
        RA = 2 * G * Mb * MSUN / (1000.0 * KMS) ** 2 / KPC
        states.append(dict(name=g["name"], own3=own3, rJA=rJA, rJB=rJB, ownA=own3 < rJA, ownB=own3 < rJB, RA=RA, r12=r12))
    nA = sum(1 for s in states if not s["ownA"]); nB = sum(1 for s in states if not s["ownB"])
    lab_moving = "B CONSISTENT" if reg["ci95"][0] <= 0 <= reg["ci95"][1] else ("B FAILS HIGH" if reg["ci95"][0] > 0 else "B FAILS LOW")
    RES["coma"][f] = dict(record=dict(median=recp["median"], ci95=recp["ci95"], label=cm["labels"]["prim"]),
                          moving_xf1=dict(median=reg["median"], ci95=reg["ci95"], label=lab_moving), n_no_own_A=nA, n_no_own_B=nB, states=states)
    P(f"  [{f}] record (static, RB2 main posterior) {recp['median']:+.3f} [{recp['ci95'][0]:+.3f}, {recp['ci95'][1]:+.3f}] {cm['labels']['prim']}")
    P(f"  [{f}] all nine moving (XF1 regraded, main posterior) {reg['median']:+.3f} [{reg['ci95'][0]:+.3f}, {reg['ci95'][1]:+.3f}] {lab_moving}")
    P(f"  [{f}] no own R_3: test A {nA}/9, test B {nB}/9 (V_h 1400 km/s stated); R_A at 1000 km/s {min(s['RA'] for s in states):.4f}-{max(s['RA'] for s in states):.4f} kpc vs r_1/2 "
      f"{min(s['r12'] for s in states):.2f}-{max(s['r12'] for s in states):.2f}; " + "; ".join(f"{s['name']} R3 {s['own3']:.1f} rJA {s['rJA']:.1f} rJB {s['rJB']:.2f}" for s in states))

# ------------------------------------------------------------------ row 36 objects
P("\n=== row 36 ===")
RES["row36"] = {}
for f in FOOTS:
    df = RB2["footings"][f]["df"]
    DFM = {"DF2": (2.0e8, 4 / 3 * 2.0), "DF4": (1.5e8, 4 / 3 * 1.6)}
    for nm in ("DF2", "DF4"):
        Mb, r12 = DFM[nm]; d = df[nm]["d_proj_kpc"]; EN = df[nm]["E_N"] / math.log(10); eN = df[nm]["e_N"] / math.log(10)
        RA50 = 2 * G * Mb * MSUN / (50 * KMS) ** 2 / KPC; RA300 = 2 * G * Mb * MSUN / (300 * KMS) ** 2 / KPC
        P(f"  [{f}] {nm}: d_proj {d:.1f} vs NGC 1052 R_3 {hosts[f]['N1052'][1]:.1f} ({'inside' if d < hosts[f]['N1052'][1] else 'outside'}); "
          f"own R_3 {R3(f, math.log10(Mb)):.1f} kpc vs r_J(A) {df[nm]['rJ_over_r12'] * r12:.1f}; Newton residual {EN:+.3f} +- {eN:.3f} dex "
          f"(LOW iff value + 2 s < 0: {'LOW' if EN + 2 * eN < 0 else 'not LOW'}); R_A {RA300:.3f}-{RA50:.3f} kpc vs r_1/2 {r12:.2f}")
        RES["row36"][f"{f}|{nm}"] = dict(d=d, R3host=hosts[f]["N1052"][1], EN_dex=EN, eN_dex=eN)
    x = X1[(f, "NGC 147")]; Mb = 10 ** float(x["logMstar"]); d = float(x["d_host_kpc"]); r12 = 4 / 3 * float(x["rh_pc"]) / 1e3
    s = math.hypot(float(x["sdMC[Newton]"]), 0.15)
    wcrit = math.sqrt(2 * G * Mb * MSUN / (r12 * KPC)) / KMS
    P(f"  [{f}] NGC 147: d {d:.1f} vs M31 R_3 {hosts[f]['M31'][1]:.1f}; Newton {float(x['Delta[Newton]']):+.3f} +- {s:.3f} (s = hypot(sdMC, 0.15)); "
      f"R_A = r_1/2 at w {wcrit:.1f} km/s; own R_3 {R3(f, math.log10(Mb)):.1f} kpc")
    x = X1[(f, "IC 1613")]; P(f"  [{f}] IC 1613: host '{x['host']}' (no host): stays at B, LOW per RB2")

# ------------------------------------------------------------------ outer globulars (MVS1 inputs, mvs1.py:146-148)
P("\n=== outer globulars ===")
GC = {"Pal 4": (1.838e4, 15.88, 104.05), "Pal 14": (1.156e4, 27.63, 68.55), "NGC 2419": (5.021e5, 19.76, 95.93)}
for f in FOOTS:
    for nm, (LV, rh, RGC) in GC.items():
        Mb = 1.67 * LV; RA = [2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC * 1e3 for w in (50, 300)]
        P(f"  [{f}] {nm}: R_GC {RGC} vs MW R_3 {MWR3[f]['R3_JDB1']:.2f} / {MWR3[f]['R3_Vc200']:.1f}: "
          f"{'in' if RGC < MWR3[f]['R3_JDB1'] else 'out'} / {'in' if RGC < MWR3[f]['R3_Vc200'] else 'out'}; R_A {RA[1]:.3f}-{RA[0]:.2f} pc vs r_h {rh} pc")

# ------------------------------------------------------------------ SPARC galaxies that are group members (CFG393's match table)
P("\n=== SPARC group members (G10a, scorecard row 1) ===")
def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        tok = [t.strip() for t in line.rstrip("\n").split("\t")]
        if hdr is None: hdr = tok; skip = 2; continue
        if skip: skip -= 1; continue
        rows.append(dict(zip(hdr, tok)))
    return rows
CD = os.path.join(ROOT, "campaign_fresh_gravity/CFG393_group_catalogue_rar")
kt3 = {r["PGC"].strip(): r for r in read_tsv(os.path.join(CD, "data/kt2017_table3.tsv"))}
kt2 = {r["PGC1"].strip(): r for r in read_tsv(os.path.join(CD, "data/kt2017_table2.tsv"))}
tab = {}
for line in open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")):
    tok = line.split()
    if len(tok) != 19: continue
    try: v = [float(t) for t in tok[1:18]]
    except ValueError: continue
    tab[tok[0]] = dict(zip(("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q"), v))
def rotmod(name):
    d = np.genfromtxt(os.path.join(ROOT, "real_research/data/sparc_data", f"{name}_rotmod.dat"), comments="#")
    return d[:, 0], d[:, 1], d[:, 3], d[:, 4], d[:, 5]
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def angsep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2); return math.acos(max(-1, min(1, c)))
mem = []
for r in csv.DictReader(open(os.path.join(CD, "cfg393_match_table.csv"))):
    if r["flag"] != "OK" or r["catalogue"] != "KT2017": continue
    if r["pgc"] == r["group_pgc1"]: continue
    mem.append(r)
P(f"  KT2017 matches that are not their group's brightest member: {len(mem)}")
RES["sparc"] = {}
for f in FOOTS:
    a0 = A0[f]; allres = []; satres = {}
    names = sorted(tab.keys())
    pts = {}
    for nm in names:
        try: R, Vo, Vg, Vd, Vb = rotmod(nm)
        except Exception: continue
        Rm = R * KPC; gobs = (Vo * KMS) ** 2 / Rm; gbar = (Vg * abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) * KMS ** 2 / Rm
        ok = (gbar > 0) & (gobs > 0) & (Rm > 0)
        pts[nm] = (R[ok], np.log10(gobs[ok]), np.log10(gbar[ok]), gbar[ok])
    rows = []
    for r in mem:
        nm = r["sparc_name"]; s3 = kt3.get(r["pgc"]); c3 = kt3.get(r["group_pgc1"]); g2 = kt2.get(r["group_pgc1"])
        if not (s3 and c3 and g2 and nm in tab and nm in pts): continue
        Dg = float(g2["Dist"]) if g2["Dist"] else tab[nm]["D"]
        dproj = Dg * 1e3 * angsep(float(s3["RAJ2000"]), float(s3["DEJ2000"]), float(c3["RAJ2000"]), float(c3["DEJ2000"]))
        sig = float(g2["sigmaV"]) if g2.get("sigmaV") else float("nan")
        Mh_a = 0.6 * 10 ** float(c3["logK"]) if c3.get("logK") else float("nan")          # central's K light, M/L 0.6 (ASSUMPTION)
        Mh_b = 10 ** float(g2["logMK"]) / 6.41 if g2.get("logMK") else float("nan")         # group luminosity mass / 6.41 (ASSUMPTION)
        Mb = (0.5 * tab[nm]["L36"] + 1.33 * tab[nm]["MHI"]) * 1e9
        Vf = tab[nm]["Vflat"] if tab[nm]["Vflat"] > 0 else float(np.max(rotmod(nm)[1]))
        own3 = R3(f, math.log10(Mb)); size = float(np.max(pts[nm][0]))
        for hk, Mh in (("a", Mh_a), ("b", Mh_b)):
            if not (Mh > 0): continue
            hR3 = R3(f, math.log10(Mh)); Vh = Vlaw(f, Mh); slow = Vh < VSTAR[f]
            rJA = dproj * Vf / (math.sqrt(2) * Vh)
            rJB = dproj * KPC * (G * Mb * MSUN / (2 * (Vh * KMS) ** 2 * dproj * KPC)) ** (1 / 3) / KPC
            for test, rJ in (("A", rJA), ("B", rJB)):
                own = own3 < rJ
                for wl, w in (("sig", math.sqrt(3) * sig), ("50", 50.0), ("300", 300.0)):
                    if TWIN == "T2": w = 5.0
                    if not (w > 0): continue
                    RA = 2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC
                    mv = slow and dproj < hR3 and (not own) and size > RA
                    rows.append(dict(name=nm, host=hk, test=test, wl=wl, w=w, dproj=dproj, hR3=hR3, own3=own3, rJ=rJ, RA=RA, size=size, moving=mv, sig=sig,
                                     logMh=math.log10(Mh), logMb=math.log10(Mb)))
    # grader: per point, the law against Newton beyond R_A for the moving members
    def rms_with(moving_RA):
        res_all = []; res_low = []
        for nm, (R, lgo, lgb, gb) in pts.items():
            pred = np.log10(gb * nu(gb / a0))
            if nm in moving_RA: pred = np.where(R > moving_RA[nm], lgb, pred)
            res = lgo - pred; res_all.append(res); res_low.append(res[lgb < -10.5])
        ra = np.concatenate(res_all); rl = np.concatenate(res_low)
        return float(np.sqrt(np.mean(ra ** 2))), float(np.sqrt(np.mean(rl ** 2))), len(ra), len(rl)
    base = rms_with({})
    P(f"  [{f}] my approximate grader, the law on all {len(pts)} galaxies (Upsilon 0.5 / 0.7): rms all points {base[0]:.4f} ({base[2]} pts), g_bar < 1e-10.5 {base[1]:.4f} ({base[3]} pts)")
    RES["sparc"][f] = dict(base=base, cells={})
    for hk in ("a", "b"):
        for test in ("A", "B"):
            for wl in ("sig", "50", "300"):
                sel = [x for x in rows if x["host"] == hk and x["test"] == test and x["wl"] == wl]
                mvd = {x["name"]: x["RA"] for x in sel if x["moving"]}
                rr = rms_with(mvd)
                med = {nm: float(np.median((pts[nm][1] - pts[nm][2])[pts[nm][0] > mvd[nm]])) if np.any(pts[nm][0] > mvd[nm]) else float("nan") for nm in mvd}
                word = "FAILS (rms rise > 0.010)" if (rr[0] - base[0] > 0.010) else "PASSES"
                pd1 = {"canonical": 0.0563, "alt": 0.0558}[f]                                             # D1: quadrature transfer
                rise_q = math.sqrt(pd1 ** 2 + max(0.0, rr[0] ** 2 - base[0] ** 2)) - pd1
                word_q = "FAILS (rms rise > 0.010)" if rise_q > 0.010 else "PASSES"
                RES["sparc"][f]["cells"][f"{hk}|{test}|{wl}"] = dict(n=len(sel), nmov=len(mvd), moved=sorted(mvd), rms=rr, rise=rr[0] - base[0], rise_low=rr[1] - base[1], word=word,
                                                                     rise_on_pd1_base=rise_q, word_on_pd1_base=word_q, newton_med=med)
                P(f"  [{f}] host M_b ({hk}) test {test} w {wl:>3s}: {len(mvd):2d}/{len(sel)} members move; rms {rr[0]:.4f} (+{rr[0] - base[0]:.4f}), "
                  f"low-g {rr[1]:.4f} (+{rr[1] - base[1]:.4f}) -> G10a line rms <= law + 0.010: {word}; on PD1's base (D1) +{rise_q:.4f}: {word_q}; moved: "
                  + ", ".join(f"{k} ({v:+.2f})" for k, v in sorted(med.items())))
    for x in [x for x in rows if x["host"] == "b" and x["test"] == "A" and x["wl"] == "sig"]:
        P(f"    [{f}] {x['name']:10s} logMb {x['logMb']:.2f} host logMb(b) {x['logMh']:.2f} sigV {x['sig']:.0f} d_proj {x['dproj']:6.1f} host R_3 {x['hR3']:6.1f} "
          f"own R_3 {x['own3']:5.1f} r_J(A) {x['rJ']:6.1f} r_J(B) {[y['rJ'] for y in rows if y['name'] == x['name'] and y['host'] == 'b' and y['test'] == 'B' and y['wl'] == 'sig'][0]:5.1f} "
          f"R_A(sig) {x['RA']:6.2f} size {x['size']:5.1f}")

json.dump(RES, open(os.path.join(HERE, f"hsg2{SUF}.json"), "w"), indent=1, default=str)
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
OUT.close()
