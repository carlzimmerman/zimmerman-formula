#!/usr/bin/env python3
"""P4R1 -- is Pal 4's rejection of the unscreened law (L* = 0) robust?
Criteria: P4R1_CRITERIA.md (committed alone first, origin 4acbbddcdf).  PAL1's pal1.py is reused by exec of source
slices (never edited, never run whole); D10's solver comes in through pal1.py's own import; CFG332's MF-slope M/L
function by exec of its source slice.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 p4r1.py [--mutate]
--mutate: the "unscreened" column uses the L* = 25 pc table; the central word must change and the lane word must
read NOT ROBUST.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing."""
import os, sys, json, math, time, hashlib, resource
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PAL1DIR = os.path.join(REPO, "closure_2026_12_07", "PAL1_outer_halo_globulars")
PAL1PY = os.path.join(PAL1DIR, "pal1.py")
PINS = {"pal1.py": "933b13fb949522941bdda24d58eeb3e1df144fe3b2f253228e37a9ba1a481068",
        "pal1.json": "286f88f1b14902ea6d5c71a01d7dc3fdebeb613231f209571b686e8bc2191779",
        "RESULT.md": "ffb3d6b08e5dd665dd016eed597f9b7e67a156202ac2980a1757f1d1e46024d4"}
for fn, h in PINS.items():
    got = hashlib.sha256(open(os.path.join(PAL1DIR, fn), "rb").read()).hexdigest()
    if got != h: sys.exit(f"PIN MISMATCH {fn}: {got}")

MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
sys.argv = [a for a in sys.argv if a != "--mutate"]           # keep pal1's own MUT flag False
T0 = time.time()

# ------------------------------------------------------------------ exec pal1.py slices (read only)
SRC = open(PAL1PY).read()
def piece(a, b):
    i0 = SRC.index(a); i1 = SRC.index(b, i0); return SRC[i0:i1]
ns = {"__file__": PAL1PY, "__name__": "pal1_slice"}
A = SRC[:SRC.index("# ------------------------------------------------------------------ orbits in the law field (K4 first)")]
B = piece("# ------------------------------------------------------------------ binaries and likelihoods",
          "# ------------------------------------------------------------------ words")
exec(compile(A, PAL1PY, "exec"), ns)
ns["UPSG"] = np.geomspace(0.1, 8.0, 15)                      # pal1 defines it in the table section (not exec'd)
exec(compile(B, PAL1PY, "exec"), ns)
P = ns["P"]; OUT = ns["OUT"]; OUT.clear()
PAL1CHK = dict(ns["CHK"])
P("=" * 110); P("P4R1  Pal 4 robustness of the unscreened-law rejection" + ("   *** MUTATE: L* 25 in the unscreened column ***" if MUTATE else "")); P("=" * 110)
P("pal1.py slice checks (information): " + ", ".join(f"{k} {'PASS' if v['ok'] else 'FAIL'}" for k, v in PAL1CHK.items()))
CHK = {}
def check(cid, ok, val, thr, label):
    CHK[cid] = dict(ok=bool(ok), value=str(val), threshold=thr, label=label)
    P(f"{cid} {'PASS' if ok else 'FAIL'} {val} {thr} :: {label}")

np_ = np; G, Msun, kpc, PC = ns["G"], ns["Msun"], ns["kpc"], ns["PC"]
A0 = ns["A0"]; EBR = ns["EBR"]; GC = ns["GC"]; S = ns["S"]; GR = ns["GR"]; UPSG = ns["UPSG"]
jeans_t = ns["jeans_t"]; g_of = ns["g_of"]; DATA = ns["DATA"]; UMF = ns["UMF"]
PAL1J = json.load(open(os.path.join(PAL1DIR, "pal1.json")))
k0nu = float(PAL1CHK["K0"]["value"])

# ------------------------------------------------------------------ CFG332 MF-slope M/L (exec slice, K3)
CSRC = open(os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars.py")).read()
i0 = CSRC.index("MLO, MTO, MBRK = 0.1"); i1 = CSRC.index("c5 = ups_mf", i0)
ns2 = {"np": np, "math": math, "UPS_V": 1.6, "WID": 0.15}
exec(CSRC[i0:i1], ns2)
def ups_pr(alpha, dalpha, br):
    u0 = ns2["ups_mf"](alpha, br); up, um = ns2["ups_mf"](alpha + dalpha, br), ns2["ups_mf"](alpha - dalpha, br)
    return u0, math.hypot(0.15, abs(math.log10(up) - math.log10(um)) / 2)
g4 = GC["Pal 4"]
k3 = max(abs(ups_pr(g4["alpha"], g4["dalpha"], br)[j] - UMF[br]["Pal 4"][j]) for br in ("K", "S") for j in (0, 1))
check("K3", k3 < 1e-9, f"{k3:.1e}", "< 1e-9", "CFG332 route at Baumgardt's slope returns the stored P2/P3 Ups and width")
FRANK_ALPHA, FRANK_DA = -1.4, 0.25                         # dN/dm ~ m^-1.4 +- 0.25 (Frank 2012), CFG332 convention m^alpha
UPS4 = {"P4K": ups_pr(FRANK_ALPHA, FRANK_DA, "K"), "P4S": ups_pr(FRANK_ALPHA, FRANK_DA, "S")}
P(f"  Pal 4 priors: P0 {ns['prior_of']('P0', 'Pal 4')}, P1 (1.6, 0.15), P2(K) {UMF['K']['Pal 4']}, P3(S) {UMF['S']['Pal 4']}, "
  f"P4K {UPS4['P4K']}, P4S {UPS4['P4S']}")
_orig_prior = ns["prior_of"]
def prior_of2(pk_, n):
    if pk_ in UPS4: return UPS4[pk_]
    return _orig_prior(pk_, n)
ns["prior_of"] = prior_of2

# ------------------------------------------------------------------ sigma tables (pal1's construction, wider L* grid; cached)
LGRID = [0.0, 0.09, 1.0, 2.93, 5.0, 10.0, 15.0, 21.7, 25.0, 30.0, 50.0]
LINFO = [0.09, 2.93, 10.0, 21.7]
CACHE = os.path.join(HERE, "p4r1_tables.json")
TABS = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
def tkey(f, ek, n, s): return f"{f}|{ek}|{n}|{s}"
nsolve = 0; worst = 0.0
for f, a0 in A0.items():
    for ek in EBR[f]:
        for n in ("Pal 4", "NGC 2419"):
            for s in (1.0, 1.3):                            # D1: s 1.3 at every MW level (the corner may combine them)
                k = tkey(f, ek, n, s)
                if k in TABS: continue
                g = GC[n]; xe = g_of(f, ek, g["RGC"] * kpc) / a0
                am = s * g["rhl"] * PC; unit = math.sqrt(a0 * am) / 1e3; Rb = g["Rbin_pc"] / (s * g["rhl"]); bt = 1.0 / s
                tab = np.zeros((len(UPSG), len(LGRID) + 1))
                for iu_, ups in enumerate(UPSG):
                    y = G * ups * g["LV"] * Msun / (am * am * a0)
                    sv = S.Solver2D(GR, y, xe, 0.0); U, res, _ = sv.solve(); worst = max(worst, res); nsolve += 1
                    for j, Lst in enumerate(LGRID):
                        if Lst == 0.0: sv0 = sv
                        else:
                            sv0 = S.Solver2D(GR, y, xe, Lst * PC / am); _, res, _ = sv0.solve(U0=U); worst = max(worst, res); nsolve += 1
                        rf, gr = sv0.field_monopole(); tab[iu_, j] = jeans_t(rf, gr, [Rb], bt)[0][0]
                    tab[iu_, -1] = jeans_t(rf, S.plummer_gN(rf, y), [Rb], bt)[0][0]
                tab = np.sqrt(tab) * unit
                TABS[k] = {**{f"{L:g}": tab[:, j].tolist() for j, L in enumerate(LGRID)}, "N": tab[:, -1].tolist()}
                json.dump(TABS, open(CACHE, "w"))
                P(f"   table {k} done ({nsolve} solves this run, worst residual {worst:.1e}, {time.time() - T0:.0f} s)")
def T(f, ek, n, s, col): return np.array(TABS[tkey(f, ek, n, s)][col])
# table identity with pal1.json (part of K0)
tid = 0.0
for f in A0:
    for n in ("Pal 4", "NGC 2419"):
        tid = max(tid, float(np.max(abs(T(f, "E_mid", n, 1.0, "0") / np.array(PAL1J["sigma_tables"][f"{f}|E_mid|{n}|1.0|I0"]) - 1))))
        tid = max(tid, float(np.max(abs(T(f, "E_mid", n, 1.0, "25") / np.array(PAL1J["sigma_tables"][f"{f}|E_mid|{n}|1.0|RS"]) - 1))))
        tid = max(tid, float(np.max(abs(T(f, "E_mid", n, 1.0, "N") / np.array(PAL1J["sigma_tables"][f"{f}|E_mid|{n}|1.0|N"]) - 1))))

# ------------------------------------------------------------------ binary period models (DM91 = pal1's; R10 = Raghavan 2010)
_bv_dm91 = ns["binary_vlos"]
M1, RSUN, DAY, MPI = 0.8, 6.957e8, 86400.0, math.pi
def binary_vlos_r10(nn, rng):                              # pal1's binary_vlos with log P ~ N(5.03, 2.28) (Raghavan+2010)
    out = np.empty(nn); filled = 0
    while filled < nn:
        mm = min(4 * (nn - filled) + 100, 200000)
        Pd = 10 ** rng.normal(5.03, 2.28, mm); q = rng.uniform(0.1, 1.0, mm); ecc = np.sqrt(rng.uniform(0, 1, mm))
        Mt = M1 * (1 + q) * Msun; a = (G * Mt * (Pd * DAY) ** 2 / (4 * MPI ** 2)) ** (1 / 3)
        ok = (a * (1 - ecc) >= 3 * 10 * RSUN) & (a < 0.1 * PC)
        Pd, q, ecc, a = Pd[ok], q[ok], ecc[ok], a[ok]; k = len(Pd)
        inc = np.arccos(rng.uniform(-1, 1, k)); om = rng.uniform(0, 2 * MPI, k); Mn = rng.uniform(0, 2 * MPI, k)
        E = ns["kepler_E"](Mn, ecc); nuu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
        K = (2 * MPI * a / (Pd * DAY)) * (q / (1 + q)) * np.sin(inc) / np.sqrt(1 - ecc ** 2)
        vv = K * (np.cos(nuu + om) + ecc * np.cos(om)) / 1e3
        t = min(k, nn - filled); out[filled:filled + t] = vv[:t]; filled += t
    return out
CTX = {"DM91": dict(bv=_bv_dm91, DR=ns["DR"], LIKC=ns["LIKC"], ECAL=ns["ECAL"]),
       "R10": dict(bv=binary_vlos_r10, DR={}, LIKC={}, ECAL={})}
def use(bp):
    c = CTX[bp]; ns["binary_vlos"] = c["bv"]; ns["DR"] = c["DR"]; ns["LIKC"] = c["LIKC"]; ns["ECAL"] = c["ECAL"]
DATA[("Pal 4", "D-24")] = (1.15, 0.20, 24)                 # Frank 2012, Star 12 kept
chi2f, pvaluef = ns["chi2"], ns["pvalue"]
SEED = {"Pal 4": 1101, "Pal 14": 1102, "NGC 2419": 1103}

# ------------------------------------------------------------------ cells
EQ_OK = {f: PAL1J["equilibrium"][f"{f}|Pal 4"]["all"] for f in A0}
def word_int(eq_ok, d100, p1000):
    if not eq_ok: return "NOT EVALUABLE (TIDES)"
    if d100 >= 384: return "NEWTON PREFERRED"
    if d100 <= -384: return "FORM B PREFERRED"
    if p1000 >= 50: return "FORM B CONSISTENT"
    return "NOT EVALUABLE (NEITHER DESCRIBES THE DATA)"
CENTRAL = dict(ds="D-B", pk="P1", fb=0.3, ek="E_mid", s=1.0, h=0.0, bp="DM91")
FACTORS = {"pk": ["P0", "P1", "P2", "P3", "P4K", "P4S"], "fb": [0.3, 0.5], "bp": ["DM91", "R10"],
           "ek": ["E_lo", "E_mid", "E_hi"], "s": [1.0, 1.3], "ds": ["D-B", "D-P", "D-24"]}
STRESS = [("f_b 0", dict(fb=0.0)), ("h 0.2", dict(h=0.2))]
def label(c):
    d = [f"{k}={c[k]}" for k in CENTRAL if c[k] != CENTRAL[k]]; return "central" if not d else ",".join(d)
def ucol(L):                                                # the "unscreened" column, MUTATE swaps in L* 25
    if L == 0.0 and MUTATE: return "25"
    return f"{L:g}"
PN_CACHE = {}
def cell(f, L, c, n="Pal 4", need_p=True):
    use(c["bp"])
    sr = T(f, c["ek"], n, c["s"], ucol(L)); sn = T(f, c["ek"], n, c["s"], "N")
    cr = chi2f(sr, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n]); cn = chi2f(sn, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n])
    out = dict(chi2_R=cr, chi2_N=cn, Delta=cr - cn, d100=int(round((cr - cn) * 100)))
    if need_p:
        p, _ = pvaluef(sr, n, c["ds"], c["pk"], c["fb"], c["h"], SEED[n])
        out.update(p_R=p, p1000=int(round(p * 1000)), word=word_int(EQ_OK[f], out["d100"], int(round(p * 1000))))
        cc, _ = ns["prior_of"](c["pk"], n)
        out.update(sig_R=float(np.exp(np.interp(math.log(cc), np.log(UPSG), np.log(sr)))),
                   sig_N=float(np.exp(np.interp(math.log(cc), np.log(UPSG), np.log(sn)))), Ups=cc, obs=DATA[(n, c["ds"])][0])
    return out

# ------------------------------------------------------------------ K0: PAL1 reproduced
P("\n--- K0: PAL1's central cell reproduced ---")
k0 = []
REF0 = {"canonical": (15.09, 1.78), "alt": (17.08, 1.82)}
for f in A0:
    use("DM91")
    d0 = chi2f(T(f, "E_mid", "Pal 4", 1.0, "0"), "Pal 4", "D-B", "P1", 0.3, 0.0, 1101) - chi2f(T(f, "E_mid", "Pal 4", 1.0, "N"), "Pal 4", "D-B", "P1", 0.3, 0.0, 1101)
    d25 = chi2f(T(f, "E_mid", "Pal 4", 1.0, "25"), "Pal 4", "D-B", "P1", 0.3, 0.0, 1101) - chi2f(T(f, "E_mid", "Pal 4", 1.0, "N"), "Pal 4", "D-B", "P1", 0.3, 0.0, 1101)
    k0 += [abs(d0 - REF0[f][0]), abs(d25 - REF0[f][1])]
    P(f"   [{f}] L*=0 Delta {d0:+.3f} (PAL1 {REF0[f][0]:+.2f}); L*=25 Delta {d25:+.3f} (PAL1 {REF0[f][1]:+.2f})")
check("K0", max(k0) <= 0.05 and tid < 1e-6 and k0nu < 1e-12, f"max|diff| {max(k0):.3f}; tables {tid:.1e}; nu {k0nu:.1e}",
      "<= 0.05 / < 1e-6 / < 1e-12", "PAL1 central Deltas (L* 0, 25), its sigma tables and the law nu reproduced")

# ------------------------------------------------------------------ K1 / K2 plants
P("\n--- K1 (law plant) / K2 (Newton plant), central cell ---")
k1ok, k2ok = [], []
n0 = "Pal 4"
for f in A0:
    use("DM91")
    sr0, sn0 = T(f, "E_mid", n0, 1.0, "0"), T(f, "E_mid", n0, 1.0, "N")   # plants test the machinery: true L* = 0 in both runs
    for col, tab in (("law", sr0), ("Newton", sn0)):
        so, eso, N = DATA[(n0, "D-B")]
        si_ = float(np.exp(np.interp(math.log(1.6), np.log(UPSG), np.log(tab))))
        dpl = ns["DR"].setdefault((N, 4242), ns["Draws"](N, 8000, 4242))
        sp_ = float(np.median(dpl.sim(np.full(8000, si_), ns["ECAL"][(n0, "D-B", 0.0)], 0.3)))
        DATA[(n0, "PLANT")] = (sp_, eso * sp_ / so, N)
        cr = chi2f(sr0, n0, "PLANT", "P1", 0.3, 0.0, SEED[n0]); cn = chi2f(sn0, n0, "PLANT", "P1", 0.3, 0.0, SEED[n0])
        p, _ = pvaluef(sr0, n0, "PLANT", "P1", 0.3, 0.0, SEED[n0])
        P(f"   [{f}] plant at {col} sigma-hat {sp_:.3f}: Delta {cr - cn:+.2f}, p_R {p:.3f}")
        if col == "law": k1ok.append((cr - cn) < 3.84 and p >= 0.05)
        else: k2ok.append((cr - cn) >= 3.84)
        for kk in [k for k in ns["LIKC"] if k[1] == "PLANT"]: del ns["LIKC"][kk]
        for kk in [k for k in ns["ECAL"] if k[1] == "PLANT"]: del ns["ECAL"][kk]
        del DATA[(n0, "PLANT")]
check("K1", all(k1ok), f"{k1ok}", "Delta < 3.84 and p_R >= 0.05", "law planted at its own sigma-hat reads consistent")
check("K2", all(k2ok), f"{k2ok}", "Delta >= 3.84", "Newton planted at its own sigma-hat reads NEWTON PREFERRED vs the unscreened column")

# ------------------------------------------------------------------ grade L* = 0: one at a time, stress, corner
RES = {}
for f in A0:
    P(f"\n--- [{f}] Pal 4 at L* = 0{' (MUTATE: L* 25 column)' if MUTATE else ''}: justified cells one at a time ---")
    cells = {}
    cells["central"] = (dict(CENTRAL), True)
    for fac, levels in FACTORS.items():
        for lv in levels:
            c = dict(CENTRAL); c[fac] = lv
            if c != CENTRAL: cells[label(c)] = (c, True)
    for lab, kw in STRESS:
        c = dict(CENTRAL); c.update(kw); cells[label(c)] = (c, False)
    r = {}
    for lab, (c, just) in cells.items():
        x = cell(f, 0.0, c); x.update(cfg=c, justified=just); r[lab] = x
        P(f"   {'J' if just else 'S'} {lab:14s} Delta {x['Delta']:+7.2f}  p_R {x['p_R']:.3f}  sigma(Ups {x['Ups']:.2f}) law {x['sig_R']:.3f} N {x['sig_N']:.3f} obs {x['obs']:.2f}  -> {x['word']}")
    corner = dict(CENTRAL)
    for fac, levels in FACTORS.items():
        best = min(levels, key=lambda lv: r["central" if lv == CENTRAL[fac] else label({**CENTRAL, fac: lv})]["Delta"])
        corner[fac] = best
    x = cell(f, 0.0, corner); x.update(cfg=corner, justified=True); r["corner"] = x
    P(f"   J corner [{label(corner)}] Delta {x['Delta']:+7.2f}  p_R {x['p_R']:.3f}  sigma(Ups {x['Ups']:.2f}) law {x['sig_R']:.3f} N {x['sig_N']:.3f} obs {x['obs']:.2f} -> {x['word']}")
    bad = [lab for lab, x in r.items() if x["justified"] and x["word"] != "NEWTON PREFERRED"]
    RES[f] = dict(cells=r, corner_cfg=corner, not_newton=bad)

checks_ok = all(CHK[k]["ok"] for k in ("K0", "K1", "K2", "K3"))
WORD = {}
for f in A0:
    WORD[f] = "NOT EVALUABLE" if not checks_ok else ("ROBUST" if not RES[f]["not_newton"] else "NOT ROBUST")
    P(f"\nLANE WORD [{f}]: {WORD[f]}" + (f"  (justified cells not NEWTON PREFERRED: {RES[f]['not_newton']})" if RES[f]["not_newton"] else ""))

# ------------------------------------------------------------------ information: other L*
INFO = {}
if not MUTATE:
    P("\n--- information: the same tally at L* = 0.09 / 2.93 / 10 / 21.7 pc ---")
    for f in A0:
        for L in LINFO:
            rr = {}
            for lab, x0 in RES[f]["cells"].items():
                if not x0["justified"]: continue
                x = cell(f, L, x0["cfg"]); rr[lab] = dict(Delta=x["Delta"], p_R=x["p_R"], word=x["word"], d100=x["d100"], p1000=x["p1000"])
            bad = [lab for lab, x in rr.items() if x["word"] != "NEWTON PREFERRED"]
            INFO[f"{f}|{L:g}"] = dict(cells=rr, not_newton=bad)
            ds_ = [x["Delta"] for x in rr.values()]
            P(f"   [{f:9s}] L* {L:5.2f} pc: rejects in all justified cells: {'yes' if not bad else 'NO'}; Delta range {min(ds_):+.2f} .. {max(ds_):+.2f}; "
              f"central {rr['central']['Delta']:+.2f}, corner {rr['corner']['Delta']:+.2f}; not NEWTON PREFERRED: {len(bad)}/{len(rr)}")

# ------------------------------------------------------------------ information: Pal 4 + NGC 2419 floor per cell (D10's L95)
FLOOR = {}
LPOS = [L for L in LGRID if L > 0]
def L95(c):
    cmin = c.min(); d = c - cmin
    if d[0] <= 3.84: return 0.0
    inner = d[1:-1]; ok = np.where(inner <= 3.84)[0]
    if len(ok) == 0: return float("inf") if d[-1] <= 3.84 else float("nan")
    i = ok[0]
    if i == 0: return float(LPOS[0])
    x1, x2 = math.log(LPOS[i - 1]), math.log(LPOS[i]); y1, y2 = inner[i - 1] - 3.84, inner[i] - 3.84
    return float(math.exp(x1 + (x2 - x1) * y1 / (y1 - y2)))
def ngc_cfg(c):
    d = dict(c); d["ds"] = "D-B"
    d["pk"] = {"P2": "P2", "P3": "P3"}.get(c["pk"], "P1"); return d
if not MUTATE:
    P("\n--- information: L* floor from Pal 4 + NGC 2419 (D10 L95 rule; chi2 over L* grid + Newton) ---")
    for f in A0:
        for lab, x0 in RES[f]["cells"].items():
            c = x0["cfg"]; cg = ngc_cfg(c); curve = []
            for col in [f"{L:g}" for L in LGRID] + ["N"]:
                use(c["bp"])
                tot = chi2f(T(f, c["ek"], "Pal 4", c["s"], col), "Pal 4", c["ds"], c["pk"], c["fb"], c["h"], SEED["Pal 4"])
                tot += chi2f(T(f, cg["ek"], "NGC 2419", cg["s"], col), "NGC 2419", cg["ds"], cg["pk"], cg["fb"], cg["h"], SEED["NGC 2419"])
                curve.append(tot)
            curve = np.array(curve); fl = L95(curve)
            FLOOR[f"{f}|{lab}"] = dict(floor_pc=fl, dchi2=(curve - curve.min()).tolist(), justified=x0["justified"])
            P(f"   [{f:9s}] {'J' if x0['justified'] else 'S'} {lab:28s} floor {fl:7.2f} pc   (dchi2 AQUAL {curve[0] - curve.min():6.2f}, Newton {curve[-1] - curve.min():5.2f})")

# ------------------------------------------------------------------ MUTATE comparison
if MUTATE:
    ref = json.load(open(os.path.join(HERE, "p4r1.json")))
    flips = [f for f in A0 if ref["results"][f]["cells"]["central"]["word"] != RES[f]["cells"]["central"]["word"]]
    bites = len(flips) == len(A0) and all(WORD[f] == "NOT ROBUST" for f in A0)
    P(f"\nMUTATE: central word changed on {flips}; lane words {WORD} -> {'BITES' if bites else 'DOES NOT BITE'}")
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
check("K4", rss < 1.0, f"{rss:.3f} GB", "< 1 GB", "peak RSS")

# ------------------------------------------------------------------ Lean
def lean_text(mut):
    L = ["-- P4R1: Pal 4 at L* = 0, every cell word re-derived by decide from integer Delta x 100, p x 1000, equilibrium flag;",
         "-- the lane word ROBUST iff every justified cell is NEWTON PREFERRED.",
         "inductive W | tides | newton | formb | consistent | neither deriving DecidableEq, Repr",
         "def word (eq : Bool) (d : Int) (p : Int) : W :=",
         "  if !eq then W.tides else if d >= 384 then W.newton else if d <= -384 then W.formb else if p >= 50 then W.consistent else W.neither",
         "def robust (ws : List W) : Bool := ws.all (fun w => w == W.newton)"]
    WMAP = {"NOT EVALUABLE (TIDES)": "tides", "NEWTON PREFERRED": "newton", "FORM B PREFERRED": "formb",
            "FORM B CONSISTENT": "consistent", "NOT EVALUABLE (NEITHER DESCRIBES THE DATA)": "neither"}
    first = True
    for f in A0:
        js = []
        for lab, x in RES[f]["cells"].items():
            w = WMAP[x["word"]]
            if mut and first: w = "consistent" if w == "newton" else "newton"; first = False
            nm = f"{f}_{''.join(ch if ch.isalnum() else '_' for ch in lab)}"
            L.append(f"theorem {nm} : word {'true' if EQ_OK[f] else 'false'} ({x['d100']}) ({x['p1000']}) = W.{w} := by decide")
            if x["justified"]: js.append(f"word {'true' if EQ_OK[f] else 'false'} ({x['d100']}) ({x['p1000']})")
        L.append(f"theorem {f}_lane : robust [{', '.join(js)}] = {'true' if WORD[f] == 'ROBUST' else 'false'} := by decide")
    return "\n".join(L) + "\n"
if not MUTATE:
    open(os.path.join(HERE, "P4R1.lean"), "w").write(lean_text(False))
    open(os.path.join(HERE, "P4R1_MUTATE.lean"), "w").write(lean_text(True))

npass = sum(CHK[k]["ok"] for k in CHK); ntot = len(CHK)
R = dict(lane="P4R1", mutate=MUTATE, words=WORD, checks=CHK, pal1_slice_checks=PAL1CHK, priors={**{k: list(v) for k, v in UPS4.items()}},
         results=RES, info=INFO, floor=FLOOR, Lgrid=LGRID, Ups_grid=UPSG.tolist(), runtime_s=time.time() - T0)
P(f"\nP4R1 COMPLETE{TAG}: {npass}/{ntot} checks PASS. {time.time() - T0:.0f} s")
json.dump(R, open(os.path.join(HERE, f"p4r1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"p4r1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if npass == ntot else 1)
