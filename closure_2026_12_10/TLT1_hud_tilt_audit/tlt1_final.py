"""TLT1 assembly (FROZEN_CRITERIA.md sections 1-5): calibrations from the mocks, the four methods per galaxy, Delta per
method by V-rescale of RHC1's frozen v1 rows, i_req and its morphological plausibility, LCDM like for like, K0, K1, K2,
MUTATE, words, the AGC 748816 arithmetic, the table and the Lean tally.  Reads tlt1_data.json, tlt1_mocks.jsonl,
tlt1_k2.json and RHC1 / RAW10 / Gault files.  No network.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, csv, copy, re, subprocess, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.argv = [sys.argv[0]]
import tlt1_methods as TM
fm = TM.fm
import rhc1_run as RR
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FT = ("canonical", "alt"); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
J = lambda f: json.load(open(f))
S = lambda x: math.sin(math.radians(x))
MED9 = ["AGC 114905", "AGC 122966", "AGC 219533", "AGC 229110", "AGC 238764", "AGC 248937", "AGC 248945", "AGC 334315", "AGC 749290"]
INFO2 = ["AGC 748738", "AGC 749251"]
GRID = np.arange(10.0, 71.0, 10.0)

# ------------------------------------------------------------------------------------------------ inputs
H1 = {r["name"]: r for r in J(os.path.join(TM.RHC1, "rhc1_huds.json"))["HUDS"]}
DATA = J(os.path.join(HERE, "tlt1_data.json")); DG = {d["name"]: d for d in DATA if d["src"] == "Gault+2021"}
DCD = [d for d in DATA if d["src"] != "Gault+2021"]
MOCKS = [json.loads(l) for l in open(os.path.join(HERE, "tlt1_mocks.jsonl")) if l.strip()]
R10 = {r["name"]: r for r in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv")))}
OPT = {n: (float(R10[n]["q"]), float(R10[n]["sq"])) for n in R10}
OPT["AGC 114905"] = (0.847, 0.148)                                         # RAW10 raw10.out line 48

def gault():
    tex = open(os.path.join(REPO, "closure_2026_12_07", "HRC1_hud_resolved_curves", "raw", "2101.01753", "VLAHUDs.tex"),
               encoding="utf-8", errors="replace").read().splitlines()
    st = [i for i, l in enumerate(tex) if "Morphological Parameters" in l][0]; out = {}
    for l in tex[st:st + 60]:
        m = re.match(r"\s*(\d{6})\S*\s*&\s*(\d+)\s*&\s*(\d+)\$\\pm\$(\d+)\s*&\s*(\d+)\$\\pm\$(\d+)\s*&\s*(?:(\d+)\$\\pm\$(\d+)|--)", l)
        if m:
            g = m.groups(); out["AGC " + g[0]] = dict(pa=float(g[1]), i01=float(g[2]), e01=float(g[3]), i04=float(g[4]), e04=float(g[5]),
                                                      iMP=float(g[6]) if g[6] else None, eMP=float(g[7]) if g[7] else None)
    return out
GA = gault()

# ------------------------------------------------------------------------------------------------ calibrations (section 3)
def calib(name):
    ms = [m for m in MOCKS if m["kind"] == "cal" and m["name"] == name]
    cb = {"n": len(ms)}
    ib = [[m["b"]["inc"] for m in ms if m["i_true"] == g and m["b"]["inc"] is not None] for g in GRID]
    qa = [[m["a"]["q_obs"] for m in ms if m["i_true"] == g and m["a"].get("q_obs") is not None] for g in GRID]
    cb["b_mean"] = np.array([np.mean(x) if x else np.nan for x in ib]); cb["b_sd"] = np.array([np.std(x, ddof=1) if len(x) > 1 else np.nan for x in ib])
    cb["a_mean"] = np.array([np.mean(x) if x else np.nan for x in qa]); cb["a_sd"] = np.array([np.std(x, ddof=1) if len(x) > 1 else np.nan for x in qa])
    cb["b_curve"] = np.maximum.accumulate(cb["b_mean"]); cb["a_curve"] = np.minimum.accumulate(cb["a_mean"])
    low = [m for m in ms if m["i_true"] <= 30]
    cb["bias_b_low"] = float(np.mean([m["b"]["inc"] - m["i_true"] for m in low]))
    cb["bias_a_low"] = float(np.mean([math.degrees(math.acos(min(m["a"]["q_obs"], 1))) - m["i_true"] for m in low]))
    cb["bias_b_all"] = [float(np.mean(x) - g) for x, g in zip(ib, GRID)]
    cb["n_b_floor_lowtrue"] = int(sum(1 for m in low if m["b"]["inc"] <= 10.5))
    return cb

def corr_b(cb, ib, eb):
    c = cb["b_curve"]; flag = ""
    if ib <= c[0]: i = 10.0; flag = "floor"
    elif ib >= c[-1]: i = 70.0; flag = "ceiling"
    else: i = float(np.interp(ib, c, GRID))
    sd = float(np.interp(i, GRID, cb["b_sd"]))
    return i, math.hypot(sd, eb if eb is not None and math.isfinite(eb) else 0.0), flag

def corr_a(cb, q, eq, q0=0.3, want_parts=False):
    c = cb["a_curve"]
    def inv(x):                                   # q -> thin-disc i_true (curve non-increasing in i)
        if x >= c[0]: return 10.0
        if x <= c[-1]: return 70.0
        return float(np.interp(-x, -c, GRID))
    it = inv(q); qcal = math.cos(math.radians(it))
    i = {z: TM.incl_from_q(qcal, z) for z in (0.2, 0.3, 0.4)}
    sdq = float(np.interp(it, GRID, cb["a_sd"])); et = math.hypot(eq, sdq)
    lo = TM.incl_from_q(math.cos(math.radians(inv(min(q + et, 1.0)))), q0); hi = TM.incl_from_q(math.cos(math.radians(inv(max(q - et, 0.0)))), q0)
    e_noq0 = max(0.5 * (hi - lo), 1.0); e = math.hypot(e_noq0, 0.5 * (i[0.4] - i[0.2]))
    flag = "floor" if q >= c[0] else ("ceiling" if q <= c[-1] else "")
    return (i[q0], e, flag, i, e_noq0) if want_parts else (i[q0], e, flag)

CAL = {n: calib(n) for n in MED9 + INFO2}
P("== mock calibration (35 law mocks per cube; recovered vs true tilt) ==")
for n, cb in CAL.items():
    P(f"  {n:11s} n {cb['n']}: (b) mean recovered i at true 10..70 = " + " ".join(f"{x:5.1f}" for x in cb["b_mean"]) +
      f"; sd " + " ".join(f"{x:4.1f}" for x in cb["b_sd"]) + f"; averaged bias i<=30: (b) {cb['bias_b_low']:+.1f}, (a,thin) {cb['bias_a_low']:+.1f} deg; "
      f"(b) at the 10-deg floor for {cb['n_b_floor_lowtrue']}/15 low-tilt mocks")
    P(f"  {'':11s} (a) mean q at true 10..70 = " + " ".join(f"{x:.3f}" for x in cb["a_mean"]) + "  (thin cos i = " +
      " ".join(f"{math.cos(math.radians(g)):.3f}" for g in GRID) + ")")

# ------------------------------------------------------------------------------------------------ methods per galaxy
def methods(n):
    d = DG[n]; cb = CAL[n]; r = H1[n]; out = {}
    ia, ea, fa, iq, ea0 = corr_a(cb, d["a"]["q_obs"], d["a"]["e_q"], want_parts=True)
    out["a"] = dict(i=ia, e=ea, flag=fa, by_q0=iq, e_noq0=ea0, q_obs=d["a"]["q_obs"], i_raw_q03=TM.incl_from_q(d["a"]["q_obs"], 0.3))
    ib, eb, fb = corr_b(cb, d["b"]["inc"], d["b"]["e_inc"])
    out["b"] = dict(i=ib, e=eb, flag=fb, i_raw=d["b"]["inc"], e_raw=d["b"]["e_inc"])
    if n in OPT:
        q, sq = OPT[n]; ic = TM.incl_from_q(q, 0.3)
        e1 = 0.5 * abs(TM.incl_from_q(max(q - sq, 0.0), 0.3) - TM.incl_from_q(min(q + sq, 1.0), 0.3))
        out["c"] = dict(i=ic, e=math.hypot(e1, 0.5 * (TM.incl_from_q(q, 0.4) - TM.incl_from_q(q, 0.2))), q=q, sq=sq)
    g = GA.get(n)
    if g: out["d"] = dict(i=g["i01"], e=g["e01"], i04=g["i04"], iMP=g["iMP"], eMP=g["eMP"])
    out["v1"] = dict(i=r["inc"], e=r["e_inc"])
    return out

def dmeth(r, i, f): return r["Delta"][f] + 2 * math.log10(S(r["inc"]) / S(i))
def ireq(r, f): return math.degrees(math.asin(min(S(r["inc"]) * 10 ** ((r["Delta"][f] + 0.10) / 2), 1.0)))

M = {n: methods(n) for n in MED9 + INFO2}
METH = ("a", "b", "c", "d")

# K0
k0 = {}
for f in FT:
    med = float(np.median([dmeth(H1[n], H1[n]["inc"], f) for n in MED9])); k0[f] = med
k0_i = max(abs(ireq(H1[n], f) - H1[n]["an"]["i10"][f]) for n in MED9 for f in FT)
K0 = abs(k0["canonical"] + 0.788) <= 0.005 and abs(k0["alt"] + 0.827) <= 0.005 and k0_i <= 0.2
P(f"\nK0: v1 medians recomputed {k0['canonical']:+.4f} / {k0['alt']:+.4f} (RHC1 -0.788 / -0.827); max |i_req - RHC1 i_10| {k0_i:.3f} deg -> {'PASS' if K0 else 'FAIL'}")

P("\n== per-galaxy inclinations (deg; (a) calibrated, q0 0.3 [0.2 / 0.4]; (b) calibrated [raw]; (c) optical q0 0.3; (d) Gault q0 0.1 [0.4; MP]) ==")
for n in MED9 + INFO2:
    m = M[n]; a, b = m["a"], m["b"]
    s = (f"  {n:11s} v1 {m['v1']['i']:5.1f} | a {a['i']:5.1f} +- {a['e']:4.1f} [{a['by_q0'][0.2]:.0f}/{a['by_q0'][0.4]:.0f}; q {a['q_obs']:.3f}; raw {a['i_raw_q03']:.1f}]{('(' + a['flag'] + ')') if a['flag'] else ''}"
         f" | b {b['i']:5.1f} +- {b['e']:4.1f} [raw {b['i_raw']:.1f}]{('(' + b['flag'] + ')') if b['flag'] else ''}")
    s += f" | c {m['c']['i']:5.1f} +- {m['c']['e']:4.1f}" if "c" in m else " | c   -  "
    s += f" | d {m['d']['i']:4.0f} +- {m['d']['e']:.0f} [{m['d']['i04']:.0f}; MP {m['d']['iMP'] if m['d']['iMP'] else '-'}]" if "d" in m else " | d -"
    if n in MED9: s += f" | i_req {ireq(H1[n], 'canonical'):4.1f} / {ireq(H1[n], 'alt'):4.1f}"
    else: s += " | (RHC1 quality FAIL: not in medians)"
    P(s)

# agreement
P("\n== agreement across methods ==")
AGR = {}
for n in MED9:
    m = M[n]; v = [(k, m[k]["i"], m[k]["e"]) for k in METH if k in m]
    x = np.array([t[1] for t in v]); w = 1 / np.array([max(t[2], 1.0) for t in v]) ** 2
    mu = float(np.sum(w * x) / w.sum()); chi = float(np.sum(w * (x - mu) ** 2)); dof = len(v) - 1
    AGR[n] = dict(spread=float(x.max() - x.min()), wmean=mu, chi2=chi, dof=dof)
    P(f"  {n:11s} spread {x.max() - x.min():5.1f} deg, weighted mean {mu:5.1f}, chi2 {chi:5.2f} / {dof} -> {'agree' if chi <= {1: 3.84, 2: 5.99, 3: 7.81}[dof] else 'DISAGREE (95 %)'}")
MORPH = {}
for k in ("b", "c", "d"):
    rows = [n for n in MED9 if k in M[n]]
    ok = [n for n in rows if abs(M[n][k]["i"] - M[n]["a"]["i"]) <= math.hypot(M[n][k]["e"], M[n]["a"]["e"])]
    MORPH[k] = dict(n=len(rows), agree=len(ok), passes=len(ok) >= 6)
    P(f"  method ({k}) agrees with morphology (a) within joint 1 sigma on {len(ok)} / {len(rows)} rows -> {'AGREES' if len(ok) >= 6 else 'does not agree'} (need >= 6)")
MORPH["a"] = dict(n=9, agree=9, passes=True)

# i_req
P("\n== law-required inclination ==")
IREQ = {}
for f in FT:
    within = []; plaus = []
    for n in MED9:
        ir = ireq(H1[n], f); m = M[n]
        hit = [k for k in METH if k in m and abs(m[k]["i"] - ir) <= m[k]["e"]]
        lo = m["a"]["by_q0"][0.2] - 2 * m["a"]["e_noq0"]; hi = m["a"]["by_q0"][0.4] + 2 * m["a"]["e_noq0"]
        pl = lo <= ir <= hi
        if hit: within.append((n, hit))
        if pl: plaus.append(n)
        IREQ.setdefault(n, {})[f] = dict(i_req=ir, methods_within_1sigma=hit, a_2sigma=[lo, hi], plausible=pl)
    P(f"  [{f}] galaxies with any method within its 1 sigma of i_req: {len(within)} / 9 " + str([f'{n} ({",".join(h)})' for n, h in within]))
    P(f"  [{f}] i_req morphologically PLAUSIBLE (inside (a)'s 2-sigma interval over q0 0.2-0.4): {len(plaus)} / 9 {plaus}; FORBIDDEN {9 - len(plaus)}")
for n in MED9:
    P(f"    {n:11s} i_req {IREQ[n]['canonical']['i_req']:5.1f} / {IREQ[n]['alt']['i_req']:5.1f}; (a) 2-sigma [{IREQ[n]['canonical']['a_2sigma'][0]:.1f}, {IREQ[n]['canonical']['a_2sigma'][1]:.1f}]")

# medians per method
P("\n== G10c median under each method (9 rows; (c) 8) ==")
MED = {}
for k in ("v1",) + METH:
    MED[k] = {}
    for f in FT:
        d = [dmeth(H1[n], M[n][k]["i"], f) for n in MED9 if k in M[n]]
        MED[k][f] = dict(n=len(d), median=float(np.median(d)), shift=float(np.median(d)) - k0[f], rows=d)
    P(f"  ({k:2s}) n {MED[k]['canonical']['n']}: median {MED[k]['canonical']['median']:+.3f} / {MED[k]['alt']['median']:+.3f}; shift vs RHC1 v1 "
      f"{MED[k]['canonical']['shift']:+.3f} / {MED[k]['alt']['shift']:+.3f}")
# information: (b) raw (uncorrected), (a) raw (uncalibrated), (d) q0 0.4, MP
for lab, get in (("b raw", lambda m: m["b"]["i_raw"]), ("a uncalibrated", lambda m: m["a"]["i_raw_q03"]),
                 ("d q0 0.4", lambda m: m["d"]["i04"] if "d" in m else None), ("d MP kinematic", lambda m: m["d"]["iMP"] if "d" in m else None)):
    for f in FT:
        d = [dmeth(H1[n], get(M[n]), f) for n in MED9 if get(M[n])]
        MED[f"info:{lab}:{f}"] = float(np.median(d))
    P(f"  (info: {lab}) n {len([n for n in MED9 if get(M[n])])}: median {MED[f'info:{lab}:canonical']:+.3f} / {MED[f'info:{lab}:alt']:+.3f}")

# LCDM like for like
P("\n== LCDM like for like (RHC1's lcdm(): LCU1 R1-R4 x NFW / DC14) ==")
LC = {}
def lcdm_for(k):
    rows = []
    for n in MED9:
        if k != "v1" and k not in M[n]: continue
        r = copy.deepcopy(H1[n]); i = M[n][k]["i"] if k != "v1" else r["inc"]
        r["an"]["go"] = (np.array(r["an"]["go"]) * (S(r["inc"]) / S(i)) ** 2).tolist(); rows.append(r)
    with contextlib.redirect_stdout(io.StringIO()): res = RR.lcdm(rows)
    return res
for k in ("v1",) + METH:
    LC[k] = lcdm_for(k)
    meds = [v["median"] for v in LC[k].values()]
    P(f"  ({k}) LCDM medians {min(meds):+.3f} to {max(meds):+.3f}; words " + ", ".join(sorted(set(v["word"] for v in LC[k].values()))))

# K1, M2
def run_set(kind):
    res = {k: [] for k in ("a", "b")}; nan = 0
    for m in [x for x in MOCKS if x["kind"] == kind]:
        v = m.get("v1", {})
        if v.get("inc") is None or v.get("Delta") is None or v["Delta"].get("canonical") is None:
            nan += 1
            for k in res: res[k].append(None)
            continue
        cb = CAL[m["name"]]
        ia = corr_a(cb, m["a"]["q_obs"], m["a"].get("e_q", 0.03))[0] if m["a"].get("q_obs") is not None else None
        ib = corr_b(cb, m["b"]["inc"], m["b"]["e_inc"])[0] if m["b"]["inc"] is not None else None
        for k, i in (("a", ia), ("b", ib)):
            if i is None: res[k].append(None); continue
            res[k].append(dict(i=i, i_true=m["i_true"], i_v1=v["inc"],
                               D={f: v["Delta"][f] + 2 * math.log10(S(v["inc"]) / S(i)) for f in FT},
                               O={f: v["Delta"][f] + 2 * math.log10(S(v["inc"]) / S(m["i_true"])) for f in FT}, v1D=v["Delta"]))
    return res, nan
K1 = {}; K1r, K1nan = run_set("k1")
P(f"\n== K1: {len([x for x in MOCKS if x['kind'] == 'k1'])} law mocks at i_true 12-28 (v1 NaN / failed: {K1nan}) ==")
for k in ("a", "b"):
    rr = [x for x in K1r[k] if x]; nfail = len(K1r[k]) - len(rr)
    dmo = float(np.mean([x["D"]["canonical"] - x["O"]["canonical"] for x in rr])); di = float(np.mean([x["i"] - x["i_true"] for x in rr]))
    md = {f: float(np.mean([x["D"][f] for x in rr])) for f in FT}; mv1 = float(np.mean([x["v1D"]["canonical"] for x in rr]))
    dv1 = float(np.mean([x["i_v1"] - x["i_true"] for x in rr]))
    ok = nfail == 0 and abs(dmo) <= 0.05 and abs(di) <= 5 and abs(md["canonical"]) <= 0.10
    K1[k] = dict(n=len(rr), n_fail=nfail, mean_D_minus_oracle=dmo, mean_di=di, mean_D=md, mean_D_v1=mv1, mean_di_v1=dv1, pass_=ok)
    P(f"  ({k}) n {len(rr)} (+{nfail} failed): mean(Delta - oracle) {dmo:+.3f} dex, mean(i - i_true) {di:+.1f} deg, mean Delta {md['canonical']:+.3f} / {md['alt']:+.3f} "
      f"[v1 as run: mean Delta {mv1:+.3f}, mean(i_v1 - i_true) {dv1:+.1f}] -> {'PASS' if ok else 'FAIL'}")
M2 = {}; M2r, M2nan = run_set("m2")
P(f"== MUTATE M2: 12 law-violating mocks (planted -0.60) (v1 NaN / failed: {M2nan}) ==")
for k in ("a", "b"):
    rr = [x for x in M2r[k] if x]; md = float(np.mean([x["D"]["canonical"] for x in rr])) if rr else float("nan")
    M2[k] = dict(n=len(rr), mean_D=md, mean_oracle=float(np.mean([x["O"]["canonical"] for x in rr])), pass_=bool(rr) and md <= -0.40)
    P(f"  ({k}) n {len(rr)}: mean Delta {md:+.3f} (oracle {M2[k]['mean_oracle']:+.3f}) -> {'PASS (deficit seen)' if M2[k]['pass_'] else 'FAIL (deficit hidden)'}")
# M1
P("== MUTATE M1: a0 x 10 ==")
M1 = {}
for k in ("v1",) + METH:
    M1[k] = {}
    for f in FT:
        d = []
        for n in MED9:
            if k != "v1" and k not in M[n]: continue
            r = H1[n]; sel = np.array(r["an"]["sel"], bool); gN = np.array(r["an"]["gN"])[sel]; go = np.array(r["an"]["go"])[sel]
            i = r["inc"] if k == "v1" else M[n][k]["i"]
            d.append(float(np.mean(np.log10(go * (S(r["inc"]) / S(i)) ** 2 / (gN * fm.nu_B(gN / (10 * fm.A0[f])))))))
        M1[k][f] = float(np.median(d)) - MED[k][f]["median"]
    P(f"  ({k}) median moves {M1[k]['canonical']:+.3f} / {M1[k]['alt']:+.3f} -> {'not void' if min(abs(v) for v in M1[k].values()) >= 0.2 else 'VOID'}")

# K2
P("\n== K2 (RHC1's SPARC control) ==")
K2r = J(os.path.join(HERE, "tlt1_k2.json"))
free = [x for r in K2r for x in r["v1_free"]["abs_lr"]]; fixed = [x for r in K2r for x in r["v1_iorio"]["abs_lr"]]
k2i = float(np.median(free)); k2ii = float(np.median(fixed))
k2_repro = abs(k2i - 0.059) <= 0.005
k2_tilt = k2ii <= 0.05 and all(r["v1_iorio"]["med_abs"] <= 0.10 for r in K2r)
for r in K2r:
    cb_i = r["a_i_q03"]
    P(f"  {r['name']:9s} Iorio i {r['i_iorio']:.1f} (SPARC {r['i_sparc']:.0f}): v1 free i {r['v1_free']['inc']:.1f} -> {r['v1_free']['med_abs']:.3f} (signed {r['v1_free']['med_signed']:+.3f}); "
      f"v1 at Iorio's i/PA -> {r['v1_iorio']['med_abs']:.3f} (signed {r['v1_iorio']['med_signed']:+.3f}); (a) i {cb_i:.1f} (err {cb_i - r['i_iorio']:+.1f}); "
      f"(b) i {r['b']['inc']:.1f} (err {r['b']['inc'] - r['i_iorio']:+.1f})")
P(f"  K2 (i) v1 free: pooled median {k2i:.3f} (RHC1 0.059) -> {'reproduced' if k2_repro else 'NOT reproduced'}; (ii) at Iorio's tilts: {k2ii:.3f}, worst "
  f"{max(r['v1_iorio']['med_abs'] for r in K2r):.3f} -> {'PASSES: tilt handling is what fails K2' if k2_tilt else 'still FAILS: tilt is not (or not alone) what fails K2'}")

# words
P("\n== WORDS (per footing) ==")
QUAL = {}
for k in ("a", "b"):
    QUAL[k] = K0 and K1[k]["pass_"] and M2[k]["pass_"] and MORPH[k]["passes"]
for k in ("c", "d"):
    QUAL[k] = K0 and MORPH[k]["passes"]
P("  qualified methods: " + ", ".join(f"({k}) {'yes' if v else 'no'}" for k, v in QUAL.items()))
WORDS = {}
for f in FT:
    if not K0 or not any(QUAL.values()): w = "NOT EVALUABLE"
    elif any(QUAL[k] and MED[k][f]["median"] >= -0.10 for k in ("a", "b")): w = "TILT EXPLAINS G10c"
    elif any(QUAL[k] and MED[k][f]["shift"] >= 0.10 for k in METH): w = "TILT EXPLAINS PART"
    else: w = "TILT DOES NOT"
    best = max(METH, key=lambda k: MED[k][f]["shift"])
    bestq = max([k for k in METH if QUAL[k]], key=lambda k: MED[k][f]["shift"]) if any(QUAL.values()) else None
    WORDS[f] = dict(word=w, best_any=best, best_any_shift=MED[best][f]["shift"], best_qualified=bestq,
                    best_qualified_shift=MED[bestq][f]["shift"] if bestq else None)
    P(f"  [{f}] {w}; largest lift by any method ({best}) {MED[best][f]['shift']:+.3f} dex; by a qualified method "
      + (f"({bestq}) {MED[bestq][f]['shift']:+.3f} dex" if bestq else "none"))
# unqualified lines (information)
for f in FT:
    wl = "EXPLAINS" if any(MED[k][f]["median"] >= -0.10 for k in METH) else ("PART" if any(MED[k][f]["shift"] >= 0.10 for k in METH) else "DOES NOT")
    P(f"  [{f}] lines with every method treated as qualified (information): {wl}")

# DeepSeek AGC 748816 pattern per galaxy
P("\n== DeepSeek's AGC 748816 pattern (HI tilt far below optical) per galaxy ==")
SHARE = {}
for n in MED9:
    if "c" not in M[n]: P(f"  {n:11s} no optical q on disk"); continue
    s = {}
    for k in ("a", "b", "d"):
        if k not in M[n]: continue
        do = dmeth(H1[n], M[n]["c"]["i"], "canonical"); dh = dmeth(H1[n], M[n][k]["i"], "canonical")
        s[k] = dict(share=(dh - do) / (0 - do), lower=M[n][k]["i"] < M[n]["c"]["i"], rep=((dh - do) / (0 - do) >= 0.5 and M[n][k]["i"] < M[n]["c"]["i"]))
    SHARE[n] = s
    P(f"  {n:11s} optical {M[n]['c']['i']:.1f}: " + "; ".join(f"({k}) i {M[n][k]['i']:.1f} share {v['share']:+.2f}{' REPRODUCED' if v['rep'] else ''}" for k, v in s.items()))
for k in ("a", "b", "d"):
    P(f"  ({k}) reproduces the pattern in {sum(1 for n in SHARE if k in SHARE[n] and SHARE[n][k]['rep'])} / {sum(1 for n in SHARE if k in SHARE[n])}")
q748 = float(R10["AGC 748816"]["q"]); i63 = TM.incl_from_q(q748, 0.3)
a748 = {f: float(R10["AGC 748816"]["Delta_can" if f == "canonical" else "Delta_alt"]) + 2 * math.log10(S(i63) / S(29.0)) for f in FT}
rep748 = abs(a748["canonical"] + 0.119) <= 0.005 and abs(a748["alt"] + 0.156) <= 0.005
P(f"  AGC 748816 (no cube; arithmetic): optical i {i63:.2f} -> RAW10 {float(R10['AGC 748816']['Delta_can']):+.3f} / {float(R10['AGC 748816']['Delta_alt']):+.3f}; "
  f"at 29 deg {a748['canonical']:+.3f} / {a748['alt']:+.3f} -> {'REPRODUCED' if rep748 else 'NOT reproduced'} (-0.119 / -0.156); share {(a748['canonical'] - float(R10['AGC 748816']['Delta_can'])) / -float(R10['AGC 748816']['Delta_can']):.2f}")
P("\n== AGC 114905 record C+D cubes (information) ==")
for d in DCD:
    P(f"  {d['src']}: (a) q_obs {d['a']['q_obs']:.3f} (raw i q0 0.3 {TM.incl_from_q(d['a']['q_obs'], 0.3):.1f}); (b) raw i {d['b']['inc']:.1f} +- {d['b']['e_inc']:.1f}")

# table
with open(os.path.join(HERE, "tlt1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "in_median", "i_v1", "i_a", "e_a", "i_a_q02", "i_a_q04", "flag_a", "i_b", "e_b", "i_b_raw", "flag_b", "i_c", "e_c", "i_d", "e_d", "i_d_q04", "i_MP",
                "i_req_can", "i_req_alt", "plausible_can", "Delta_v1_can", "Delta_a_can", "Delta_b_can", "Delta_c_can", "Delta_d_can",
                "Delta_v1_alt", "Delta_a_alt", "Delta_b_alt", "Delta_c_alt", "Delta_d_alt"])
    for n in MED9 + INFO2:
        m = M[n]; r = H1[n]; g = lambda k, x: (f"{m[k][x]:.1f}" if k in m and m[k].get(x) is not None else "")
        row = [n, n in MED9, f"{r['inc']:.1f}", g("a", "i"), g("a", "e"), f"{m['a']['by_q0'][0.2]:.1f}", f"{m['a']['by_q0'][0.4]:.1f}", m["a"]["flag"],
               g("b", "i"), g("b", "e"), g("b", "i_raw"), m["b"]["flag"], g("c", "i"), g("c", "e"), g("d", "i"), g("d", "e"), g("d", "i04"), g("d", "iMP"),
               f"{ireq(r, 'canonical'):.1f}", f"{ireq(r, 'alt'):.1f}", IREQ.get(n, {}).get("canonical", {}).get("plausible", "")]
        for f in FT:
            row += [f"{r['Delta'][f]:+.4f}"] + [f"{dmeth(r, m[k]['i'], f):+.4f}" if k in m else "" for k in METH]
        w.writerow(row)

def jz(x):
    if isinstance(x, dict): return {str(k): jz(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [jz(v) for v in x]
    if isinstance(x, np.ndarray): return jz(x.tolist())
    if isinstance(x, (np.floating, np.integer, np.bool_)): return x.item()
    return x
json.dump(jz(dict(K0=dict(pass_=K0, medians=k0, max_di=k0_i), CAL={n: {k: v for k, v in c.items()} for n, c in CAL.items()}, METHODS=M, AGREE=AGR, MORPH=MORPH,
                  IREQ=IREQ, MEDIANS=MED, LCDM=LC, K1=K1, M2=M2, M1=M1, K2=dict(free=k2i, iorio=k2ii, reproduced=k2_repro, tilt_fails_it=k2_tilt),
                  QUAL=QUAL, WORDS=WORDS, SHARE=SHARE, AGC748816=dict(i_opt=i63, delta29=a748, reproduced=rep748))),
          open(os.path.join(HERE, "tlt1_final.json"), "w"), indent=1)

# Lean tally
I = lambda x: int(round(1000 * x))
L = ["-- TLT1 tally (x 1000 dex; tilts in deg; decidable). Generated by tlt1_final.py. Adopts nothing.",
     "inductive Word | explains | part | doesNot | notEvaluable deriving DecidableEq, Repr",
     "-- qualified mock-controlled methods (a,b): medians and shifts; other qualified methods (c,d): shifts only",
     "def word (k0 : Bool) (anyQual : Bool) (mockQualMedianReaches : Bool) (qualShiftGe100 : Bool) : Word :=",
     "  if !k0 || !anyQual then Word.notEvaluable else if mockQualMedianReaches then Word.explains",
     "  else if qualShiftGe100 then Word.part else Word.doesNot",
     f"theorem K0_repro : ({abs(I(k0['canonical']) + 788)} <= 5 && {abs(I(k0['alt']) + 827)} <= 5) = {str(K0).lower()} := by decide"]
for k in ("a", "b"):
    L.append(f"theorem K1_{k} : ({K1[k]['n_fail']} == 0 && {abs(I(K1[k]['mean_D_minus_oracle']))} <= 50 && {abs(round(K1[k]['mean_di']))} <= 5 && {abs(I(K1[k]['mean_D']['canonical']))} <= 100) = {str(K1[k]['pass_']).lower()} := by decide")
    L.append(f"theorem M2_{k} : ({I(M2[k]['mean_D'])} <= -400) = {str(M2[k]['pass_']).lower()} := by decide")
for k in ("b", "c", "d"):
    L.append(f"theorem morph_{k} : ({MORPH[k]['agree']} >= 6) = {str(MORPH[k]['passes']).lower()} := by decide")
L.append(f"theorem K2_tilt_held : ({I(k2ii)} <= 50) = {str(k2ii <= 0.05).lower()} := by decide")
for f in FT:
    reach = any(QUAL[k] and MED[k][f]["median"] >= -0.10 for k in ("a", "b")); sh = any(QUAL[k] and MED[k][f]["shift"] >= 0.10 for k in METH)
    wd = {"TILT EXPLAINS G10c": "explains", "TILT EXPLAINS PART": "part", "TILT DOES NOT": "doesNot", "NOT EVALUABLE": "notEvaluable"}[WORDS[f]["word"]]
    L.append(f"theorem word_{f} : word {str(K0).lower()} {str(any(QUAL.values())).lower()} {str(reach).lower()} {str(sh).lower()} = Word.{wd} := by decide")
    for k in METH:
        L.append(f"theorem median_{k}_{f} : ({I(MED[k][f]['median'])} >= -100) = {str(MED[k][f]['median'] >= -0.10).lower()} := by decide")
open(os.path.join(HERE, "TLT1.lean"), "w").write("\n".join(L) + "\n")
p = subprocess.run(["lean", os.path.join(HERE, "TLT1.lean")], capture_output=True, text=True)
open(os.path.join(HERE, "TLT1_lean.out"), "w").write(f"exit {p.returncode}\n{p.stdout}{p.stderr}")
P(f"\nlean exit {p.returncode} {(p.stdout + p.stderr)[:300]}")
open(os.path.join(HERE, "tlt1_final.out"), "w").write("\n".join(OUT) + "\n")
