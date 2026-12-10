#!/usr/bin/env python3
"""WEB1 grade (FROZEN_CRITERIA.md section 5; DEPARTURES.md D1-D5). Reads parts/ (web1_run.py), adds the nonlinear
difference to the record's own CENTRAL vectors and grades them with the record's own grader.
  nice -n 15 python3 -I -B web1_grade.py      -> web1_grade.out / web1_grade.json
Reading 1 (GRADED): rule 6 at P9 (FBR1 A2, R6cX), the law of the total inside R_set, charge added (A) / conserved (C).
Reading 2 (INFORMATION): the law to every radius (KRR1 form A). G13a: identity + K2.
Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word."""
import glob, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE)
import web1_core as C
import web1_harness
PARTS = os.path.join(HERE, "parts"); T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def J(n): return json.load(open(os.path.join(PARTS, n + ".json")))
H = web1_harness.load(); NS = H["NS"]; E = H["E"]; node = H["node"]
RR = NS["RR"]; NR = len(RR); GROUPS = NS["GROUPS"]; FOOTS = ("canonical", "alt")
EN = {"canonical": 0.000160, "alt": 0.000110}; LINE = 0.02
# rule 6's layout for model B (ISO1 / fbr1_g11a_audit.py verbatim)
M3_orig = NS["M3_formB"]
def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"): return M3_orig(f, Mb, z, k, sup, mult, t1)
    p = node(f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f])
    return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
NS["M3_formB"] = M3_rule6
def record_vec(reading, f):
    NS["_cache"].clear()
    comp = NS["components"]("B", f, 3, "central", "R6cX", 1.0) if reading == 1 else NS["components"]("A", f, 2, "central", "S1", 1.0)
    return NS["assemble"](comp, a="a1", cF=0.013)
def summ(g):
    return dict(chi2=g["chi2"], p=g["p"], row_pass=bool(g["pass_"]),
                groups={gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], inside=bool(g[gg]["pass_"])) for gg in GROUPS})
def show(tag, s):
    P(f"  {tag}: " + " ".join(f"{gg} {s['groups'][gg]['logA']:+.3f}({s['groups'][gg]['nsig']:+.1f}s){'' if s['groups'][gg]['inside'] else '*'}" for gg in GROUPS)
      + f" | chi2 {s['chi2']:.1f}/48{' ROW PASSES' if s['row_pass'] else ''}")
def moves(s0, s1): return {gg: s1["groups"][gg]["logA"] - s0["groups"][gg]["logA"] for gg in GROUPS}
def word(s0, s1):
    mv = moves(s0, s1)
    if (not s0["row_pass"]) and s1["row_pass"]: return "NONLINEARITY CLOSES G11a"
    if max(abs(v) for v in mv.values()) >= LINE: return "NONLINEARITY MOVES G11a"
    return "NONLINEARITY DOES NOT MOVE G11a"
RES = dict(lane="WEB1", controls={}, reading1={}, reading2={}, g13a={}, words={})

# ---------------- K0: the record reproduced with a zero difference
REF = {1: {"canonical": 319.0076962027, "alt": 316.8995892535}, 2: {"canonical": 1958.1096, "alt": 2296.7817}}
BASE = {}; ok0 = True
for rd in (1, 2):
    for f in FOOTS:
        v = record_vec(rd, f); s = summ(NS["grade"](v)); BASE[(rd, f)] = (v, s)
        rel = abs(s["chi2"] / REF[rd][f] - 1); tol = 1e-9 if rd == 1 else 5e-8
        ok0 &= rel <= tol; P(f"K0 Reading {rd} [{f}] chi2 {s['chi2']:.7f} vs record {REF[rd][f]} (rel {rel:.1e}) -> {'PASS' if rel <= tol else 'FAIL'}")
        show(f"record R{rd} {f}", s)
RES["controls"]["K0"] = ok0
CT = J("controls"); ok1 = all(v["pass_"] for k, v in CT.items() if k.startswith("K1")); ok2 = CT["K2"]["pass_"]
for k, v in CT.items():
    if k.startswith("K1"): P(f"{k}: {v['dev']:.4f} -> {'PASS' if v['pass_'] else 'FAIL'}")
P(f"K2 (Newton, exact superposition): G11a mock {CT['K2']['g11a_mock']:.1e}, G13a cluster mock {CT['K2']['g13a_mock']:.1e} -> {'PASS' if ok2 else 'FAIL'}")
RES["controls"].update(K1=ok1, K2=ok2, K1_detail={k: v for k, v in CT.items() if k.startswith("K1")}, K2_detail=CT["K2"])

# ---------------- Reading 2 deltas (DeltaSigma per lens, Msun/pc^2, at the grader's radii), mean over mocks
def r2_delta(tag, f, e, ib):
    fs = sorted(glob.glob(os.path.join(PARTS, f"R2_{tag}_{f}_e{e:g}_b{ib + 1}_k*.json")))
    if not fs: return None, 0, None
    ds, nb = [], []
    for fn in fs:
        d = json.load(open(fn)); r = np.array(d["r"]); dM = np.array(d["M_joint"]) - np.array(d["M_lens"]) - np.array(d["M_nb"])
        ds.append(C.delta_sigma(r, dM, RR) / 1e12); nb.append(d["nbody"])
    ds = np.array(ds); return ds.mean(0), len(fs), ds.std(0) / math.sqrt(len(fs))
def r2_vec(tag, f, e, bins=range(4)):
    dv = np.zeros(4 * NR); n = []
    for ib in bins:
        d, k, _ = r2_delta(tag, f, e, ib)
        if d is None: return None, n
        dv[ib * NR:(ib + 1) * NR] = d; n.append(k)
    return dv, n

# ---------------- Reading 1 deltas: delta M inside R_set, brackets A (added) and C (conserved)
def r1_dvec(tag, f, e, bins=range(4)):
    dA = np.zeros(4 * NR); dC = np.zeros(4 * NR); rows = []
    for ib in bins:
        fn = os.path.join(PARTS, f"R1_{tag}_{f}_e{e:g}_b{ib + 1}.json")
        if not os.path.exists(fn): return None, None, rows
        d = json.load(open(fn)); r = np.array(d["r"]); dM = np.array(d["dM"]); Rset, rta = d["Rset"], d["rta"]
        lg = d["lg"]; p = node(f, "c", lg); rM = NS["rM_Mpc"](10 ** lg, NS["A0"][f]); X, xs, xta, mt, xset, mode = (p[k] for k in ("X", "xs", "xta", "mt", "xset", "mode"))
        CR = (lambda xx: X * E.m_nfw(np.minimum(xx, xta) / xs) / mt) if mode == 1 else (lambda xx: np.minimum(xx, xta) / xta)
        den = float(CR(xta) - CR(xset))
        def inner(rq): return np.interp(rq, r, dM, left=0.0)
        def mA(rq):
            rq = np.asarray(rq, float); return np.where(rq < Rset, inner(rq), dM[-1])
        def mC(rq):
            rq = np.asarray(rq, float); x = rq / rM
            fr = np.clip((CR(x) - CR(xset)) / den, 0.0, 1.0) if den > 0 else np.zeros_like(x)
            return np.where(rq < Rset, inner(rq), dM[-1] * (1.0 - fr))
        dA[ib * NR:(ib + 1) * NR] = NS["esd_at"](mA); dC[ib * NR:(ib + 1) * NR] = NS["esd_at"](mC)
        Ml = np.array(d["M_lens"])[-1]
        rows.append(dict(bin=ib + 1, log_Mb=lg, Rset_kpc=Rset * 1e3, rta_Mpc=rta, mode=mode, m_in=d["m_in"], m_in_frac=d["m_in"] / 10 ** lg,
                         M_law_Rset=Ml, dM=dM[-1], dM_frac=dM[-1] / Ml))
    return dA, dC, rows

# ---------------- MUTATE and convergence
mutd, _ = r2_vec("mut", "canonical", EN["canonical"], bins=(1,)) if glob.glob(os.path.join(PARTS, "R2_mut_*")) else (None, None)
mand, _ = r2_vec("main", "canonical", EN["canonical"], bins=(1,))
okM = None
if mutd is not None and mand is not None:
    v, s0 = BASE[(2, "canonical")]; sm = summ(NS["grade"](v + mutd)); sn = summ(NS["grade"](v + mand))
    dmv = {gg: sm["groups"][gg]["logA"] - sn["groups"][gg]["logA"] for gg in ("G1M", "G3M")}
    okM = max(abs(x) for x in dmv.values()) >= LINE
    P(f"MUTATE a0 x10 (bin 2 canonical, delta applied to bin 2 only): G1M / G3M logA with mutant minus main {dmv['G1M']:+.4f} / {dmv['G3M']:+.4f} -> {'BITES' if okM else 'DOES NOT BITE'}")
RES["controls"]["MUTATE"] = okM
conv = {}
for tag in ("n384", "l32"):
    a, _ = r2_vec(tag, "canonical", EN["canonical"], bins=(1, 3)); b, _ = r2_vec("main", "canonical", EN["canonical"], bins=(1, 3))
    if a is None or b is None: conv[tag] = None; P(f"convergence {tag}: not available"); continue
    v, _ = BASE[(2, "canonical")]; sa = summ(NS["grade"](v + a)); sb = summ(NS["grade"](v + b))
    dd = {gg: sa["groups"][gg]["logA"] - sb["groups"][gg]["logA"] for gg in ("G1M", "G3M")}
    conv[tag] = dict(d=dd, pass_=max(abs(x) for x in dd.values()) <= LINE)
    P(f"convergence Reading 2 {tag} vs main (bins 2, 4, canonical): G1M {dd['G1M']:+.4f}, G3M {dd['G3M']:+.4f} -> {'CONVERGED' if conv[tag]['pass_'] else 'NOT CONVERGED'}")
c1 = []
for ib in range(4):
    fa, fb = os.path.join(PARTS, f"R1_n192_canonical_e{EN['canonical']:g}_b{ib + 1}.json"), os.path.join(PARTS, f"R1_main_canonical_e{EN['canonical']:g}_b{ib + 1}.json")
    if os.path.exists(fa) and os.path.exists(fb):
        a, b = json.load(open(fa)), json.load(open(fb)); c1.append(abs(a["dM"][-1] / a["M_lens"][-1] - b["dM"][-1] / b["M_lens"][-1]))
conv["R1_n192"] = dict(max_d=max(c1) if c1 else None, pass_=(max(c1) <= LINE) if len(c1) == 4 else None)
P(f"convergence Reading 1 N 192 vs 256: max |Delta (delta M / M_law(R_set))| {conv['R1_n192']['max_d']} -> {conv['R1_n192']['pass_']}")
RES["controls"]["convergence"] = conv
ctrl_ok = ok0 and ok1 and ok2 and bool(okM)
okR1 = ctrl_ok and conv["R1_n192"]["pass_"] is True
okR2 = ctrl_ok and all(conv[t] is not None and conv[t]["pass_"] for t in ("n384", "l32"))

# ---------------- Reading 1 (graded)
for f in FOOTS:
    v, s0 = BASE[(1, f)]
    for e in (EN[f], 0.0):
        dA, dC, rows = r1_dvec("main", f, e)
        if dA is None: P(f"Reading 1 [{f}] e {e:g}: parts missing"); continue
        for rw in rows:
            P(f"  R1 [{f}] e {e:g} bin {rw['bin']}: log M_b {rw['log_Mb']:.3f}, R_set {rw['Rset_kpc']:.0f} kpc, excess baryons inside {rw['m_in']:+.3e} "
              f"({rw['m_in_frac']:+.4f} of M_b), law mass at R_set {rw['M_law_Rset']:.3e}, delta M {rw['dM']:+.3e} ({rw['dM_frac']:+.5f})")
        sA = summ(NS["grade"](v + dA)); sC = summ(NS["grade"](v + dC)); show(f"R1 {f} e {e:g} A (added)", sA); show(f"R1 {f} e {e:g} C (conserved)", sC)
        mA, mC = moves(s0, sA), moves(s0, sC)
        big = sA if max(abs(x) for x in mA.values()) >= max(abs(x) for x in mC.values()) else sC
        w = word(s0, big) if okR1 else "NOT EVALUABLE"
        RES["reading1"][f"{f}|e{e:g}"] = dict(rows=rows, A=sA, C=sC, moves_A=mA, moves_C=mC, word=w)
        P(f"  moves A: " + ", ".join(f"{g} {x:+.4f}" for g, x in mA.items()) + " | C: " + ", ".join(f"{g} {x:+.4f}" for g, x in mC.items()) + f" -> {w}")
        if e == EN[f]: RES["words"][f"G11a Reading 1 {f}"] = w

# ---------------- Reading 2 (information)
for f in FOOTS:
    v, s0 = BASE[(2, f)]
    for e in (EN[f], 0.0):
        dv, n = r2_vec("main", f, e)
        if dv is None: P(f"Reading 2 [{f}] e {e:g}: parts missing"); continue
        s1 = summ(NS["grade"](v + dv)); show(f"R2 {f} e {e:g} joint (mocks per bin {n})", s1)
        mv = moves(s0, s1); w = word(s0, s1) if okR2 else "NOT EVALUABLE"
        per = []
        for ib in range(4):
            d, k, se = r2_delta("main", f, e, ib); base_b = v[ib * NR:(ib + 1) * NR]
            per.append({gg: float(np.mean(d[(RR >= lo) & (RR <= hi)] / base_b[(RR >= lo) & (RR <= hi)])) for gg, (lo, hi) in GROUPS.items()})
        RES["reading2"][f"{f}|e{e:g}"] = dict(grade=s1, moves=mv, per_bin_fractional=per, word=w)
        P(f"  moves: " + ", ".join(f"{g} {x:+.4f}" for g, x in mv.items()) + f" -> {w}")
        P("  per bin, mean delta / record model in G1M, G3M: " + "; ".join(f"b{i + 1} {p['G1M']:+.3f} {p['G3M']:+.3f}" for i, p in enumerate(per)))
        if e == EN[f]: RES["words"][f"G11a Reading 2 {f} (information)"] = w

# ---------------- POST HOC information (written after the grade above): the whole environment effect, joint at the
# actual field minus the linear sum of ISOLATED fields (e = 0), on the same mocks (identical seeds and bodies)
for f in FOOTS:
    v, s0 = BASE[(2, f)]; dv = np.zeros(4 * NR); ok = True
    for ib in range(4):
        ds = []
        for k in range(6):
            a = os.path.join(PARTS, f"R2_main_{f}_e{EN[f]:g}_b{ib + 1}_k{k}.json"); b = os.path.join(PARTS, f"R2_main_{f}_e0_b{ib + 1}_k{k}.json")
            if not (os.path.exists(a) and os.path.exists(b)): ok = False; break
            A, B = json.load(open(a)), json.load(open(b)); assert A["lgL"] == B["lgL"] and A["nbody"] == B["nbody"]
            r = np.array(A["r"]); ds.append(C.delta_sigma(r, np.array(A["M_joint"]) - np.array(B["M_lens"]) - np.array(B["M_nb"]), RR) / 1e12)
        if not ok: break
        dv[ib * NR:(ib + 1) * NR] = np.mean(ds, 0)
    if not ok: continue
    s1 = summ(NS["grade"](v + dv)); show(f"POST HOC R2 {f}: joint at e {EN[f]:g} vs isolated linear sum (EFE + cross term)", s1)
    mv = moves(s0, s1); RES["reading2"][f"{f}|posthoc_full_environment"] = dict(grade=s1, moves=mv)
    P("  moves: " + ", ".join(f"{g} {x:+.4f}" for g, x in mv.items()) + " (information, post hoc)")

# ---------------- G13a
for f in FOOTS:
    w = "NONLINEARITY DOES NOT MOVE G13a" if ok2 else "NOT EVALUABLE"
    RES["words"][f"G13a {f}"] = w; P(f"G13a [{f}]: graded model holds no law and no environment term (ZN1 rule, hot branch); K2 {CT['K2']['g13a_mock']:.1e} -> {w}")
ic = CT["info_cluster_law_cross"]; RES["g13a"]["info_law_cross"] = ic
P("info (not form B): a 10^14.3 cluster with 20 neighbours under the law, joint / linear flux mass at 0.5, 1, 2, 3 Mpc: "
  + ", ".join(f"{np.interp(x, ic['r'], ic['ratio']):.4f}" for x in (0.5, 1, 2, 3)))
P("WORDS: " + json.dumps(RES["words"]))
RES["log"] = LOG; RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "web1_grade.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, "web1_grade.out"), "w").write("\n".join(LOG) + "\n")
