#!/usr/bin/env python3
"""GLX1 core (FROZEN_CRITERIA.md sections 2-7, committed alone first). The record's G11a grader (ISO1's build of KRR1's
harness on B21 Fig-3 with W10's own neighbour recount) with the lens and neighbour layout swapped per section 4, graded
three ways per section 5: N-LIN (point values at B21's radii, the record), N-PAIR (bin averages with pair weight R^2
in ln R), N-QNL (N-PAIR plus WEB1 reading 1's per-group shifts). Step 1 ladder D0-D6, layouts C0-C5, C4a/b, controls
K0, K2, MUTATE.
    nice -n 15 python3 -I -B glx1_core.py   -> glx1_core.json / .out
Adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component.
Footings never pooled."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
T0 = time.time(); LOG = []; RES = dict(lane="GLX1", stage="core", checks={}, ladder={}, layouts={}, info={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "glx1_core.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
    open(os.path.join(HERE, "glx1_core.out"), "w").write("\n".join(LOG) + "\n")

# ---------------- the record's harness (ISO1 prefix, as EGA1 loads it)
SRC = open(os.path.join(ISO, "iso1_g11a.py")).read(); CUT = SRC.index("OLD_NB = os.path.join(")
D = {"__file__": os.path.join(ISO, "iso1_g11a.py"), "__name__": "iso1_lib"}
_a = sys.argv; sys.argv = [D["__file__"]]; exec(compile(SRC[:CUT], D["__file__"], "exec"), D); sys.argv = _a
NS = D["build"](os.path.join(ISO, "iso1_nb_iso.npz"), np.ones(181477, bool))
E, node = D["E"], D["node"]; GROUPS, FOOTS, BINS = NS["GROUPS"], NS["FOOTS"], NS["BINS"]
RR0 = NS["RR"].copy(); GIDX = NS["GIDX"]; COV = NS["COV"]; dvec = NS["dvec"]; ALLIDX = NS["ALLIDX"]
P(f"GLX1 core. ISO1 build: KRR1 KA1-KA5 pass {NS['KA_OK']}; lenses per bin {[b['N'] for b in BINS]}  [{time.time() - T0:.0f} s]")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.")
RES["checks"]["KA_OK"] = bool(NS["KA_OK"])

# ---------------- radial grids: B21's 15 radii (N-LIN) + 16 Gauss-Legendre nodes in ln R per B21 bin (N-PAIR)
REDG = np.geomspace(0.03, 3.0, 16)
assert np.all((RR0 > REDG[:-1]) & (RR0 < REDG[1:])), "B21 radii inside their bins"
XG, WG = np.polynomial.legendre.leggauss(16); NK = len(XG)
LNF = np.concatenate([0.5 * (math.log(REDG[j + 1]) - math.log(REDG[j])) * XG + 0.5 * (math.log(REDG[j + 1]) + math.log(REDG[j])) for j in range(15)])
RF = np.exp(LNF); WF = np.tile(WG, 15)
RALL = np.concatenate([RR0, RF]); NALL = len(RALL)
NS["RR"] = RALL
def esd_at_all(M3fun, R=None):
    e = NS["esd_from_M2"](NS["cyl_from_M3"](M3fun)); return np.interp(np.log(RALL if R is None else R), np.log(NS["RO"]), e)
NS["esd_at"] = esd_at_all
def pair_matrix(pw):
    """pw: weight per fine node (len 240) excluding the Gauss weight; returns (15, 240) averaging matrix."""
    M = np.zeros((15, 15 * NK))
    for j in range(15):
        w = WF[j * NK:(j + 1) * NK] * pw[j * NK:(j + 1) * NK]; M[j, j * NK:(j + 1) * NK] = w / w.sum()
    return M
PM_R2 = pair_matrix(RF ** 2); PM_R0 = pair_matrix(np.ones_like(RF))
def reduce(vec, how):
    v = np.asarray(vec).reshape(4, NALL)
    if how == "LIN": return v[:, :15].reshape(60)
    M = PM_R2 if how in ("PAIR", "QNL") else (PM_R0 if how == "PAIR_R0" else how)
    return (v[:, 15:] @ M.T).reshape(60)

# ---------------- WEB1 reading 1 shifts (N-QNL), per footing, e_N, A added, relative to the record's SLS1-count grade
W1 = json.load(open(os.path.join(REPO, "closure_2026_12_09", "WEB1_nonlinear_environment_lensing", "web1_grade.json")))["reading1"]
AJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9", "fbr1_g11a_audit.json")))
EN = {"canonical": "canonical|e0.00016", "alt": "alt|e0.00011"}
QSH = {f: {g: W1[EN[f]]["A"]["groups"][g]["logA"] - AJ["regrade"][f"R6cX|{f}"]["CENTRAL"][g]["logA"] for g in GROUPS} for f in FOOTS}
for f in FOOTS: P(f"N-QNL shifts (WEB1 reading 1, e_N, A added) [{f}]: " + " ".join(f"{g} {v:+.4f}" for g, v in QSH[f].items()))
RES["info"]["QNL_shifts"] = QSH
def qnl(vec60, f):
    v = vec60.copy()
    for g, ix in GIDX.items(): v[ix] = v[ix] * 10 ** (-QSH[f][g])     # data / model logA shifts by +QSH
    return v

# ---------------- layouts (section 4)
def Mph(x): return np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5
XS = 5.41
LAY = dict(name="C0", scale=1.0)
vstar0 = {"canonical": 668.5, "alt": 807.9}
def Hz_over_H0(z): return math.sqrt(NS["OM"] * (1 + z) ** 3 + 1 - NS["OM"])
G_SI, MS_ = NS["G"], NS["MS"]; MPC_ = NS["MPC"]
def above_vstar(f, p, Mb, rM):
    rta = p["xta"] * rM * MPC_; vta = math.sqrt(G_SI * (1 + p["X"]) * Mb * MS_ / rta) / 1e3
    return vta > vstar0[f] / Hz_over_H0(0.3), vta
def cold_of(name, p, x):
    X, xs, xta, mt, xset = p["X"], p["xs"], p["xta"], p["mt"], p["xset"]
    if name == "BAR": return np.zeros_like(x)
    if name == "LAW": return Mph(x)
    if name == "CAP": return np.minimum(Mph(x), X)
    if name in ("C0", "C3"): return E.M3(p, x)
    if name == "C1": return np.where(x <= xset, np.minimum(Mph(x), X), min(float(Mph(xset)), X))
    if name == "C2": return X * E.m_nfw(np.minimum(x, xta) / xs) / mt
    if name.startswith("C5"):
        nreg = X / XS - 1.0; sh = name[2]
        if sh == "r":
            a, b = float(E.m_nfw(xset / xs)), float(E.m_nfw(xta / xs)); s = (E.m_nfw(np.minimum(x, xta) / xs) - a) / (b - a)
        elif sh == "u": s = (np.minimum(x, xta) ** 3 - xset ** 3) / (xta ** 3 - xset ** 3)
        elif sh == "s": s = (x >= xta).astype(float)
        s = np.clip(np.where(x <= xset, 0.0, s), 0.0, 1.0)
        return E.M3(p, x) + LAY.get("nreg_scale", 1.0) * nreg * s
    raise KeyError(name)
C3_LOG = {}
def M3_layout(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    lg = math.log10(Mb); p = node(f, "c", lg); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); name = LAY["name"]; sc = LAY.get("scale", 1.0)
    if name == "C3":
        ab, vta = above_vstar(f, p, Mb, rM); C3_LOG[(f, round(lg, 3))] = (ab, vta)
        if ab: name = "C2"
    return lambda r, p=p, rM=rM, name=name: Mb * (1.0 + sc * cold_of(name, p, np.asarray(r, float) / rM))
NS["M3_formB"] = M3_layout

# ---------------- corners on the joint grid (KRR1's corner_set, re-implemented so the favourable pick is made per estimator)
def comps(model, f, k, sup):
    NS["_cache"].clear(); return {cm: NS["components"](model, f, k, cm, sup) for cm in ("none", "central", "top")}
def asm(cl, nb, cF):
    out = []
    for c in cl:
        m = c["base"].copy()
        if nb == "a1": m += c["a1"]
        elif nb == "a2": m += c["a2"] + c["t1"]
        elif nb == "a1a2": m += c["a1"] + c["a2"] + c["t1"]
        m += cF * c["host"]; out.append(m)
    return np.concatenate(out)
FAVSET = {"a1": ("a1", "a2"), "a2": ("a2",), "a1a2": ("a1a2",)}
def corners(cc, nb, how, f):
    red = (lambda v: qnl(reduce(v, "PAIR"), f)) if how == "QNL" else (lambda v: reduce(v, how))
    out = {"CENTRAL": red(asm(cc["central"], nb, 0.013)), "CENTRAL minus nb": red(asm(cc["central"], None, 0.013)),
           "UNCORRECTED": red(asm(cc["none"], None, 0.0))}
    g3 = GIDX["G3M"]; best = None
    for cm in ("none", "top"):
        for a in FAVSET[nb]:
            for cF in (0.005, 0.024):
                v = red(asm(cc[cm], a, cF))
                if best is None or v[g3].sum() > best[0]: best = (float(v[g3].sum()), v, dict(c=cm, a=a, cF=cF))
    out["FAVOURABLE"] = best[1]; out["_fav"] = best[2]; return out
def grade(v, data=None):
    return NS["grade"](v, data)
def block(v):
    """per group: block chi2 (the group's own sub-covariance) and per mass bin logA (sub-covariance of that bin's points)."""
    o = {}
    for g, ix in GIDX.items():
        C = COV[np.ix_(ix, ix)]; r = dvec[ix] - v[ix]; o[g] = dict(block_chi2=float(r @ np.linalg.solve(C, r)), per_bin={})
        for b in range(4):
            jb = np.array([i for i in ix if i // 15 == b]); Cb = COV[np.ix_(jb, jb)]; Ci = np.linalg.inv(Cb); m = v[jb]; w = m @ Ci @ m
            A = float(m @ Ci @ dvec[jb] / w); o[g]["per_bin"][b + 1] = dict(logA=math.log10(A) if A > 0 else None, nsig=(A - 1) * math.sqrt(w))
    o["ratio"] = (dvec / v).reshape(4, 15).tolist(); return o
def fl(x): return "  neg " if x is None else f"{x:+.3f}"
def line(g): return " ".join(f"{gg} {fl(g[gg]['logA'])}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS) + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}"
def word_of(r): return "PASSES" if r["CENTRAL"]["pass_"] else ("NOT DECIDED" if r["FAVOURABLE"]["pass_"] else "FAILS")
def run_cc(tag, cc, nb, f, hows=("LIN", "PAIR", "QNL"), store=None, keep_vec=False):
    res = {}
    for how in hows:
        o = corners(cc, nb, how, f); r = {}
        for nm in ("CENTRAL", "FAVOURABLE", "CENTRAL minus nb", "UNCORRECTED"):
            r[nm] = grade(o[nm])
        r["fav_choice"] = o["_fav"]; r["word"] = word_of(r); r["block_CENTRAL"] = block(o["CENTRAL"])
        if keep_vec: r["vec_CENTRAL"] = o["CENTRAL"]; r["vec_CMINUS"] = o["CENTRAL minus nb"]
        P(f"  [{tag}|{f}|{how}] CENTRAL: {line(r['CENTRAL'])}")
        P(f"  [{tag}|{f}|{how}] FAVOURABLE {o['_fav']}: {line(r['FAVOURABLE'])} -> word {r['word']}")
        res[how] = r
    if store is not None: store[f"{tag}|{f}"] = {h: {k: v for k, v in x.items() if not k.startswith("vec_")} for h, x in res.items()}
    return res

# ================= K0 and the ladder (step 1)
ISOJ = json.load(open(os.path.join(ISO, "iso1_g11a.json"))); EGJ = json.load(open(os.path.join(REPO, "closure_2026_12_09", "EGA1_elastic_mass_slope_action", "ega1_g11a.json")))
A0F = NS["A0"]
def M3_blaw_factory(f):
    def mk(Ms, z):
        Mg = Ms * (1 + 10 ** (-0.69 * math.log10(Ms) + 6.63))
        def M3(r):
            r = np.maximum(np.asarray(r, float), 1e-12); y = 6.67430e-11 * Mg * 1.98847e30 / (r * 3.0856775814913673e22) ** 2 / A0F[f]   # EGA1's constants (D1)
            return Mg * (0.5 + np.sqrt(0.25 + 1.0 / y))
        return M3
    return mk
M3_LCDM0 = NS["M3_lcdm"]; VEC = {}
for f in FOOTS:
    P(f"\n===== footing {f}: K0 and the ladder (step 1)  [{time.time() - T0:.0f} s]")
    # D6 = the record (C0, counted-once), with K0 against ISO1 and against the record's own corner_set
    LAY.update(name="C0", scale=1.0); cc = comps("B", f, 3, "R6cX")
    r = run_cc("D6 record C0", cc, "a1", f, store=RES["ladder"], keep_vec=True); VEC[("C0", f)] = r; VEC[("C0cc", f)] = cc
    ref = ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; got = r["LIN"]["CENTRAL"]["chi2"]; rel = abs(got / ref - 1)
    RES["checks"][f"K0_record|{f}"] = dict(got=got, ref=ref, rel=rel, pass_=bool(rel <= 1e-9))
    P(f"K0 [{f}] record R6cX CENTRAL chi2 {got:.10f} vs ISO1 {ref:.10f} (rel {rel:.1e}) -> {'PASS' if rel <= 1e-9 else 'FAIL'}")
    fv = ISOJ["regrade"][f"R6cX|{f}"]["FAVOURABLE"]["chi2"]; relf = abs(r["LIN"]["FAVOURABLE"]["chi2"] / fv - 1)
    RES["checks"][f"K0_record_fav|{f}"] = dict(got=r["LIN"]["FAVOURABLE"]["chi2"], ref=fv, rel=relf, pass_=bool(relf <= 1e-9))
    P(f"K0 [{f}] record FAVOURABLE chi2 rel {relf:.1e} (favourable pick re-made on the joint grid) -> {'PASS' if relf <= 1e-9 else 'FAIL'}")
    # D4: C0 with a1 off
    RES["ladder"][f"D4 C0 no neighbours|{f}"] = {h: dict(CENTRAL=grade(corners(cc, "a1", h, f)["CENTRAL minus nb"])) for h in ("LIN", "PAIR")}
    for h in ("LIN", "PAIR"): P(f"  [D4 C0 no neighbours|{f}|{h}] CENTRAL: {line(RES['ladder'][f'D4 C0 no neighbours|{f}'][h]['CENTRAL'])}")
    # D5: C0 with neighbours at full layout at every separation (sup without the X suffix)
    cc5 = comps("B", f, 3, "R6cY"); run_cc("D5 C0 no counted-once", cc5, "a1", f, hows=("LIN", "PAIR"), store=RES["ladder"])
    # D3: law capped at the share
    LAY.update(name="CAP"); ccc = comps("B", f, 3, "R6cY"); run_cc("D3 law capped at X", ccc, "a1", f, hows=("LIN", "PAIR"), store=RES["ladder"])
    # D1: bare law, no neighbours; D2: bare law + linear neighbours (EGA1's BLAWPT, model L, K0)
    LAY.update(name="LAW"); ccl = comps("B", f, 3, "R6cY")
    RES["ladder"][f"D1 bare law no neighbours|{f}"] = {h: dict(CENTRAL=grade(corners(ccl, "a1", h, f)["CENTRAL minus nb"])) for h in ("LIN", "PAIR")}
    for h in ("LIN", "PAIR"): P(f"  [D1 bare law no neighbours|{f}|{h}] CENTRAL: {line(RES['ladder'][f'D1 bare law no neighbours|{f}'][h]['CENTRAL'])}")
    NS["M3_lcdm"] = M3_blaw_factory(f); ccL = comps("L", f, 2, "S1"); NS["M3_lcdm"] = M3_LCDM0
    r2 = run_cc("D2 bare law + linear neighbours (BLAWPT)", ccL, "a1", f, hows=("LIN", "PAIR"), store=RES["ladder"])
    ref2 = EGJ["runs"][f"BLAWPT|{f}"]["CENTRAL"]["chi2"]; got2 = r2["LIN"]["CENTRAL"]["chi2"]; rel2 = abs(got2 / ref2 - 1)
    RES["checks"][f"K0_blawpt|{f}"] = dict(got=got2, ref=ref2, rel=rel2, pass_=bool(rel2 <= 1e-9))
    P(f"K0 [{f}] BLAWPT CENTRAL chi2 {got2:.10f} vs EGA1 {ref2:.10f} (rel {rel2:.1e}) -> {'PASS' if rel2 <= 1e-9 else 'FAIL'}")
    # D0: baryons only
    LAY.update(name="BAR"); ccb = comps("B", f, 3, "R6cY"); run_cc("D0 baryons only", ccb, "a1", f, hows=("LIN", "PAIR"), store=RES["ladder"]); VEC[("BARcc", f)] = ccb
    save()

# ================= layouts (step 2)
for f in FOOTS:
    P(f"\n===== footing {f}: layouts  [{time.time() - T0:.0f} s]")
    cc0 = VEC[("C0cc", f)]
    # C4a / C4b on C0
    run_cc("C4a (a2 replaces a1) on C0", cc0, "a2", f, store=RES["layouts"])
    run_cc("C4b (a1 + a2) on C0", cc0, "a1a2", f, store=RES["layouts"])
    RES["layouts"][f"C0|{f}"] = RES["ladder"][f"D6 record C0|{f}"]
    # C3: branch by v*
    C3_LOG.clear(); LAY.update(name="C3"); cc3 = comps("B", f, 3, "R6cX")
    nab = sum(1 for v in C3_LOG.values() if v[0]); vmax = max(v[1] for v in C3_LOG.values())
    RES["info"][f"C3|{f}"] = dict(nodes=len(C3_LOG), above=nab, vta_max_kms=vmax, vstar_z03=vstar0[f] / Hz_over_H0(0.3))
    P(f"C3 [{f}]: lens and neighbour nodes evaluated {len(C3_LOG)}, above v*(0.3) = {vstar0[f] / Hz_over_H0(0.3):.1f} km/s: {nab}; largest v_ta {vmax:.1f} km/s")
    if nab: run_cc("C3 branch by v*", cc3, "a1", f, store=RES["layouts"])
    else: P(f"  C3 = C0 identically on {f} (no node above v*): not graded twice, not counted")
    # brackets C1, C2
    for nm in ("C1", "C2"):
        LAY.update(name=nm); ccx = comps("B", f, 3, "R6cX"); run_cc(f"{nm} (bracket, not allowed)", ccx, "a1", f, hows=("LIN", "PAIR"), store=RES["layouts"])
    # the C5 family, alone and with C4a / C4b
    for sh in ("r", "u", "s"):
        LAY.update(name=f"C5{sh}"); ccx = comps("B", f, 3, "R6cX")
        r5 = run_cc(f"C5{sh}", ccx, "a1", f, store=RES["layouts"], keep_vec=(sh == "r")); VEC[(f"C5{sh}", f)] = r5; VEC[(f"C5{sh}cc", f)] = ccx
        run_cc(f"C4a+C5{sh}", ccx, "a2", f, store=RES["layouts"]); run_cc(f"C4b+C5{sh}", ccx, "a1a2", f, store=RES["layouts"])
        # mass the layout adds inside r_ta per bin (row 25 statement)
        add = []
        for b in BINS:
            lg = b["lmG_med"] + 0.095 + b["fe"] * 0.15; p = node(f, "c", lg); Mb = 10 ** lg
            add.append(float(cold_of(f"C5{sh}", p, np.array([p["xta"]]))[0] - E.M3(p, np.array([p["xta"]]))[0]))
        RES["info"][f"C5{sh}_added_Mb_at_rta|{f}"] = add
        if sh == "r": P(f"  C5 adds (X/5.41 - 1) M_b at r_ta per bin: {[round(a, 3) for a in add]}; X per bin {[round(node(f, 'c', b['lmG_med'] + 0.095 + b['fe'] * 0.15)['X'], 3) for b in BINS]}")
    # MUTATE (i) C5 amount 0 == C0; (ii) share x 0.5 (D1: the whole cold layout scaled); (iii) R^0 pair weight
    LAY.update(name="C5r", nreg_scale=0.0); ccm = comps("B", f, 3, "R6cX"); LAY["nreg_scale"] = 1.0
    vm = reduce(asm(ccm["central"], "a1", 0.013), "LIN"); v0 = reduce(asm(cc0["central"], "a1", 0.013), "LIN"); d0 = float(np.max(np.abs(vm / v0 - 1)))
    RES["checks"][f"MUT_i_C5_amount0|{f}"] = dict(max_rel=d0, pass_=bool(d0 <= 1e-12)); P(f"MUTATE (i) [{f}] C5 amount 0 vs C0: max rel {d0:.1e} -> {'PASS' if d0 <= 1e-12 else 'FAIL'}")
    LAY.update(name="C0", scale=0.5); cch = comps("B", f, 3, "R6cX"); LAY["scale"] = 1.0
    gh = grade(reduce(asm(cch["central"], "a1", 0.013), "LIN")); g0 = VEC[("C0", f)]["LIN"]["CENTRAL"]; dd = gh["G1M"]["logA"] - g0["G1M"]["logA"]
    RES["checks"][f"MUT_ii_share_half|{f}"] = dict(dG1M=dd, pass_=bool(abs(dd) >= 0.05)); P(f"MUTATE (ii) [{f}] share x 0.5: G1M {g0['G1M']['logA']:+.3f} -> {gh['G1M']['logA']:+.3f} (d {dd:+.3f}) -> {'BITES' if abs(dd) >= 0.05 else 'DOES NOT BITE'}")
    g20 = grade(reduce(asm(cc0["central"], "a1", 0.013), "PAIR_R0")); g2 = VEC[("C0", f)]["PAIR"]["CENTRAL"]; mx = max(abs(g20[g]["logA"] - g2[g]["logA"]) for g in GROUPS)
    RES["checks"][f"MUT_iii_pairweight_R0|{f}"] = dict(max_dlogA=mx, pass_=bool(mx >= 0.002)); P(f"MUTATE (iii) [{f}] pair weight R^0 vs R^2: max group move {mx:.4f} dex -> {'BITES' if mx >= 0.002 else 'DOES NOT BITE'}")
    save()

# ================= K2 planted signals
P(f"\n===== K2  [{time.time() - T0:.0f} s]")
for f in FOOTS:
    for how in ("LIN", "PAIR"):
        v = VEC[("C0", f)][how]["vec_CENTRAL"]; g = grade(v, data=v); dev = max(abs(g[gg]["logA"]) for gg in GROUPS)
        ok = dev <= 1e-9 and g["chi2"] <= 1e-9; RES["checks"][f"K2i|{f}|{how}"] = dict(max_logA=dev, chi2=g["chi2"], pass_=bool(ok))
        P(f"K2 (i) [{f}|{how}] self-plant: max |logA| {dev:.1e}, chi2 {g['chi2']:.1e} -> {'PASS' if ok else 'FAIL'}")
        vp = v.copy(); vp[GIDX["G1M"]] *= 10 ** 0.1; gp = grade(v, data=vp)
        RES["checks"][f"K2iii|{f}|{how}"] = dict(G1M_logA=gp["G1M"]["logA"], G1M_pass=gp["G1M"]["pass_"], pass_=bool(not gp["G1M"]["pass_"]))
        P(f"K2 (iii) [{f}|{how}] planted G1M gap x10^0.1: logA {gp['G1M']['logA']:+.4f}, group {'passes' if gp['G1M']['pass_'] else 'FAILS'} -> {'PASS' if not gp['G1M']['pass_'] else 'FAIL'}")
# (ii) point mass + SIS: numerical pair average vs closed-form bin average (Sigma-bar - Sigma of SIS ~ 1/R, point ~ 1/R^2; weight R^2 d lnR)
Mb = 10 ** 10.9; v4 = G_SI * Mb * MS_ * A0F["canonical"]; amp = math.sqrt(v4) / (4 * G_SI * MPC_) / (MS_ / NS["PC"] ** 2)
f_an = lambda R: Mb / (math.pi * (R * 1e6) ** 2) + amp / R
num = (np.tile(f_an(RF), 1)[None, :] @ PM_R2.T).ravel()
cf = np.array([(Mb / (math.pi * 1e12) * math.log(REDG[j + 1] / REDG[j]) + amp * (REDG[j + 1] - REDG[j])) / (0.5 * (REDG[j + 1] ** 2 - REDG[j] ** 2)) for j in range(15)])
mr = float(np.max(np.abs(num / cf - 1))); RES["checks"]["K2ii_pair_average"] = dict(max_rel=mr, pass_=bool(mr <= 1e-3))
P(f"K2 (ii) point + SIS, N-PAIR's numerical bin average vs closed form: max rel {mr:.1e} -> {'PASS' if mr <= 1e-3 else 'FAIL'}")
# the harness's own projection of a point + law halo against the analytic, at the fine nodes (KRR1 KA4 at bin scale)
law = NS["esd_at"](NS["M3_formA"]("canonical", Mb)); pt = NS["esd_at"](lambda r: np.full_like(np.asarray(r, float), Mb))
sel = RALL >= 0.5; ref = amp / RALL[sel] - Mb / (2 * math.pi * (RALL[sel] * 1e6) ** 2)
mk = float(np.max(np.abs((law[sel] - pt[sel]) / ref - 1))); RES["checks"]["K2ii_harness_SIS"] = dict(max_rel=mk, pass_=bool(mk < 0.01))
P(f"K2 (ii') harness deep-law ESD vs SIS (- M_b/2 term) on the joint grid, R >= 0.5 Mpc: max rel {mk:.1e} -> {'PASS' if mk < 0.01 else 'FAIL'}")

# ================= POST HOC (DEPARTURES.md D2; information only, never in the word): C6, the region's share counted once
# Rule 5 read with the neighbours inside r_ta in the region: their baryons stay points (the record's fix) and the charge
# they brought, X per galaxy baryon, joins the lens-centred layout, i.e. the lens's cold layout x (1 + f_in), f_in = the
# excess neighbour M_b inside r_ta over the lens's M_b (ISO1's inside-r_ta sum, per corner's mass inputs).
P(f"\n===== POST HOC C6 (D2; information only)  [{time.time() - T0:.0f} s]")
FIMF = NS["FIMF"]; SCn, MJn, NC = NS["SC"], NS["MJ"], NS["NCNT"]
def f_in(f, cm):
    dall = 0.0 if cm == "none" else 0.095; dimf = 0.0 if cm == "none" else FIMF[cm]; dnb = dall + 0.5 * dimf; out = []
    for ib, b in enumerate(BINS):
        lg = b["lmG_med"] + dall + b["fe"] * dimf; ins = SCn < NS["r_ta"](f, lg)
        out.append(float((NC[ib][ins] * MJn[None, :] * 10 ** dnb).sum()) / 10 ** lg)
    return out
def asm6(cl, clb, fin, nb, cF):
    out = []
    for ib, (c, cb) in enumerate(zip(cl, clb)):
        m = c["base"] + fin[ib] * (c["base"] - cb["base"])
        if nb == "a1": m = m + c["a1"]
        elif nb == "a2": m = m + c["a2"] + c["t1"]
        m = m + cF * c["host"]; out.append(m)
    return np.concatenate(out)
for f in FOOTS:
    fins = {cm: f_in(f, cm) for cm in ("none", "central", "top")}; RES["info"][f"C6_f_in|{f}"] = fins
    P(f"C6 [{f}] f_in per bin (central): {[round(x, 3) for x in fins['central']]}")
    for lay in ("C0", "C5r", "C5u", "C5s"):
        cc = VEC[("C0cc", f)] if lay == "C0" else VEC[(f"{lay}cc", f)]; ccb = VEC[("BARcc", f)]
        for how in ("LIN", "PAIR", "QNL"):
            red = (lambda v: qnl(reduce(v, "PAIR"), f)) if how == "QNL" else (lambda v: reduce(v, how))
            r = {"CENTRAL": grade(red(asm6(cc["central"], ccb["central"], fins["central"], "a1", 0.013)))}
            g3 = GIDX["G3M"]; best = None
            for cm in ("none", "top"):
                for a in ("a1", "a2"):
                    for cF in (0.005, 0.024):
                        v = red(asm6(cc[cm], ccb[cm], fins[cm], a, cF))
                        if best is None or v[g3].sum() > best[0]: best = (float(v[g3].sum()), v, dict(c=cm, a=a, cF=cF))
            r["FAVOURABLE"] = grade(best[1]); r["fav_choice"] = best[2]; r["word"] = word_of(r)
            RES["layouts"].setdefault(f"POSTHOC C6 on {lay}|{f}", {})[how] = r
            P(f"  [POSTHOC C6 on {lay}|{f}|{how}] CENTRAL: {line(r['CENTRAL'])}; FAVOURABLE p {r['FAVOURABLE']['p']:.2g} -> word {r['word']}")
save()

# ================= G11c scaled re-read for C5 and side facts for G10a / G13a
P(f"\n===== side rows  [{time.time() - T0:.0f} s]")
V3W = {"canonical": (1.129, 0.206), "alt": (1.035, 0.187)}
inn = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR0[i] <= 0.31])
for f in FOOTS:
    for sh in ("r", "u", "s"):
        ccx = VEC[(f"C5{sh}cc", f)]
        v5 = reduce(asm(ccx["central"], None, 0.013), "LIN"); v0 = reduce(asm(VEC[("C0cc", f)]["central"], None, 0.013), "LIN")
        w = 1 / np.diag(COV)[inn]; rat = float(np.sum(w * v5[inn] / v0[inn]) / np.sum(w)); A, s = V3W[f]; An = A / rat
        RES["info"][f"G11c_C5{sh}|{f}"] = dict(model_ratio=rat, A=An, sigma=s, pass_=bool(abs(An - 1) <= 2 * s))
        P(f"G11c [{f}] C5{sh}: model ratio at R <= 0.31 Mpc {rat:.4f}; V3W A {A} -> {An:.3f} +- {s} -> {'PASSES' if abs(An - 1) <= 2 * s else 'FAILS'}")
LAY.update(name="C0")
rset_min = min(node(f, "c", b["lmG_med"])["xset"] * NS["rM_Mpc"](10 ** b["lmG_med"], A0F[f]) for f in FOOTS for b in BINS) * 1e3
RES["info"]["Rset_min_kpc_lens_bins"] = rset_min; P(f"smallest R_set over the lens bins' medians: {rset_min:.1f} kpc (C5 adds nothing inside R_set)")
for f in FOOTS:
    p = node(f, "c", 13.0); rM = NS["rM_Mpc"](1e13, A0F[f]); rta13 = p["xta"] * rM; rta14 = rta13 * 10 ** (1 / 3)
    RES["info"][f"cluster_rta|{f}"] = dict(rta_Mpc_Mb1e13=rta13, rta_Mpc_Mb1e14_scaled=rta14)
    P(f"r_ta [{f}]: grid top M_b 1e13 -> {rta13:.2f} Mpc; scaled as M^(1/3) to M_b 1e14 -> {rta14:.2f} Mpc")
    for b in BINS:
        lgm = b["lmG_med"] + 0.095 + b["fe"] * 0.15; p = node(f, "c", lgm); rM = NS["rM_Mpc"](10 ** lgm, A0F[f])
        RES["info"].setdefault(f"rta_vs_a2rex|{f}", []).append(dict(node_rta=p["xta"] * rM, a2_rex=NS["rowv"](f, 0.3, 3, "x_ta", lgm) * rM))
    P(f"  [{f}] per bin node r_ta vs the a2 exclusion radius (RRG x_ta): " + "; ".join(f"{x['node_rta']:.3f}/{x['a2_rex']:.3f}" for x in RES["info"][f"rta_vs_a2rex|{f}"]))
P(f"\ndone [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
save()
