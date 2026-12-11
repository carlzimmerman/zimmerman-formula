#!/usr/bin/env python3
"""FXG11 (FROZEN_CRITERIA.md, committed alone first): routes to a G11a pass that keep the 10 passing gates.
  Harness: G11R1's (GLX1's prefix of ISO1's KRR1 build), chain W1, layout C0 (rule 6, R6cX), CENTRAL, a1, c_F 0.013,
  B21 data and covariance, KRR1 grade on the LIN reduction. The model is patched only through NS["M3_formB"].
  Arm (a): class A(beta) of non-static cold layouts (inward-only transport + infall excess), convex QP.
  Arm (b): hosted-contamination c_F scan.  Arm (c2): lensing slip keyed to each body's own Newtonian y.
    nice -n 15 python3 -I -B fxg11.py [MUTATE_TAG]   -> fxg11.json / fxg11.out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark
energy is a gravitating field component."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G11R1 = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation")
OUTTAG = "fxg11"
T0 = time.time(); LOG = []; RES = dict(lane="FXG11", checks={}, arm_a={}, arm_b={}, arm_c={}, mutate={}, info={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, OUTTAG + ".json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, OUTTAG + ".out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

# ---------------- G11R1's harness and graders: g11r1.py executed up to its RAW11 data block (no raw stack is read)
SRC = open(os.path.join(G11R1, "g11r1.py")).read()
CUT = SRC.index("# ---------------- RAW11 data")
G = {"__file__": os.path.join(G11R1, "g11r1.py"), "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [G["__file__"]]
exec(compile(SRC[:CUT], G["__file__"], "exec"), G); sys.argv = _a
NS, LAY, asm, reduce, node, CC = G["NS"], G["LAY"], G["asm"], G["reduce"], G["node"], G["CC"]
E = CC["E"]; M3_base = G["M3_base"]; NC = G["NC"]; g_krr = G["g_krr"]; gsum = G["gsum"]; gline = G["gline"]; lin = G["lin"]
shell_frac = G["shell_frac"]
GROUPS = list(NS["GROUPS"]); FOOTS = ("canonical", "alt"); BINS = NS["BINS"]; COVB = NS["COV"]; dB21 = NS["dvec"]
ALL = NS["ALLIDX"]; GIDX = NS["GIDX"]; NPT = len(ALL); C2MAX = float(CHI2.isf(0.01, NPT))
RR0 = CC["RR0"]
P(f"FXG11. Harness loaded (G11R1 prefix), KRR1 KA pass {NS['KA_OK']}; {NPT} graded points, line chi2 {C2MAX:.2f}  [{time.time() - T0:.0f} s]")
P("kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing; changes no gate word.")
MUT = sys.argv[1] if len(sys.argv) > 1 else ""
if MUT: OUTTAG = f"fxg11_MUTATE_{MUT}"; P(f"MUTATE run: {MUT}")

# ---------------- the patch (only through NS["M3_formB"])
EDG = np.array([0.12, 0.2, 0.3, 0.42, 0.6, 0.8, 1.0, 1.3, 1.7, 2.2, 3.0, 4.0]); NE = len(EDG) - 1     # x r_ta; NE shells
PATCH = dict(mode=None)
def rM_of(f, Mb): return NS["rM_Mpc"](Mb, NS["A0"][f])
def M3_fx(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    M0 = M3_base(f, Mb, z, k, sup, mult, t1)
    md = PATCH["mode"]
    if md is None or not str(sup).startswith("R6"): return M0
    p = node(f, "c", math.log10(Mb)); rM = rM_of(f, Mb); rta = p["xta"] * rM; X = p["X"]
    if md == "A":
        m = np.array(PATCH["m"], float); e = EDG * rta
        def M(r, M0=M0, m=m, e=e, amp=Mb * X):
            r = np.asarray(r, float); return M0(r) + amp * sum(m[j] * shell_frac(r, e[j], e[j + 1]) for j in range(NE) if m[j] != 0.0)
        return M
    if md == "S":
        eps, yc, unkeyed = PATCH["eps"], PATCH["yc"], PATCH.get("unkeyed", False)
        def M(r, M0=M0, rM=rM):
            r = np.asarray(r, float)
            S = np.ones_like(r) if unkeyed else 1.0 / (1.0 + ((rM / np.maximum(r, 1e-12)) ** 2 / yc) ** 2)
            return M0(r) * (1.0 + eps * S)
        return M
    raise KeyError(md)
NS["M3_formB"] = M3_fx

def build(f, cF=0.013, **patch):
    LAY.update(name="C0", scale=1.0); PATCH.clear(); PATCH.update(mode=None); PATCH.update(patch); NS["NCNT"] = NC["W1"]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", "R6cX")
        return cl, asm(cl, "a1", cF)
    finally:
        PATCH.clear(); PATCH.update(mode=None); NS["_cache"].clear()

# ---------------- the linear grade (chi2 on the 48 graded points, B21 covariance) and the G11c proxy
CA = COVB[np.ix_(ALL, ALL)]; LCH = np.linalg.cholesky(CA); Linv = np.linalg.inv(LCH)
GINV = {g: np.linalg.inv(COVB[np.ix_(ix, ix)]) for g, ix in GIDX.items()}
def chi2_of(m): r = dB21[ALL] - m[ALL]; return float(r @ np.linalg.solve(CA, r))
def lingroups(m):
    out = {}
    for g, ix in GIDX.items():
        mm = m[ix]; w = mm @ GINV[g] @ mm; out[g] = (float(mm @ GINV[g] @ dB21[ix] / w), float(1 / math.sqrt(w)))
    return out
NR = len(RR0)
RPT = np.tile(RR0, 4)                                            # LIN vector: 4 bins x 15 radii
G11C_IDX = np.array([i for i in ALL if RPT[i] <= 0.31]); WD = 1.0 / np.diag(COVB)[G11C_IDX]
A_REC = {"canonical": (1.129, 0.206), "alt": (1.035, 0.187)}
def g11c(m_old, m_new, f):
    a, s = A_REC[f]; An = a * float(WD @ m_old[G11C_IDX]) / float(WD @ m_new[G11C_IDX])
    return dict(A_new=An, sigma=s, nsig=(An - 1) / s, keeps=bool(abs(An - 1) <= 2 * s))

# ======================================================================== K0
P("\n===== K0 (zero member = G11R1 W1 / ISO1)")
REF = {"canonical": 199.1117588282, "alt": 195.8266541520}
BASE = {}; CL0 = {}
for f in FOOTS:
    cl, v = build(f); CL0[f] = cl; BASE[f] = v; g = g_krr(lin(v)); rel = abs(g["chi2"] / REF[f] - 1)
    chk(f"K0|{f}", rel <= 1e-9, chi2=g["chi2"], ref=REF[f], rel=rel); P(f"  [{f}] base: {gline(g)}")
    RES["info"][f"base|{f}"] = gsum(g)
save()

# ======================================================================== ARM (b1): c_F scan
P("\n===== ARM (b1) hosted contamination: smallest c_F in [0, 0.5] at which G11a passes")
CFS = np.round(np.arange(0.0, 0.5005, 0.001), 3)
for f in FOOTS:
    cl = CL0[f]; first = None; best = None
    for cF in CFS:
        m = lin(asm(cl, "a1", float(cF))); g = g_krr(m)
        if best is None or g["chi2"] < best[1]: best = (float(cF), g["chi2"])
        if g["pass_"] and first is None: first = (float(cF), g, m)
    if first is None:
        word = "NO c_F"; P(f"  [{f}] no c_F in [0, 0.5] passes; chi2 minimum {best[1]:.2f} at c_F {best[0]:.3f} -> {word}")
        RES["arm_b"][f] = dict(word=word, chi2_min=best[1], cF_at_min=best[0])
    else:
        cF, g, m = first; gc = g11c(lin(BASE[f]), m, f)
        word = "DATA ROUTE" if cF <= 0.024 else f"OUTSIDE BRACKET (c_F* = {cF:.3f})"
        P(f"  [{f}] c_F* = {cF:.3f}: {gline(g)} | G11c A {gc['A_new']:.3f} ({gc['nsig']:+.2f} s) -> {word}")
        RES["arm_b"][f] = dict(word=word, cF_star=cF, grade=gsum(g), G11c=gc, chi2_min=best[1], cF_at_min=best[0])
    for cF in (0.005, 0.013, 0.024, 0.05, 0.1, 0.2):
        g = g_krr(lin(asm(cl, "a1", cF))); RES["arm_b"][f][f"cF={cF}"] = gsum(g); P(f"    c_F {cF:.3f}: {gline(g)}")
save()

# ======================================================================== ARM (a): class A(beta)
P("\n===== ARM (a) non-static cold layouts A(beta): unit shell responses")
BETA = (9 * math.pi ** 2 / 16) * (0.6 * (3 * math.pi / 4) ** (2 / 3)) / (9 * math.pi ** 2 / 16 - 1) - 1
BEFF = (1 + 1 / 5.41) * BETA
P(f"  beta (EdS spherical-collapse infall excess, point seed) = {BETA:.6f}; light-reading budget (1 + 1/5.41) beta = {BEFF:.6f} X")
RES["arm_a"]["beta"] = BETA; RES["arm_a"]["beta_eff"] = BEFF
LENS = {}
for f in FOOTS:
    L = []
    for b in BINS:
        lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; Mb = 10 ** lgm; p = node(f, "c", lgm); rM = rM_of(f, Mb)
        c0 = np.array([float(E.M3(p, e * p["xta"])) / p["X"] for e in EDG])
        L.append(dict(lgMb=lgm, rta=p["xta"] * rM, Rset=p["xset"] * rM, X=p["X"], mode=p["mode"], c0=c0))
    LENS[f] = L
    for i, l in enumerate(L):
        P(f"  [{f}] bin {i + 1}: log M_b {l['lgMb']:.3f}, r_ta {l['rta']:.3f} Mpc, R_set {l['Rset'] * 1e3:.1f} kpc (= {l['Rset'] / l['rta']:.3f} r_ta), X {l['X']:.2f}, mode {l['mode']:.0f}; c0 at edges {np.round(l['c0'], 3).tolist()}")
    chk(f"Rset_inside_first_edge|{f}", all(l["Rset"] <= EDG[0] * l["rta"] for l in L), ratios=[l["Rset"] / l["rta"] for l in L])
RES["arm_a"]["lens"] = LENS
U = {}
for f in FOOTS:
    v0 = BASE[f]; cols = []
    for j in range(NE):
        m = np.zeros(NE); m[j] = 1.0; cols.append(build(f, mode="A", m=m)[1] - v0)
    m = np.zeros(NE); m[6] = 2.0; vl = build(f, mode="A", m=m)[1] - v0
    rel = float(np.max(np.abs(vl - 2 * cols[6])) / np.max(np.abs(cols[6]))); chk(f"linearity_A|{f}", rel <= 1e-9, rel=rel)
    U[f] = np.array([lin(c) for c in cols]).T                       # (60, NE): per unit shell mass m_j (units X M_b)
    P(f"  [{f}] {NE} shell responses done  [{time.time() - T0:.0f} s]")
save()

# u (enclosed change at edges 1..NE) -> shell masses m = D u, m_j = u_j - u_{j-1}, u_0 = 0
Dm = np.eye(NE) - np.eye(NE, k=-1)
def qp(f, beta_eff, inward=True, density=True, groups=False, data=None, seeds=20):
    d = dB21 if data is None else data
    v0 = lin(BASE[f]); B = U[f] @ Dm                                   # model = v0 + B u
    A_ = Linv @ B[ALL]; y = Linv @ (d[ALL] - v0[ALL])
    obj = lambda u: float(np.sum((y - A_ @ u) ** 2)); jac = lambda u: -2.0 * A_.T @ (y - A_ @ u)
    cons = []; bounds = []
    for i in range(NE):
        e = EDG[i + 1]; lo = 0.0 if inward else None
        if beta_eff is None: hi = None
        else: hi = (beta_eff if e >= 1.0 - 1e-12 else max(min(1 - l["c0"][i + 1] for l in LENS[f]) + beta_eff, 0.0))
        bounds.append((lo, hi))
    if density:
        for l in LENS[f]:
            c0 = l["c0"]
            for i in range(NE):                 # c0(e_{i+1}) + u_i >= c0(e_i) + u_{i-1}
                a = np.zeros(NE); a[i] = 1.0
                if i > 0: a[i - 1] = -1.0
                cons.append(dict(type="ineq", fun=lambda u, a=a, c=c0[i + 1] - c0[i]: float(a @ u + c), jac=lambda u, a=a, c=0: a))
    if groups:
        def gc(u, g, s):
            lg = lingroups(v0 + B @ u)[g]; return 2 * lg[1] - s * (lg[0] - 1)
        for g in GROUPS:
            cons.append(dict(type="ineq", fun=lambda u, g=g: gc(u, g, +1))); cons.append(dict(type="ineq", fun=lambda u, g=g: gc(u, g, -1)))
        cons.append(dict(type="ineq", fun=lambda u: C2MAX - obj(u)))
    rng = np.random.default_rng(20261210); best = None
    hi_s = np.array([b[1] if b[1] is not None else 1.0 for b in bounds])
    starts = [np.zeros(NE)] + [rng.uniform(0, 1, NE) * hi_s for _ in range(seeds)]
    for s0 in starts:
        try:
            r = minimize(obj, s0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons, options=dict(maxiter=1000, ftol=1e-12))
        except Exception:
            continue
        u = r.x
        for i, (lo, hi) in enumerate(bounds):
            if lo is not None: u[i] = max(u[i], lo)
            if hi is not None: u[i] = min(u[i], hi)
        feas = all(c["fun"](u) >= -1e-7 for c in cons)
        key = (0 if feas else 1, obj(u))
        if best is None or key < best[0]: best = (key, u.copy(), feas)
    return dict(u=best[1], feasible=best[2], chi2_lin=obj(best[1]), model=v0 + B @ best[1])

# ---------------- K1 (a): plant a feasible u*, recover it
P("\n===== K1 (a) planted member")
for f in FOOTS:
    ustar = np.where(EDG[1:] >= 1.0, 0.15, 0.0); m = Dm @ ustar
    dpl = lin(build(f, mode="A", m=m)[1])
    r = qp(f, BEFF, data=dpl, seeds=5)
    chk(f"K1_A_recover|{f}", r["chi2_lin"] <= 1e-6 and float(np.max(np.abs(r["u"] - ustar))) <= 1e-4, chi2=r["chi2_lin"], maxdev=float(np.max(np.abs(r["u"] - ustar))))
save()

P("\n===== ARM (a) class minima and words")
for f in FOOTS:
    RA = {}; v0 = lin(BASE[f])
    for tag, be, inw, den in (("A(0.2958) primary", BEFF, True, True), ("A(1.0) bracket", (1 + 1 / 5.41) * 1.0, True, True),
                              ("A(inf) bracket", None, True, True), ("MUTATE: any sign, no density, no budget", None, False, False)):
        r = qp(f, be, inward=inw, density=den)
        m3 = Dm @ r["u"]; vfull = build(f, mode="A", m=m3)[1]; mf = lin(vfull); g = g_krr(mf)
        dl = abs(g["chi2"] - r["chi2_lin"]) / max(r["chi2_lin"], 1.0)
        out = dict(u=r["u"], shell_m=m3, feasible=r["feasible"], chi2_class_min=r["chi2_lin"], regrade=gsum(g), lin_vs_full_rel=dl,
                   G11c=g11c(v0, mf, f), added_beyond_rta_over_X=float(r["u"][-1]))
        P(f"  [{f}] {tag}: class min chi2 {r['chi2_lin']:.2f} (feasible {r['feasible']}); u at edges {np.round(r['u'], 3).tolist()}")
        P(f"      full regrade: {gline(g)} | G11c A {out['G11c']['A_new']:.3f} ({out['G11c']['nsig']:+.2f} s)")
        if r["chi2_lin"] <= C2MAX and tag != "MUTATE: any sign, no density, no budget":
            rg = qp(f, be, inward=inw, density=den, groups=True)
            m3 = Dm @ rg["u"]; mf = lin(build(f, mode="A", m=m3)[1]); g2 = g_krr(mf)
            out["group_search"] = dict(u=rg["u"], feasible=rg["feasible"], regrade=gsum(g2), G11c=g11c(v0, mf, f))
            P(f"      group search: feasible {rg['feasible']}: {gline(g2)}")
        RA[tag] = out; save()
    pr = RA["A(0.2958) primary"]
    passes = pr["regrade"]["row_pass"] or (pr.get("group_search", {}).get("regrade", {}).get("row_pass", False))
    if pr["chi2_class_min"] > C2MAX and not passes: word = "CLASS CLOSED"
    elif passes:
        gcx = (pr.get("group_search") or pr)["G11c"]; word = "ROUTE FOUND" if gcx["keeps"] else "PASSES, BREAKS G11c"
    else: word = "CLASS CLOSED"
    RA["word"] = word; RES["arm_a"][f] = RA
    mbites = RA["MUTATE: any sign, no density, no budget"]["chi2_class_min"] < pr["chi2_class_min"] - 1e-6
    RES["mutate"][f"A_drop_constraints|{f}"] = dict(bites=bool(mbites), chi2=RA["MUTATE: any sign, no density, no budget"]["chi2_class_min"])
    P(f"  [{f}] ARM (a) WORD: {word}; MUTATE (constraints dropped) {'BITES' if mbites else 'DOES NOT BITE'}")
save()

# ---------------- G13a beside (information; G13a FAILS today and is not a keep-gate)
P("\n===== G13a beside for the arm (a) primary minimiser")
try:
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "JLS1_joint_lensing_phi_plus_psi"))
    import jls1_core as JC
    m13, info13 = JC.load_g13(); HK_OF = JC.HK_OF
    for f in FOOTS:
        hk = HK_OF[f]; Gg = m13.GLOB[hk]; Wm, Pz, S1 = Gg["Wm"], Gg["Pz"], Gg["S1"]; m3 = RES["arm_a"][f]["A(0.2958) primary"]["shell_m"]
        Uc = np.empty((len(m13.IDS), 8)); xs_used = []
        for ia, i in enumerate(m13.IDS):
            rw = info13[hk][ia]; lg = math.log10(rw["Mb"]); X = node(f, "c", lg)["X"]; xs_used.append(X); e = EDG * rw["rta"]
            dM = rw["Mb"] * X * m13.MSUN * sum(m3[k] * shell_frac(m13.RG, e[k], e[k + 1]) for k in range(NE))
            Uc[ia] = m13.dsig_M(dM, float(m13.off[i]), float(m13.zc[i]), hk) if np.any(dM) else 0.0
        jj = [6, 7]; den = (Wm[:, jj] * Pz[:, jj]).sum(); o_rel = float((Wm[:, jj] * Uc[:, jj]).sum() / den) / float((Wm[:, jj] * S1[:, jj]).sum() / den)
        jm = [3, 4, 5]; denm = (Wm[:, jm] * Pz[:, jm]).sum(); m_rel = float((Wm[:, jm] * Uc[:, jm]).sum() / denm) / float((Wm[:, jm] * S1[:, jm]).sum() / denm)
        zo, zm = G["Zof"](hk, o_rel, m_rel) if "Zof" in G else (None, None)
        c = m13.ZN4[hk]["G-OUT-M3"]; zo = (c["meas"] - c["pred"] * (1 + o_rel)) / c["s"]; cm = m13.ZN4[hk]["G-MID-T3"]; zm = (cm["meas"] - cm["pred"] * (1 + m_rel)) / cm["s"]
        RES["arm_a"][f]["G13a_beside"] = dict(outer_rel=o_rel, mid_rel=m_rel, Z_out=zo, Z_mid=zm, X_range=[min(xs_used), max(xs_used)])
        P(f"  [{f}] G13a with the primary minimiser: outer +{100 * o_rel:.1f} %, mid +{100 * m_rel:.1f} %; Z_out {zo:+.2f}, Z_mid {zm:+.2f} (record +4.41 / +4.07)")
except Exception as ex:
    RES["info"]["G13a_beside_error"] = repr(ex); P(f"  G13a beside NOT COMPUTED: {ex!r}")
save()

# ======================================================================== ARM (c2): lens-keyed lensing slip
P("\n===== ARM (c2) lensing slip keyed to each body's own Newtonian y: M_L = M (1 + eps S(y / y_c)), S = 1/(1 + u^2)")
YCS = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3); EPS = np.round(np.arange(0.0, 20.0001, 0.01), 2)
for f in FOOTS:
    v0 = lin(BASE[f]); RC = {}; anyroute = None; anypass = None
    for yc in YCS:
        v1 = lin(build(f, mode="S", eps=1.0, yc=yc, unkeyed=(MUT == "slip_unkeyed"))[1]) - v0
        if yc == 1e-4:
            v2 = lin(build(f, mode="S", eps=2.0, yc=yc, unkeyed=(MUT == "slip_unkeyed"))[1]) - v0
            rel = float(np.max(np.abs(v2 - 2 * v1)) / np.max(np.abs(v1))); chk(f"linearity_S|{f}", rel <= 1e-9, rel=rel)
            dpl = v0 + 1.0 * v1; a_ = Linv @ v1[ALL]; y_ = Linv @ (dpl[ALL] - v0[ALL]); ek = float(a_ @ y_ / (a_ @ a_))
            chk(f"K1_S_recover|{f}", abs(ek - 1.0) <= 1e-6, eps=ek)
        a_ = Linv @ v1[ALL]; y_ = Linv @ (dB21[ALL] - v0[ALL]); e_ls = max(float(a_ @ y_ / (a_ @ a_)), 0.0)
        m = v0 + e_ls * v1; g = g_krr(m)
        firstp = None
        for e in EPS:
            mm = v0 + e * v1; lg = lingroups(mm)
            if chi2_of(mm) <= C2MAX and all(abs(lg[k][0] - 1) <= 2 * lg[k][1] for k in GROUPS):
                gg = g_krr(mm)
                if gg["pass_"]: firstp = (float(e), gg, mm); break
        o = dict(eps_ls=e_ls, at_eps_ls=gsum(g), G11c_at_eps_ls=g11c(v0, m, f))
        P(f"  [{f}] y_c {yc:.0e}: eps_ls {e_ls:.3f}: {gline(g)} | G11c A {o['G11c_at_eps_ls']['A_new']:.3f} ({o['G11c_at_eps_ls']['nsig']:+.2f} s)")
        if firstp:
            e, gg, mm = firstp; gc = g11c(v0, mm, f); o.update(first_pass_eps=e, first_pass=gsum(gg), G11c_first_pass=gc)
            P(f"      first passing eps {e:.2f}: {gline(gg)} | G11c A {gc['A_new']:.3f} ({gc['nsig']:+.2f} s) {'keeps' if gc['keeps'] else 'BREAKS'}")
            anypass = anypass or (yc, e)
            if gc["keeps"] and anyroute is None: anyroute = (yc, e)
        RC[f"yc={yc:.0e}"] = o; save()
    word = "ROUTE FOUND" if anyroute else ("PASSES, BREAKS G11c" if anypass else "DOES NOT PASS")
    RC["word"] = word; RC["route"] = anyroute; RES["arm_c"][f] = RC
    P(f"  [{f}] ARM (c2) WORD: {word}" + (f" (y_c {anyroute[0]:.0e}, eps {anyroute[1]:.2f}; CMB lensing and G13a NOT EVALUABLE)" if anyroute else ""))
save()
P(f"\ndone [{time.time() - T0:.0f} s]. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED.")
save()
