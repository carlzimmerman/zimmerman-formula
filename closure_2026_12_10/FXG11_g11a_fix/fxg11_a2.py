#!/usr/bin/env python3
"""FXG11 A2 (AMENDMENT_A2_CRITERIA.md, committed alone first): grade Model U (cold = Mph(min(x, x_ta)), the law
unscaled out to turnaround, not capped at X) and U + (a0) (inward-only redistribution of U's charge, no new number).
(1) G11a KRR (B21) W1 / W0 and raw K1000 D7 GRADE-S; (2) the global budget on CFG556's halo model; (3) G13a on ZN4's
chain (G-OUT-M3, G-MID-T3); (4) G10a / G10c rows inside x_ta; (5) bin 1. Reuses fxg11.py's prefix verbatim.
    nice -n 15 python3 -I -B fxg11_a2.py -> fxg11_a2.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, io, math, json, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = open(os.path.join(HERE, "fxg11.py")).read().replace('OUTTAG = "fxg11"', 'OUTTAG = "fxg11_a2"', 1)
CUT = SRC.index("# ======================================================================== ARM (b1)")
NSP = {"__file__": os.path.join(HERE, "fxg11.py"), "__name__": "fxg11_a2"}
sys.argv = [NSP["__file__"]]
exec(compile(SRC[:CUT], NSP["__file__"], "exec"), NSP)
np, P, save, RES, chk, minimize = (NSP[k] for k in ("np", "P", "save", "RES", "chk", "minimize"))
G, NS, LAY, asm, node, M3_base, lin, FOOTS, BINS, Linv, ALL, dB21, g_krr, gline, gsum, rM_of, NC, EDG, NE, E = (NSP[k] for k in (
    "G", "NS", "LAY", "asm", "node", "M3_base", "lin", "FOOTS", "BINS", "Linv", "ALL", "dB21", "g_krr", "gline", "gsum", "rM_of", "NC", "EDG", "NE", "E"))
shell_frac, C2MAX, lingroups, GROUPS = NSP["shell_frac"], NSP["C2MAX"], NSP["lingroups"], NSP["GROUPS"]
RES["A2"] = {}
def Mph(x): return np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5

# ---------------- the U patch
U2 = dict(mode=None)
def M3_A2(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if U2["mode"] is None or not str(sup).startswith("R6"): return M3_base(f, Mb, z, k, sup, mult, t1)
    p = node(f, "c", math.log10(Mb)); rM = rM_of(f, Mb); xta = p["xta"]; X = p["X"]; rta = xta * rM
    capX = U2.get("capX", False); m = U2.get("m")
    def M(r):
        x = np.asarray(r, float) / rM; c = Mph(np.minimum(x, xta))
        if capX: c = np.minimum(c, X)
        out = Mb * (1.0 + c)
        if m is not None:
            e = EDG * rta; out = out + Mb * X * sum(m[j] * shell_frac(r, e[j], e[j + 1]) for j in range(NE) if m[j] != 0.0)
        return out
    return M
NS["M3_formB"] = M3_A2
def bld(f, counts="W1", **u):
    LAY.update(name="C0", scale=1.0); U2.clear(); U2.update(mode=None); U2.update(u); NS["NCNT"] = NC[counts]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", "R6cX"); return lin(asm(cl, "a1", 0.013))
    finally:
        U2.clear(); U2.update(mode=None); NS["NCNT"] = NC["W1"]; NS["_cache"].clear()

# ---------------- raw K1000 (g11r1.py's RAW11 block, executed in its own namespace)
GS = open(os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation", "g11r1.py")).read()
RAWBLK = GS[GS.index("# ---------------- RAW11 data"):GS.index("# ======================================================================== 1. THE WALK")]
exec(compile(RAWBLK, "g11r1.py[RAW11 block]", "exec"), G)
G["load_raw"]("K1000"); dK, CK = G["RAW"]["K1000"]["DATA"]["D7_as_published"]; g_S = G["g_S"]

# ======================================================================== K0
P("\n===== K0")
REFK = {("W1", "canonical"): 199.1117588282, ("W1", "alt"): 195.8266541520, ("W0", "canonical"): 319.0076962026908, ("W0", "alt"): 316.8995892535}
REFR = {"canonical": 58.8261340458, "alt": 63.3682174101}
BASE = {}
for f in FOOTS:
    for ch in ("W1", "W0"):
        v = bld(f, ch); BASE[(ch, f)] = v; g = g_krr(v); rel = abs(g["chi2"] / REFK[(ch, f)] - 1)
        chk(f"K0_krr|{ch}|{f}", rel <= 1e-9, chi2=g["chi2"], rel=rel)
    g = g_S(BASE[("W1", f)], dK, CK); chk(f"K0_raw|W1|{f}", abs(g["chi2"] / REFR[f] - 1) <= 1e-6, chi2=g["chi2"])
save()

def cells(f, vW1, vW0, tag):
    o = {}
    for nm, v, gr in (("KRR W1 (registered)", vW1, "krr"), ("KRR W0", vW0, "krr"), ("raw K1000 D7 W1", vW1, "raw"), ("raw K1000 D7 W0", vW0, "raw")):
        if v is None: continue
        g = g_krr(v) if gr == "krr" else g_S(v, dK, CK); o[nm] = gsum(g)
        o[nm]["group_words"] = {k: ("PASSES" if g[k]["pass_"] else "FAILS") for k in GROUPS}
        P(f"  [{f}] {tag} | {nm}: {gline(g)} -> {'PASSES' if g['pass_'] else 'FAILS'}")
    return o

# ======================================================================== (1) G11a for U
P("\n===== (1) G11a, Model U")
VU = {}
for f in FOOTS:
    VU[("W1", f)] = bld(f, "W1", mode="U"); VU[("W0", f)] = bld(f, "W0", mode="U")
    RES["A2"][f"U|{f}"] = cells(f, VU[("W1", f)], VU[("W0", f)], "U")
    for ch in ("W1",):
        g0 = g_krr(BASE[(ch, f)])
        P(f"  [{f}] base {ch} for comparison: {gline(g0)}")
    vm = bld(f, "W1", mode="U", capX=True); gm = g_krr(vm)
    RES["A2"][f"MUTATE_capX|{f}"] = dict(chi2=gm["chi2"], bites=bool(abs(gm["chi2"] - RES["A2"][f"U|{f}"]["KRR W1 (registered)"]["chi2"]) > 1e-6))
    P(f"  [{f}] MUTATE U capped at X: chi2 {gm['chi2']:.2f} -> {'BITES' if RES['A2'][f'MUTATE_capX|{f}']['bites'] else 'DOES NOT BITE'}")
    save()

# ======================================================================== U + (a0): class minimum
P("\n===== (1b) G11a, U + (a0): inward-only redistribution of U's own charge (beta = 0)")
Dm = np.eye(NE) - np.eye(NE, k=-1)
for f in FOOTS:
    cols = []
    for j in range(NE):
        m = np.zeros(NE); m[j] = 1.0; cols.append(bld(f, "W1", mode="U", m=m) - VU[("W1", f)])
    m = np.zeros(NE); m[3] = 2.0; vl = bld(f, "W1", mode="U", m=m) - VU[("W1", f)]
    rel = float(np.max(np.abs(vl - 2 * cols[3])) / np.max(np.abs(cols[3]))); chk(f"A2_linearity|{f}", rel <= 1e-9, rel=rel)
    Ucol = np.array(cols).T; B = Ucol @ Dm; v0 = VU[("W1", f)]
    A_ = Linv @ B[ALL]; y = Linv @ (dB21[ALL] - v0[ALL])
    obj = lambda u: float(np.sum((y - A_ @ u) ** 2)); jac = lambda u: -2.0 * A_.T @ (y - A_ @ u)
    L = []
    for b in BINS:
        lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; p = node(f, "c", lgm)
        L.append(dict(X=p["X"], xta=p["xta"], c0=np.array([float(Mph(min(e, 1.0) * p["xta"])) / p["X"] for e in EDG])))
    bounds = []
    for i in range(NE):
        e = EDG[i + 1]
        bounds.append((0.0, 0.0) if e >= 1.0 - 1e-12 else (0.0, max(min(l["c0"][6] - l["c0"][i + 1] for l in L), 0.0)))
    cons = []
    for l in L:
        for i in range(NE):
            a = np.zeros(NE); a[i] = 1.0
            if i > 0: a[i - 1] = -1.0
            cons.append(dict(type="ineq", fun=lambda u, a=a, c=l["c0"][i + 1] - l["c0"][i]: float(a @ u + c), jac=lambda u, a=a: a))
    rng = np.random.default_rng(20261210); best = None
    for s0 in [np.zeros(NE)] + [rng.uniform(0, 1, NE) * np.array([bb[1] for bb in bounds]) for _ in range(20)]:
        r = minimize(obj, s0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons, options=dict(maxiter=1000, ftol=1e-12))
        u = np.clip(r.x, [bb[0] for bb in bounds], [bb[1] for bb in bounds]); feas = all(c["fun"](u) >= -1e-7 for c in cons)
        key = (0 if feas else 1, obj(u))
        if best is None or key < best[0]: best = (key, u, feas)
    u = best[1]; m3 = Dm @ u
    vW1 = bld(f, "W1", mode="U", m=m3); vW0 = bld(f, "W0", mode="U", m=m3)
    out = cells(f, vW1, vW0, "U + (a0) class minimiser")
    out["class_min_chi2"] = obj(u); out["u"] = u; out["feasible"] = best[2]
    P(f"  [{f}] U + (a0): class minimum chi2 {obj(u):.2f} (feasible {best[2]}); u {np.round(u, 3).tolist()}")
    RES["A2"][f"U+a0|{f}"] = out; save()

# ======================================================================== (2) the global budget
P("\n===== (2) global budget on CFG556's halo model")
S5 = os.path.join(REPO, "campaign_fresh_gravity", "CFG556_halo_model_matter_power", "cfg556_halo_model.py")
s5 = open(S5).read(); H5 = {"__file__": S5, "__name__": "cfg556_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s5[:s5.index("def U_std():")], S5, "exec"), H5)
W5, MTA, RHO, MM, h5 = H5["W_M"], H5["MTA"], H5["RHO_M"], H5["MM"], H5["h"]
for f in FOOTS:
    b1 = BINS[0]; lg1 = b1["lmG_med"] + 0.095 + b1["fe"] * NS["FIMF"]["central"]; p1 = node(f, "c", lg1); X = p1["X"]; xta1 = p1["xta"]
    node_chk = []
    for b in BINS:
        lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; pn = node(f, "c", lgm)
        node_chk.append(dict(lgMb=lgm, node_xta=pn["xta"], scaled_xta=xta1 * 10 ** (-(lgm - lg1) / 6)))
    P(f"  [{f}] x_ta: node vs M^(-1/6) scaling at the bins: " + ", ".join(f"{d['node_xta']:.2f}/{d['scaled_xta']:.2f}" for d in node_chk))
    Mb = (MTA / h5) / ((1 + 1 / 5.41) * X)
    fM = Mph(xta1 * (Mb / 10 ** lg1) ** (-1.0 / 6.0)) / X
    out = dict(X=X, xta1=xta1, node_check=node_chk)
    Mreg1 = (1 + 1 / 5.41) * X * 10 ** lg1 * h5                          # Msun/h, bin 1's region
    for tag, mmin in (("primary: M_ta >= bin 1's region", Mreg1), ("bracket: grid minimum", 0.0)):
        sel = MTA >= mmin
        F = float(np.sum(W5[sel] * MTA[sel]) / RHO); Ex = float(np.sum(W5[sel] * MTA[sel] * (fM[sel] - 1.0)) / RHO); A = 1.0 - F
        E1 = float(np.sum(W5[sel] * MTA[sel] * (1.0 - 1.0)) / RHO)
        word = "BUDGET INFEASIBLE" if Ex > A else "BUDGET FEASIBLE"
        out[tag] = dict(F_ta=F, E=Ex, A=A, D=(Ex / A if A > 0 else float("inf")), f_range=[float(fM[sel].min()), float(fM[sel].max())],
                        lgMb_range=[float(np.log10(Mb[sel].min())), float(np.log10(Mb[sel].max()))], word=word, MUTATE_f1_E=E1)
        P(f"  [{f}] {tag}: F_ta {F:.3f}, extra cold in regions E {Ex:+.3f} of the cosmic cold, outside A {A:+.3f} -> {word}; "
          f"f range {fM[sel].min():.2f}-{fM[sel].max():.2f} over log M_b {np.log10(Mb[sel].min()):.2f}-{np.log10(Mb[sel].max()):.2f}; MUTATE f=1: E {E1:.1e}")
    RES["A2"][f"budget|{f}"] = out
save()

# ======================================================================== (3) G13a on ZN4's chain
P("\n===== (3) G13a, ZN4 chain (G-OUT-M3, G-MID-T3), f* 0.034 direct, f* 0.0615 by the same relative lift")
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "JLS1_joint_lensing_phi_plus_psi"))
import jls1_core as JC
m13, info13 = JC.load_g13(); HKF = {"h0672": "canonical", "h0686": "alt"}
ZJ = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "ZN4_cluster_resolution", "zn4_results.json")))["runs"]
ZREF = {"h0672": 4.408133798721, "h0686": 4.073680705868}
for hk in m13.HK:
    f = HKF[hk]; Gg = m13.GLOB[hk]; Wm, Pz, S1 = Gg["Wm"], Gg["Pz"], Gg["S1"]; Ud = np.empty((len(m13.IDS), 8)); ratios = []
    for a, i in enumerate(m13.IDS):
        rw = info13[hk][a]; MB3 = Gg["MB3"][a]; Mbt = rw["Mb"]
        rM = math.sqrt(m13.G * Mbt * m13.MSUN / m13.A0[f]) / m13.MPC; xta = rw["rta"] / rM
        Mnew = MB3 + Mbt * m13.MSUN * Mph(np.minimum(m13.RG / rM, xta)); Mold = (1.0 + JC.CHG) * MB3
        z_, o_ = float(m13.zc[i]), float(m13.off[i])
        Ud[a] = m13.dsig_M(Mnew, o_, z_, hk) - m13.dsig_M(Mold, o_, z_, hk)
        ratios.append(float(Mph(xta)) / JC.CHG)
    rel = {}
    for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
        den = (Wm[:, jj] * Pz[:, jj]).sum(); rel[band] = float((Wm[:, jj] * Ud[:, jj]).sum() / den) / float((Wm[:, jj] * S1[:, jj]).sum() / den)
    out = dict(rel=rel, cold_ratio_U_over_record=[min(ratios), float(np.median(ratios)), max(ratios)], cells={})
    allpass = True
    for fs in ("0.034", "0.0615"):
        cc = ZJ[f"f* {fs}, gas +0.005"]["cells"][hk]
        zo = (cc["G-OUT-M3"]["meas"] - cc["G-OUT-M3"]["pred"] * (1 + rel["outer"])) / cc["G-OUT-M3"]["s"]
        zm = (cc["G-MID-T3"]["meas"] - cc["G-MID-T3"]["pred"] * (1 + rel["mid"])) / cc["G-MID-T3"]["s"]
        out["cells"][fs] = dict(Z_out=zo, Z_mid=zm, Z_out_record=cc["G-OUT-M3"]["Z"], Z_mid_record=cc["G-MID-T3"]["Z"])
        allpass &= abs(zo) <= 2 and abs(zm) <= 2
        P(f"  [{f} {hk}] f* {fs}: Z_out {cc['G-OUT-M3']['Z']:+.2f} -> {zo:+.2f}, Z_mid {cc['G-MID-T3']['Z']:+.2f} -> {zm:+.2f}")
    if hk in ZREF: chk(f"K0_G13a|{hk}", abs(m13.ZN4[hk]["G-OUT-M3"]["Z"] - ZREF[hk]) <= 1e-9, Z=m13.ZN4[hk]["G-OUT-M3"]["Z"])
    out["word"] = "PASSES" if allpass else "FAILS"
    out["direction"] = "past the needed lift (overshoot)" if rel["outer"] > (m13.ZN4[hk]["G-OUT-M3"]["meas"] / m13.ZN4[hk]["G-OUT-M3"]["pred"] - 1) + 2 * m13.ZN4[hk]["G-OUT-M3"]["s"] / m13.ZN4[hk]["G-OUT-M3"]["pred"] else ("toward the needed lift" if rel["outer"] > 0 else "away")
    P(f"  [{f} {hk}] outer lift {100 * rel['outer']:+.1f} %, mid {100 * rel['mid']:+.1f} %; U cold / record cold (min, median, max) {np.round(out['cold_ratio_U_over_record'], 2).tolist()} -> G13a {out['word']} ({out['direction']}); X-COP NOT EVALUABLE (cluster charge x {np.median(ratios):.2f})")
    RES["A2"][f"G13a|{f}"] = out
save()

# ======================================================================== (4) G10a / G10c rows
P("\n===== (4) SPARC G10a and HUD G10c rows: x_out against the node's x_ta")
L1P = os.path.join(REPO, "closure_2026_12_09", "LAW1_varying_law_search")
if L1P not in sys.path: sys.path.insert(0, L1P)
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import law1_core as L1
RGK = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LMG = RGK["LMG"]; FOOTL = list(RGK["foots"]); VI = list(RGK["variants"]).index("c")
for f in FOOTS:
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        r = L1.rows(f)
    a0 = L1.A0[f]; nu = r["nu"]; R = r["R"]; y = 1.0 / ((nu - 0.5) ** 2 - 0.25); gN = y * a0
    Mb = gN * R ** 2 / L1.G / L1.MSUN; rM = np.sqrt(L1.G * Mb * L1.MSUN / a0); x = R / rM
    i = np.abs(LMG[None, :] - np.log10(Mb)[:, None]).argmin(axis=1); xta = RGK["xta"][FOOTL.index(f), VI, i, 0]
    q = x / xta; nb = int(np.sum(q > 1.0))
    word = "UNCHANGED" if nb == 0 else "NOT EVALUABLE"
    RES["A2"][f"G10|{f}"] = dict(n_rows=len(q), n_beyond=nb, max_ratio_hud=float(q[r["hud"]].max()), max_ratio_sparc=float(q[r["sp"]].max()), word=word)
    P(f"  [{f}] rows {len(q)}: max x_out/x_ta HUD {q[r['hud']].max():.4f}, SPARC {q[r['sp']].max():.4f}; beyond x_ta {nb} -> {word}")
save()

# ======================================================================== (5) bin 1 and words
A1 = json.load(open(os.path.join(HERE, "fxg11_a1.json")))["A1"]
for f in FOOTS:
    v = A1[f"V3|{f}"]["(i) Mph(x_ta)/X"]["values"][0]; q1 = A1[f"V2|{f}"]["q >= 0"]["q"][0]
    RES["A2"][f"bin1|{f}"] = dict(U=v, demanded=1 + q1); P(f"  [{f}] bin 1: U gives {v:.3f} X against the demanded {1 + q1:.3f} X (not tuned)")
    W = {}
    for arm in ("U", "U+a0"):
        g11 = RES["A2"][f"{arm}|{f}"]["KRR W1 (registered)"]["row_pass"]; bud = RES["A2"][f"budget|{f}"]["primary: M_ta >= bin 1's region"]["word"]
        g10 = RES["A2"][f"G10|{f}"]["word"]; g13 = RES["A2"][f"G13a|{f}"]["word"]
        rows = [nm for nm, bad in (("G11a", not g11), ("budget / G14 mean", bud == "BUDGET INFEASIBLE"), ("G10a", g10 != "UNCHANGED")) if bad]
        W[arm] = dict(word=("U SURVIVES DATA" if not rows else "U EXCLUDED"), rows=rows, G11a="PASSES" if g11 else "FAILS", budget=bud, G10=g10, G13a=g13)
        P(f"  [{f}] OVERALL {arm}: {W[arm]['word']} {rows}")
    RES["A2"][f"words|{f}"] = W
P("A2 done. Information only; adopts nothing; changes no gate word.")
save()
