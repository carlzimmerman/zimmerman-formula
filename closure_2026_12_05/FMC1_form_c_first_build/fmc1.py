#!/usr/bin/env python3
"""FMC1 (FROZEN_CRITERIA.md, origin f0fd88247b): form C, first build. Part A: the action's limits (sympy). Part B: the
walls ledger. Part C: the barrier sorting test (retain iff the escape speed from R_3 to r_ta in the law's potential of
the baryons exceeds v_b = v*(0)) on SPARC (175), Lovisari 2015 groups (20) and X-COP (12), both footings.
  nice -n 17 python3 -I -B fmc1.py   -> fmc1.json / fmc1.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. The cold field is a field, never a particle.
Adopts nothing. No download."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import sympy as sp
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="FMC1", criteria="f0fd88247b", A={}, B={}, C={}, checks={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "fmc1.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "fmc1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

# ---------------- constants (SI; KRR1's G, Msun and Mpc)
G = 6.6743e-11; MS = 1.98847e30; MPC = 3.0857e22; KPC = MPC / 1e3; C = 2.99792458e8; AU = 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt"); X = 5.41
H0 = 67.4e3 / MPC; OM = 1 - 0.6847
def rM(Mb, a0): return math.sqrt(G * Mb * MS / a0)                                   # m
def vstar(a0): return a0 / (10 * (1 + X) * H0)                                         # m/s

# ---------------- KA-v*
VS = {f: vstar(A0[f]) for f in FOOTS}; okv = abs(VS["canonical"] / 1e3 - 668.5) <= 0.1 and abs(VS["alt"] / 1e3 - 807.9) <= 0.1
RES["checks"]["KA_vstar"] = dict(canonical_kms=VS["canonical"] / 1e3, alt_kms=VS["alt"] / 1e3, pass_=okv); ok_all &= okv
P(f"FMC1. KA-v*: v*(0) = {VS['canonical'] / 1e3:.2f} / {VS['alt'] / 1e3:.2f} km/s (JNT2 668.5 / 807.9) -> {'PASS' if okv else 'FAIL'}")

# ================= Part A: the action's limits (sympy)
y, yA, ab, vb, xx, t = sp.symbols("y A a_b v_b x t", positive=True)
S = y ** 2 / (1 + y ** 2); U = vb ** 2 / 2 * S.subs(y, yA / ab)
a1 = sp.simplify(U.subs(yA, 0)) == 0 and sp.simplify(sp.diff(U, yA).subs(yA, 0)) == 0
ser = sp.series(S - y ** 2, y, 0, 6).removeO(); a2 = sp.simplify(ser + y ** 4) == 0
Phi, Uf = sp.Function("Phi"), sp.Function("U"); xt = sp.Function("x")(t)
E = sp.diff(xt, t) ** 2 / 2 + Phi(xt) + Uf(xt)
dEdt = sp.diff(E, t).subs(sp.diff(xt, t, 2), -sp.diff(Phi(xt) + Uf(xt), xt)); a3 = sp.simplify(dEdt) == 0
gAU = G * MS / AU ** 2; aB = {f: A0[f] / 100 for f in FOOTS}; a4 = {f: 1 - (gAU / aB[f]) ** 2 / (1 + (gAU / aB[f]) ** 2) for f in FOOTS}
RES["A"] = dict(A1_FRW=dict(U0_and_slope_zero=bool(a1), word="PASSES" if a1 else "FAILS"),
                A2_linear=dict(S_minus_y2=str(ser), word="PASSES" if a2 else "FAILS"),
                A3_static=dict(energy_conserved=bool(a3), word="PASSES" if a3 else "FAILS"),
                A4_solar=dict(g_1AU=gAU, one_minus_S={f: a4[f] for f in FOOTS}, word="PASSES" if all(a4[f] <= 1e-6 for f in FOOTS) else "FAILS"))
P(f"Part A. A1 FRW: U(0) = 0 and dU/d|A|(0) = 0 -> {RES['A']['A1_FRW']['word']} (the law-clock is inert with I0 = 0; the background is P9's dust + GR + Lambda)")
P(f"  A2 linear: S(y) - y^2 = {ser} (O(y^4)), so U is second order about A = 0 -> {RES['A']['A2_linear']['word']}")
P(f"  A3 static: d/dt[v^2/2 + Phi + U] = 0 along a path (sympy) -> {RES['A']['A3_static']['word']}: a step U reflects every element with E below its top")
P(f"  A4 Solar System: g(1 AU) = {gAU:.3e} m/s^2; 1 - S = {a4['canonical']:.1e} / {a4['alt']:.1e} at a_b = a0/100 -> {RES['A']['A4_solar']['word']}")
ok_all &= a1 and a2 and a3

# ================= the law's potential and the layout
L = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LMG = L["LMG"]; FL = list(L["foots"]); VL = list(L["variants"]); IZ0 = int(np.argmin(np.abs(L["ZG"] - 0.0)))
def node(f, lg, iz=IZ0):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FL.index(f), VL.index("c")
    return {k: float(L[k][fi, vi, i, iz]) for k in ("xs", "xta", "xf", "xset", "mode", "rM")}
FB = {"mode0": 0, "xset_ge_xta": 0, "beyond_grid_top": 0}
def radii(f, Mb):
    if math.log10(Mb) > LMG[-1]: FB["beyond_grid_top"] += 1                         # DEPARTURES D7: nearest node is the grid's top (13.0)
    p = node(f, math.log10(Mb)); r = rM(Mb, A0[f]); rta = p["xta"] * r
    if int(round(p["mode"])) == 0: R3 = 0.535 * p["xf"] * r; FB["mode0"] += 1
    else: R3 = p["xset"] * r
    if R3 >= rta: R3 = rta / 2; FB["xset_ge_xta"] += 1
    return R3, rta
def g_law(gN, a0): return 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))
def dPhi(Mb, a0, r1, r2, n=4000):
    r = np.geomspace(r1, r2, n); g = g_law(G * Mb * MS / r ** 2, a0); return float(np.trapz(g * r, np.log(r)))
def vesc(f, Mb):
    R3, rta = radii(f, Mb); return math.sqrt(2 * dPhi(Mb, A0[f], R3, rta)), R3, rta

# KA-pot: deep-MOND closed form at 1e8 Msun over [R3, rta]; Newtonian closed form at a0 -> 0
R3k, rtak = radii("canonical", 1e8); dn = dPhi(1e8, A0["canonical"], R3k, rtak); vl2 = math.sqrt(G * 1e8 * MS * A0["canonical"])
gmin = G * 1e8 * MS / R3k ** 2 / A0["canonical"]
dN = dPhi(1e8, 1e-30, R3k, rtak); dN0 = G * 1e8 * MS * (1 / R3k - 1 / rtak)
okp = abs(dn / (vl2 * math.log(rtak / R3k)) - 1) <= 1e-3 and abs(dN / dN0 - 1) <= 1e-3          # as frozen
def I_exact(Mb, a0, r1, r2):                                                                      # the law's potential in closed form (information / arbiter)
    k = G * Mb * MS; F = lambda r: -math.sqrt(k + 4 * a0 * r * r) / r + 2 * math.sqrt(a0) * math.asinh(2 * math.sqrt(a0) * r / math.sqrt(k))
    return k / 2 * (1 / r1 - 1 / r2) + math.sqrt(k) / 2 * (F(r2) - F(r1))
ex = dn / I_exact(1e8, A0["canonical"], R3k, rtak)
RES["checks"]["KA_pot"] = dict(deepMOND_ratio=dn / (vl2 * math.log(rtak / R3k)), gN_over_a0_at_R3=gmin, newton_ratio=dN / dN0, exact_ratio=ex, pass_=bool(okp)); ok_all &= okp
P(f"KA-pot: numeric / deep-MOND closed form {dn / (vl2 * math.log(rtak / R3k)):.5f} (g_N/a0 at R_3 {gmin:.1e}); a0 -> 0: numeric / Newton {dN / dN0:.6f} -> {'PASS' if okp else 'FAIL'}"
  f"; information: numeric / exact closed form of the law {ex:.8f}")
# KA-node: ISO1's node() (exec'd from iso1_g11a.py's head) x KRR1's rM_Mpc against this lane's reading, at ISO1's z index
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.py"); src = open(ISO).read()
head = src[:src.index("# ---------------- KRR1's harness")]; NSI = {"__file__": ISO, "__name__": "iso1_head"}; exec(compile(head, ISO, "exec"), NSI)
lgk = 10.7308; pI = NSI["node"]("canonical", "c", lgk); rta_iso = pI["xta"] * math.sqrt(G * 10 ** lgk * MS / A0["canonical"]) / (1e6 * 3.0857e16)
pm = node("canonical", lgk, NSI["ZI"]); rta_me = pm["xta"] * rM(10 ** lgk, A0["canonical"]) / MPC
okn = abs(rta_me / rta_iso - 1) <= 1e-9; RES["checks"]["KA_node"] = dict(iso1=rta_iso, fmc1=rta_me, pass_=bool(okn)); ok_all &= okn
P(f"KA-node: r_ta at log M_b {lgk}, ISO1's node {rta_iso:.10f} Mpc vs this lane {rta_me:.10f} -> {'PASS' if okn else 'FAIL'}")

# ================= Part B: the walls ledger (W3 computed; the rest worded as frozen)
IJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
rho_c = 3 * H0 ** 2 / (8 * math.pi * G); rho_s = X / (1 + X) * 5.55 * OM * rho_c            # cold share at turnaround density (kg/m^3)
def rho_ph(Mb, a0, r):
    h = r * 1e-4; f = lambda rr: rr ** 2 * (g_law(G * Mb * MS / rr ** 2, a0) - G * Mb * MS / rr ** 2)
    return (f(r + h) - f(r - h)) / (2 * h) / (4 * math.pi * G * r ** 2)
W3 = {}
for f in FOOTS:
    rows = []
    for rw in IJ["checks"]["inside_rta"][f]:
        Mb = 10 ** rw["log_Mb"]; R3, rta = radii(f, Mb); rp = rho_ph(Mb, A0[f], R3); ratio = rho_s / rp * (VS[f] / C) ** 2 / 2
        rows.append(dict(bin=rw["bin"], log_Mb=rw["log_Mb"], R3_kpc=R3 / KPC, rho_ph=rp, rho_s=rho_s, ratio=ratio))
    W3[f] = dict(rows=rows, word="PAYABLE IN BUDGET (TRANSFER NOT COMPUTED)" if all(r["ratio"] <= 1e-3 for r in rows) else "NOT PAYABLE")
    P(f"Part B, W3 [{f}]: cost / standing energy = (rho_s / rho_ph)(v_b/c)^2/2 per B21 bin: " + ", ".join(f"{r['ratio']:.2e} (R_3 {r['R3_kpc']:.0f} kpc)" for r in rows) + f" -> {W3[f]['word']}")
RES["B"] = {
    "W1": dict(word="OPEN", why="the law is not limited by the cold share (by construction), but the law-clock's phantom charge has zero cosmic mean and must be compensated somewhere; E17 (NOGO1 door H5) graded a Gauss-neutral layer around each system (the exterior is 5-28 % of the law at 100 kpc); whether form C's dynamics place the compensation that close is not computed"),
    "W2": dict(word="BYPASSED BY CONSTRUCTION, conditional on W-C1", why="exclusion is by U, not by a stiffness; sigma keeps one stiffness (P9) everywhere"),
    "W3": W3, "W4": dict(word="NOT NEEDED", why="nothing converts; the kicked cold field carries the energy as its own motion"),
    "W-C1": dict(word="OPEN (decisive)", why="below the law-clock's Jeans length 1/mu_K (10 Mpc) the clock is not geodesic on the web; there the law and U would both be on (growth enhanced; the cold field expelled from the web); not computed"),
    "W-C2": dict(word="SHARED WITH FORM B", why="a single-stream scalar cannot multistream; the clusters' collisionless reading (Bullet) is the same open question as for form B's reference layout"),
    "W-C4": dict(word="STATED", why="a_b = a0/100 is one new choice; v_b reuses v*(0)")}
for k in ("W1", "W2", "W4", "W-C1", "W-C2", "W-C4"): P(f"  {k}: {RES['B'][k]['word']} -- {RES['B'][k]['why']}")

# ================= Part C: the barrier sorting test
def sparc(ups=0.5):
    out = []
    for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        if len(ln.rstrip("\n")) != 131: continue                                        # the 175 data rows (fixed width 131)
        c = ln.split()                                                                   # DEPARTURES D3: the byte table is offset in this file; columns by whitespace
        try: Lum = float(c[7]); MHI = float(c[13])
        except (ValueError, IndexError): continue
        if Lum > 0: out.append((c[0], (ups * Lum + 1.33 * MHI) * 1e9))
    return out
def groups(star=1.0):
    out = []
    for ln in open(os.path.join(DATA, "lovisari2015_groups.tsv")):
        if ln.startswith("#") or ln.startswith("name") or not ln.strip(): continue
        c = ln.rstrip("\n").split("\t"); out.append((c[0], float(c[8]) * 1e12 * star))
    return out
NOSTAR = []
def xcop(star_missing=1.0):                                    # DEPARTURES D2: 5 of 12 clusters have no stellar profile on disk
    from astropy.io import fits
    R5 = json.load(open(os.path.join(DATA, "xcop", "xcop_r500_ettori2019.json"))); out = []; beyond = []
    for nm, d in R5.items():
        if not os.path.isdir(os.path.join(DATA, "xcop", nm)): continue       # the 12 X-COP systems with profiles on disk (criteria section 4)
        fg = fits.open(os.path.join(DATA, "xcop", nm, f"{nm}_fgas_profile.fits"))[1].data
        r5 = 1.0; mg = float(np.exp(np.interp(np.log(r5), np.log(fg["RADIUS"]), np.log(fg["MGAS"]))))   # DEPARTURES D6: RADIUS is R/R500 (TUNIT1)
        msf = os.path.join(DATA, "xcop", nm, f"{nm}_mstar.fits")
        if os.path.exists(msf):
            ms = fits.open(msf)[1].data; mst = float(np.exp(np.interp(np.log(r5), np.log(ms["RADIUS"]), np.log(ms["MSTAR"]))))
            if r5 > ms["RADIUS"][-1]: beyond.append(nm + " (stars)")
            mb = mg + mst
        else:
            if nm not in NOSTAR: NOSTAR.append(nm)
            mb = mg * star_missing
        if r5 > fg["RADIUS"][-1]: beyond.append(nm + " (gas)")
        out.append((nm, mb))
    return out, beyond
SP_ = sparc(); GR_ = groups(); XC_, XB = xcop()
P(f"\nPart C. samples: SPARC {len(SP_)}, groups {len(GR_)}, X-COP {len(XC_)} (R500 beyond a profile's last radius, value held at the edge: {XB or 'none'}; "
  f"no stellar profile on disk, gas only (D2): {NOSTAR})"); RES["C"]["xcop_no_stellar_profile"] = list(NOSTAR)
LINES = {"galaxies": lambda fr: fr <= 0.05, "groups": lambda fr: 0.10 <= fr <= 0.90, "clusters": lambda fr: fr >= 0.80}
def sort(f, samples, vb):
    res = {}
    for cls, smp in samples.items():
        ve = [vesc(f, Mb)[0] for _, Mb in smp]; ret = [v > vb for v in ve]; fr = sum(ret) / len(ret)
        res[cls] = dict(n=len(smp), retained=int(sum(ret)), fraction=fr, word="CONSISTENT" if LINES[cls](fr) else "INCONSISTENT",
                        vesc_kms=[round(v / 1e3, 1) for v in ve], logMb_range=[round(math.log10(min(m for _, m in smp)), 2), round(math.log10(max(m for _, m in smp)), 2)])
    return res
SAMP = {"galaxies": SP_, "groups": GR_, "clusters": XC_}
for f in FOOTS:
    base = sort(f, SAMP, VS[f]); RES["C"][f] = dict(base=base)
    P(f"\n================ [{f}] v_b = v*(0) = {VS[f] / 1e3:.1f} km/s")
    for cls in SAMP:
        b = base[cls]; ve = np.array(b["vesc_kms"])
        P(f"  {cls:9s}: retained {b['retained']}/{b['n']} = {b['fraction']:.3f} -> {b['word']}; escape speed R_3 -> r_ta median {np.median(ve):.0f} km/s "
          f"(range {ve.min():.0f}-{ve.max():.0f}); log M_b {b['logMb_range']}")
    frag = {}
    for nm, smp in (("SPARC Upsilon 0.4", {"galaxies": sparc(0.4)}), ("SPARC Upsilon 0.6", {"galaxies": sparc(0.6)}), ("groups stars x1.3", {"groups": groups(1.3)}),
                    ("clusters stars x1.15 where missing (D2)", {"clusters": xcop(1.15)[0]})):
        r = sort(f, smp, VS[f]); cls = list(smp)[0]; frag[nm] = dict(fraction=r[cls]["fraction"], word=r[cls]["word"])
        P(f"  fragility {nm}: {cls} retained fraction {r[cls]['fraction']:.3f} -> {r[cls]['word']}")
    RES["C"][f]["fragility"] = frag
    cls_of = lambda k: "galaxies" if k.startswith("SPARC") else ("groups" if k.startswith("groups") else "clusters")
    fr_cls = sorted({cls_of(k) for k, v in frag.items() if v["word"] != base[cls_of(k)]["word"]})
    passing = [c for c in SAMP if base[c]["word"] == "CONSISTENT"]
    w = "ONE BARRIER SORTS ALL THREE" if len(passing) == 3 else ("ONE BARRIER SORTS " + (", ".join(passing).upper() if passing else "NONE"))
    if fr_cls: w += f" (FRAGILE: {', '.join(fr_cls)})"
    RES["C"][f]["word"] = w; P(f"  PART C WORD [{f}]: {w}")
    # twins
    up = sort(f, {"clusters": XC_}, 10 * VS[f]); dn = sort(f, {"galaxies": SP_}, VS[f] / 10)
    okt = up["clusters"]["word"] == "INCONSISTENT" and dn["galaxies"]["word"] == "INCONSISTENT"
    RES["checks"][f"twins|{f}"] = dict(T_up_clusters=up["clusters"]["fraction"], T_down_galaxies=dn["galaxies"]["fraction"], pass_=bool(okt)); ok_all &= okt
    P(f"  twins: T-up (v_b x 10) clusters retain {up['clusters']['fraction']:.3f} -> {up['clusters']['word']}; T-down (v_b / 10) galaxies retain {dn['galaxies']['fraction']:.3f} -> {dn['galaxies']['word']} -> {'PASS (both bite)' if okt else 'FAIL'}")
    # second route: scipy quad in SI for one member per class
    sr = []
    for cls, smp in SAMP.items():
        nm, Mb = smp[len(smp) // 2]; v1, R3, rta = vesc(f, Mb)
        I, _ = quad(lambda r: g_law(G * Mb * MS / r ** 2, A0[f]), R3, rta, limit=400, epsrel=1e-10); v2 = math.sqrt(2 * I)
        sr.append(dict(cls=cls, name=nm, grid=v1, quad=v2, rel=abs(v1 / v2 - 1)))
    oks = all(s["rel"] <= 1e-4 for s in sr); RES["checks"][f"second_route|{f}"] = dict(rows=sr, pass_=bool(oks)); ok_all &= oks
    P("  second route (scipy quad): " + "; ".join(f"{s['cls']} {s['name']} rel {s['rel']:.1e}" for s in sr) + f" -> {'PASS' if oks else 'FAIL'}")
RES["C"]["fallbacks"] = dict(FB); P(f"\nlayout fallbacks used (counted over every call): {FB}")
# INFORMATION (POST HOC, DEPARTURES D4): the window of v_b that would make all three class words CONSISTENT
for f in FOOTS:
    b_ = RES["C"][f]["base"]; vg = np.array(b_["galaxies"]["vesc_kms"]); vr = np.array(b_["groups"]["vesc_kms"]); vc = np.array(b_["clusters"]["vesc_kms"])
    lo = max(np.quantile(vg, 0.95), np.quantile(vr, 0.10)); hi = min(np.quantile(vc, 0.20), np.quantile(vr, 0.90))
    RES["C"][f]["info_window_kms"] = [float(lo), float(hi)] if lo < hi else None
    P(f"INFORMATION [{f}] (post hoc): v_b window where all three classes read CONSISTENT: "
      + (f"{lo:.0f}-{hi:.0f} km/s = {lo / (VS[f] / 1e3):.2f}-{hi / (VS[f] / 1e3):.2f} x v*(0)" if lo < hi else "empty"))
# W-C3 from Part C's galaxy class
for f in FOOTS:
    RES["B"].setdefault("W-C3", {})[f] = "PASSES BY CONSTRUCTION" if RES["C"][f]["base"]["galaxies"]["word"] == "CONSISTENT" else "OPEN"
P(f"W-C3 (Solar System, from the galaxy class): {RES['B']['W-C3']}")
RES["checks"]["all_pass"] = bool(ok_all)
for f in FOOTS:
    RES["words"][f] = dict(partA={k: v["word"] for k, v in RES["A"].items()}, W3=W3[f]["word"], partC=RES["C"][f]["word"])
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
