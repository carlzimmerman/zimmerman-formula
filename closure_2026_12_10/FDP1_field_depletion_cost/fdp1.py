#!/usr/bin/env python3
"""FDP1 (FROZEN_CRITERIA.md, committed alone first): (1) Model U's budget re-derived (K0 = FXG11 A2's cell) and run in
redshift; (3b) CMB lensing G-H5c / G-H5a on CTS1 A1's harness (GL1 limber_n, n = 4) with the depleted field; (3c) G-H6;
(3d) the late-window ends with the depletion multiplied in. The depleted field: U's extra inside r_ta, compensated by a
uniform shell r_ta..R_d. Record harnesses exec'd read-only; nothing of theirs is written.
    OMP_NUM_THREADS=1 nice -n 15 python3 -B fdp1.py            -> fdp1.json / fdp1.out
    OMP_NUM_THREADS=1 nice -n 15 python3 -B fdp1.py --mutate   -> fdp1_MUTATE.json / .out (no compensating shell)
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, io, json, math, contextlib, resource, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import sici, spherical_jn
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "fdp1_MUTATE" if MUT else "fdp1"; OUT = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="FDP1", tag=TAG, criteria="d8fe4b59a8", note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.",
           checks={}, budget={}, lensing={}, GH6={}, window={}, words={})
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")
def Mph(x): return np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5
FOOTS = ("canonical", "alt"); SHARE = 5.41; CF = SHARE / (1 + SHARE)

P(f"FDP1 {'MUTATE (no compensating shell) ' if MUT else ''}-- criteria d8fe4b59a8. Information only; adopts nothing; changes no gate word.")

# ======================================================================== CFG556 halo model, read-only
S5 = os.path.join(REPO, "campaign_fresh_gravity", "CFG556_halo_model_matter_power", "cfg556_halo_model.py")
s5 = open(S5).read(); H5 = {"__file__": S5, "__name__": "cfg556_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s5[:s5.index("def U_std():")], S5, "exec"), H5)
W5, MTA, RHO, MM, h5, LM, SIG, KK, PL, HB, DTA, Om = (H5[k] for k in ("W_M", "MTA", "RHO_M", "MM", "h", "LM", "SIG", "KK", "PL", "HB", "DTA", "Om"))
DLM = H5["DLM"]; DC = H5["DC"]; dlns = H5["dlns"]; U_of, rgrid, M_L = H5["U_of"], H5["rgrid"], H5["M_L"]
A10, a10, B10, b10, C10, c10 = (H5[k] for k in ("A10", "a10", "B10", "b10", "C10", "c10"))
RTA = np.array([hb["rta"] for hb in HB])                                   # comoving Mpc/h
A2 = json.load(open(os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix", "fxg11_a2.json")))["A2"]
P(f"CFG556: Tinker08 mass function (z 0 parameters), Tinker10 bias, NFW c(M) = 10.14 (M/2e12)^-0.081, M_ta at Delta_ta {DTA} "
  f"(the mean inside r_ta), grid log M 8-16 ({len(MM)}), Om {Om:.5f}, h {h5}")

def growth(z):
    a = 1 / (1 + z); E = lambda a: math.sqrt(Om / a ** 3 + 1 - Om)
    I = lambda a: quad(lambda x: 1 / (x * E(x)) ** 3, 0, a, epsabs=0, epsrel=1e-11)[0]
    return E(a) * I(a) / (E(1.0) * I(1.0))
def mf(z):
    """Tinker08 weights and Tinker10 bias at sigma D(z) (CFG556's formulas, parameters at z 0)."""
    s = SIG * growth(z)
    fT = 0.186 * ((s / 2.57) ** -1.47 + 1) * np.exp(-1.19 / s ** 2)
    W = fT * RHO / MM * (-dlns) * DLM
    nu = DC / s; b = 1 - A10 * nu ** a10 / (nu ** a10 + DC ** a10) + B10 * nu ** b10 + C10 * nu ** c10
    return W, b
chk("K_mf_z0", np.max(np.abs(mf(0.0)[0] / W5 - 1)) < 1e-12, max_rel=float(np.max(np.abs(mf(0.0)[0] / W5 - 1))))

# ======================================================================== (1) the budget
P("\n===== (1) the budget")
FOOT = {}
for f in FOOTS:
    b = A2[f"budget|{f}"]; X, xta1 = b["X"], b["xta1"]; lg1 = b["node_check"][0]["lgMb"]
    Mb = (MTA / h5) / ((1 + 1 / SHARE) * X); Mreg1 = (1 + 1 / SHARE) * X * 10 ** lg1 * h5
    FOOT[f] = dict(X=X, xta1=xta1, lg1=lg1, Mb=Mb, Mmin=Mreg1)
    # K0: FXG11 A2's own cell (z 0.3 node on the z 0 mass function)
    sel = MTA >= Mreg1; fM = Mph(xta1 * (Mb / 10 ** lg1) ** (-1 / 6)) / X
    F = float(np.sum(W5[sel] * MTA[sel]) / RHO); E = float(np.sum(W5[sel] * MTA[sel] * (fM[sel] - 1)) / RHO); A = 1 - F
    ref = b["primary: M_ta >= bin 1's region"]
    rel = max(abs(E / ref["E"] - 1), abs(A / ref["A"] - 1), abs((E / A) / ref["D"] - 1))
    chk(f"K0_budget|{f}", rel <= 1e-9, E=E, A=A, D=E / A, rel=rel)
    # audit
    pos = float(np.sum((W5 * MTA * np.clip(fM - 1, 0, None))[sel]) / RHO); neg = float(np.sum((W5 * MTA * np.clip(fM - 1, None, 0))[sel]) / RHO)
    fcross = float(10 ** np.interp(0.0, -(fM[sel] - 1), np.log10(Mb[sel]))) if np.any(fM[sel] < 1) else None
    selg = np.ones_like(sel)
    aud = dict(F_ta=F, vol_frac=F / DTA, F_ta_grid_min=float(np.sum(W5 * MTA) / RHO), vol_frac_grid_min=float(np.sum(W5 * MTA) / RHO / DTA),
               f_range=[float(fM[sel].min()), float(fM[sel].max())], E_from_f_gt_1=pos, E_from_f_lt_1=neg, Mb_where_f_is_1=fcross,
               F_ta_from_Mb_ge_1e13=float(np.sum((W5 * MTA)[sel & (Mb >= 1e13)]) / RHO))
    RES["budget"][f"K0|{f}"] = dict(E=E, A=A, D=E / A, audit=aud)
    P(f"  [{f}] K0 cell: E {E:.4f}, A {A:.4f}, D {E / A:.4f}. Audit: region volume fraction {F / DTA:.4f} (grid min {aud['vol_frac_grid_min']:.4f}, "
      f"F_ta there {aud['F_ta_grid_min']:.3f} > 1: turnaround regions overlap); f {aud['f_range'][0]:.2f}-{aud['f_range'][1]:.2f}; "
      f"E = {pos:+.4f} (f > 1) {neg:+.4f} (f < 1, regions above M_b {fcross:.2e} Msun lose charge)")

ZS = [0.0, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
def budget_z(f, z, dta_fac=1.0):
    d = FOOT[f]; W, b = mf(z); sel = MTA >= d["Mmin"]
    xta = d["xta1"] * (d["Mb"] / 10 ** d["lg1"]) ** (-1 / 6) * 1.3 / (1 + z) * dta_fac
    fM = Mph(xta) / d["X"]
    F = float(np.sum(W[sel] * MTA[sel]) / RHO); E = float(np.sum(W[sel] * MTA[sel] * (fM[sel] - 1)) / RHO); A = 1 - F
    return dict(z=z, F_ta=F, E=E, A=A, D=E / A, rho_f=A / (1 - F / DTA), fM=fM, sel=sel, W=W, b=b)
for f in FOOTS:
    rows = {}; P(f"  [{f}] z scan (x_ta ~ 1.3/(1+z); Tinker at sigma D(z)): z: E / A / D")
    for z in ZS:
        r = budget_z(f, z); rows[f"{z:g}"] = {k: r[k] for k in ("z", "F_ta", "E", "A", "D", "rho_f")}
        P(f"     z {z:4.2f}: F_ta {r['F_ta']:.4f}  E {r['E']:+.4f}  A {r['A']:.4f}  D {r['D']:+.4f}")
    zx = brentq(lambda z: budget_z(f, z)["E"], 0.0, 6.0, xtol=1e-6) if budget_z(f, 0)["E"] * budget_z(f, 6)["E"] < 0 else None
    zx_b = brentq(lambda z: budget_z(f, z, (DTA / 5.55) ** (1 / 3))["E"], 0.0, 20.0, xtol=1e-6) \
        if budget_z(f, 0, (DTA / 5.55) ** (1 / 3))["E"] * budget_z(f, 20, (DTA / 5.55) ** (1 / 3))["E"] < 0 else None
    feas = all((r["E"] <= 0) or (0 <= r["D"] < 1) for r in rows.values())
    badz = [r["z"] for r in rows.values() if r["E"] > 0 and not (0 <= r["D"] < 1)]
    w_time = "LATE" if (zx is not None and zx < 1089) else ("EARLY" if zx is None and budget_z(f, 6)["E"] > 0 else "LATE")
    RES["budget"][f"z|{f}"] = dict(rows=rows, z_x=zx, z_x_bracket_dta_5p55=zx_b, word_time=w_time,
                                   word_feasible="FEASIBLE AT ALL z" if feas else f"INFEASIBLE AT z = {badz}",
                                   lya_D_z2_4={k: rows[k]["D"] for k in ("2", "3", "4")})
    P(f"  [{f}] z_x (E = 0) {zx:.3f} (bracket Delta_ta 5.55: {zx_b:.3f}) -> {w_time}; {RES['budget'][f'z|{f}']['word_feasible']}; "
      f"Lyman-alpha z 2-4: D {rows['2']['D']:+.3f} / {rows['3']['D']:+.3f} / {rows['4']['D']:+.3f} (negative = field enriched)")
save()

# ======================================================================== halo model of the depleted field
P("\n===== halo model: record region (NFW to r_ta) vs U + compensating shell")
URec = np.empty((len(MM), len(KK)))
for i, hb in enumerate(HB):
    r = rgrid(hb, hb["rta"]); URec[i] = U_of(r, M_L(hb, r), KK)
chk("K_Urec_total", np.max(np.abs(URec[:, 0] / MTA - 1)) < 1e-3, max_rel=float(np.max(np.abs(URec[:, 0] / MTA - 1))))
def Wsh(k, R): y = np.outer(k, R); return 3 * R ** 3 * spherical_jn(1, y) / np.maximum(y, 1e-300)  # -> R^3 as k -> 0
def dU_of(f, z, mode="primary", shell=True, Dfix=None):
    r = budget_z(f, z); sel = r["sel"]; fM = r["fM"]
    dM = np.where(sel, (fM - 1) * CF * MTA, 0.0)
    Dz = r["D"] if Dfix is None else Dfix
    Rd = RTA * (1 + np.abs(fM - 1) * DTA / (r["rho_f"] * max(abs(Dz), 1e-6))) ** (1 / 3)
    if mode == "tight": Rd = RTA * (1 + np.abs(fM - 1) * DTA / r["rho_f"]) ** (1 / 3)
    if mode == "wide": Rd = 2 * Rd
    y = np.outer(RTA, KK); sis = sici(y)[0] / y
    U = dM[:, None] * sis
    if shell:
        U = U - dM[:, None] * ((Wsh(KK, Rd) - Wsh(KK, RTA)).T / (Rd ** 3 - RTA ** 3)[:, None])
    return U, r, Rd
def spectra(W, b, U, Dg):
    norm = float(np.sum(W * b * MTA)) / RHO
    p1 = np.sum(W[:, None] * (U / RHO) ** 2, 0); I = np.sum(W[:, None] * b[:, None] * U / RHO, 0) / norm
    return p1 + PL * Dg ** 2 * I ** 2, I
def ratio(f, z, mode="primary", shell=True, zero=False):
    dU, r, Rd = dU_of(f, z, mode, shell); W, b = r["W"], r["b"]; Dg = growth(z)
    if zero: dU = 0 * dU
    Pr, Ir = spectra(W, b, URec, Dg); Pu, Iu = spectra(W, b, URec + dU, Dg)
    return Pu / Pr, Iu[0] - Ir[0], Pu, Pr
for f in FOOTS:
    zmax = max(abs(ratio(f, z, zero=True)[0] - 1).max() for z in (0.0, 1.0)); chk(f"K_HM_zero|{f}", zmax <= 1e-12, max_dev=float(zmax))
    comp = max(abs(ratio(f, z, shell=not MUT)[1]) for z in ZS)
    if MUT: chk(f"MUTATE_noshell_bites|{f}", comp > 1e-3, max_dI_k1em3=float(comp))
    else: chk(f"K_compensation|{f}", comp <= 1e-3, max_dI_k1em3=float(comp))
    for z in (0.0, 0.3, 1.0, 2.0):
        rr = ratio(f, z, shell=not MUT)[0]
        P(f"  [{f}] z {z:g}: P_U/P_rec at k 0.05 / 0.1 / 0.3 / 1 / 3 h/Mpc: " +
          " / ".join(f"{np.interp(math.log(k), np.log(KK), rr):.3f}" for k in (0.05, 0.1, 0.3, 1.0, 3.0)))
save()

# ======================================================================== (3c) G-H6 at z 0
P("\n===== (3c) G-H6: T^2(1 h/Mpc, z 0) >= 0.835 and sigma8 loss <= 1 %")
W8 = H5["_W8"](KK * 8.0)
def s8(Pk): return math.sqrt(np.trapz(Pk * W8 ** 2 * KK ** 2, KK))
for f in FOOTS:
    o = {}
    for mode in ("primary", "tight", "wide"):
        rr, _, Pu, Pr = ratio(f, 0.0, mode, shell=not MUT)
        T2 = float(np.interp(0.0, np.log(KK), rr)); sr = s8(Pu) / s8(Pr)
        o[mode] = dict(T2_kh_z0=T2, sigma8_ratio=sr, sigma8_loss=1 - sr, GH6=bool(T2 >= 0.835 and 1 - sr <= 0.01))
        P(f"  [{f}] {mode}: T^2 {T2:.3f}, sigma8 x {sr:.4f} (loss {100 * (1 - sr):+.2f} %) -> G-H6 {'PASSES' if o[mode]['GH6'] else 'FAILS'}"
          f"; sigma8 rise {100 * (sr - 1):+.1f} % (no upper line on record)")
    RES["GH6"][f] = o
save()

# ======================================================================== (3b) CMB lensing on CTS1 A1's harness
P("\n===== (3b) CMB lensing G-H5c / G-H5a: CTS1 A1 harness, limber_n n = 4")
CT = os.path.join(REPO, "closure_2026_12_10", "CTS1_clock_time_stiffness_regrade")
ASRC = open(os.path.join(CT, "cts1_a1.py")).read(); ACUT = ASRC.index("KN = 0 if MUT")
GA = {"__file__": os.path.join(CT, "cts1_a1.py"), "__name__": "cts1_a1_setup"}
argv0, sys.argv = sys.argv, [os.path.join(CT, "cts1_a1.py")]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(ASRC[:ACUT], GA["__file__"], "exec"), GA)
sys.argv = argv0
N3, I2, MC, H0, LINE, SIGA, REF, X0, C0, limber_n = (GA[k] for k in ("N3", "I2", "MC", "H0", "LINE", "SIGA", "REF", "X0", "C0", "limber_n"))
REFDM, solve_S, T2_and_s8, mu_const_below = GA["REFDM"], GA["solve_S"], GA["T2_and_s8"], GA["mu_const_below"]
hh = H0 / 100.0; kg, zg = N3["kgrid"], N3["zgrid"]
P(f"  harness: k {kg[0]:.0e}-{kg[-1]:g} per Mpc ({len(kg)}), z {zg[0]:.2f}-{zg[-1]:.2f} ({len(zg)}); line {LINE}; sigma_A {SIGA:.4f}; h {hh:.4f}")
def Rdep(f, mode="primary", zero=False):
    R = np.ones((len(kg), len(zg)))
    lk = np.log(np.clip(kg / hh, KK[0], KK[-1]))
    for j, z in enumerate(zg):
        rr = ratio(f, float(z), mode, shell=not MUT, zero=zero)[0]
        R[:, j] = np.sqrt(np.interp(lk, np.log(KK), rr))
    return R
def lensR(Rr):
    S = limber_n(MC, H0, kg, zg, Rr, 4); c, A = I2.best_amp_chi2(X0 * S)
    return dict(dchi2=float(c - C0), amp_shift=float(A / REF[4][1] - 1), amp_pull=float((A / REF[4][1] - 1) / SIGA))
base = REFDM / N3["ref"]
k0 = lensR(base * Rdep("canonical", zero=True)); chk("K_lens_dust", abs(k0["dchi2"] - (REF[4][0] - C0)) <= 1e-9 and abs(k0["amp_shift"]) <= 1e-9, **k0)
RD = {}
for f in FOOTS:
    o = {}
    for mode in ("primary", "tight", "wide"):
        RD[(f, mode)] = Rdep(f, mode); L = lensR(base * RD[(f, mode)])
        L.update(GH5c=bool(L["dchi2"] <= LINE), GH5a=bool(abs(L["amp_shift"]) <= 3 * SIGA)); o[mode] = L
        P(f"  [{f}] {mode}: dchi2 {L['dchi2']:.3f} (line {LINE}), amplitude {100 * L['amp_shift']:+.2f} % ({L['amp_pull']:+.2f} sigma_A) "
          f"-> G-H5c {'PASSES' if L['GH5c'] else 'FAILS'}, G-H5a {'PASSES' if L['GH5a'] else 'FAILS'}")
        save()
    RES["lensing"][f] = o

# ======================================================================== (3d) the late window ends
P("\n===== (3d) late window ends (arm S, mu constant below z 0.5) with the depletion")
CJ = json.load(open(os.path.join(CT, "cts1_a1.json")))["E_host"]
ENDS = {"canonical": ("W_canonical_lo", "W_canonical_hi"), "alt": ("W_alt_lo", "W_alt_hi")}
for f in FOOTS:
    o = {}
    for e in ENDS[f]:
        mu = CJ[e]["mu"]; kJ = mu_const_below(mu, 0.5); Rs = solve_S(kJ) / N3["ref"]
        k1 = lensR(Rs); ok = abs(k1["dchi2"] - CJ[e]["S"]["dchi2"]) <= 1e-9 and abs(k1["amp_shift"] - CJ[e]["S"]["amp_shift"]) <= 1e-9
        chk(f"K_window|{e}", ok, dchi2=k1["dchi2"], ref=CJ[e]["S"]["dchi2"], amp=k1["amp_shift"], ref_amp=CJ[e]["S"]["amp_shift"])
        L = lensR(Rs * RD[(f, "primary")]); t = T2_and_s8(solve_S, kJ)
        T2 = t["T2_kh_z0"] * RES["GH6"][f]["primary"]["T2_kh_z0"]; s8l = 1 - (1 - t["sigma8_loss_est"]) * RES["GH6"][f]["primary"]["sigma8_ratio"]
        L.update(mu=mu, T2_kh_z0=T2, sigma8_loss=s8l, GH5c=bool(L["dchi2"] <= LINE), GH5a=bool(abs(L["amp_shift"]) <= 3 * SIGA), GH6=bool(T2 >= 0.835 and s8l <= 0.01))
        o[e] = L
        P(f"  [{f}] {e} mu {mu}: dchi2 {L['dchi2']:.3f}, amp {100 * L['amp_shift']:+.2f} % ({L['amp_pull']:+.2f} sigma_A), T^2 {T2:.3f}, "
          f"sigma8 loss {100 * s8l:+.2f} % -> {'/'.join('PASS' if L[g] else 'FAIL' for g in ('GH5c', 'GH5a', 'GH6'))}")
    failed = sorted({g for L in o.values() for g in ("GH5c", "GH5a", "GH6") if not L[g]})
    RES["window"][f] = dict(ends=o, word="WINDOW KEPT" if not failed else f"WINDOW CLOSED ({', '.join(failed)})")
    P(f"  [{f}] window: {RES['window'][f]['word']}")
    save()

# ======================================================================== words from this script (G11a joins in fdp1_g11a.py)
for f in FOOTS:
    L = RES["lensing"][f]["primary"]; g6 = RES["GH6"][f]["primary"]
    rows = {"G-H5c": L["GH5c"], "G-H5a": L["GH5a"], "G-H6": g6["GH6"]}
    RES["words"][f] = dict(rows=rows, failing=[k for k, v in rows.items() if not v], budget_time=RES["budget"][f"z|{f}"]["word_time"],
                           budget_feasible=RES["budget"][f"z|{f}"]["word_feasible"], window=RES["window"][f]["word"],
                           not_evaluable=["ISW", "fsigma8 / RSD", "KiDS cosmic-shear S8", "void lensing / profiles", "Lyman-alpha forest"])
    P(f"WORDS [{f}] (lensing / late power): {rows}; budget {RES['words'][f]['budget_time']}, {RES['words'][f]['budget_feasible']}; {RES['window'][f]['word']}")
P(f"\nFDP1 done ({time.time() - T0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB). "
  "Information only; adopts nothing; changes no gate word.")
save()
sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)
