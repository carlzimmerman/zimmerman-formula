#!/usr/bin/env python3
"""ROF1 (CRITERIA.md, sha256 1a44876023..., sections 4 G2-G5, 7 KA-SP, 8 MT1): single-system gates for the roll-off members.
G2 SPARC (175 galaxies, every point, mass-to-light 0.5 / 0.3 / 0.8; M_b and R_3 as xj1_contain.py takes them) and the
Milky Way to 82 kpc; G3 (ii) Milky Way mass at 100-250 kpc against layout A and the law; G4 the forest scaling argument
(equivalent sharp settled radius against XJ1's table; NOT a grade); G5 law-form charge against CSD1's supply. MT1 (the
inverted step) must break G2.
  python3 -I -B rof1_light.py --members K1:0.25,... --tag <name>  -> rof1_light_<name>.json / .out
Point-mass baryons; delta log g = log10[(1 + M_key(r)) / (1 + M_rule6(r))], masses in M_b. Adopts nothing.
kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math, time, io, contextlib, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); import rof1_roll as RR; E = RR.E
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface"); KPC = 3.0857e19; G_KPC = 4.3009172706e-6
def _mem(s):
    k, _, w = s.partition(":"); return (k,) if not w else (k, float(w))
MEMBERS = [_mem(s) for s in sys.argv[sys.argv.index("--members") + 1].split(",")]; TAG = sys.argv[sys.argv.index("--tag") + 1]
MT = lambda m: m[0] if len(m) == 1 else f"{m[0]}:{m[1]:g}"
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}; _argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = _argv
halo, surf_kpc, m_nfw, C = NS["halo"], NS["surf_kpc"], NS["m_nfw"], NS["C"]
FOOTS = ("canonical", "alt")

def system(ft, lm, z):
    """RGK1's node parameters (layout A) plus x_1, x_2, x_zv and v_L / v* for one system."""
    X, xs, xta, xf, rM = halo(ft, lm, z); mt = float(m_nfw(xta / xs))
    ab = C.vL_kms(10 ** lm, z) > C.vstar_kms(ft, z, "main")
    xset = 0.0 if ab else min(surf_kpc(ft, z, lm, 7) * KPC / rM, xta)
    if xset <= 0: mode, Cin, CRs, t = 0, 0.0, 0.0, 1.0
    else:
        Cin = float(min(E.Mph(xset), X)); CRs = float(X * m_nfw(min(xset, xta) / xs) / mt)
        mode, t = (1, (X - Cin) / (X - CRs)) if xset < xta else (2, 1.0)
    p = dict(X=X, xs=xs, xta=xta, xf=xf, rM=rM, mt=mt, xset=xset, Cin=Cin, CRs=CRs, t=t, mode=mode,
             x1=surf_kpc(ft, z, lm, 5) * KPC / rM, x2=surf_kpc(ft, z, lm, 6) * KPC / rM, xzv=surf_kpc(ft, z, lm, 3) * KPC / rM,
             vr=C.vL_kms(10 ** lm, z) / C.vstar_kms(ft, z, "main"))
    return p
def m3(mem, p, x):
    """cold mass of member mem at x (r_M units) for one system, exact (fine-grid integration, no table)."""
    x = np.asarray(x, float)
    if mem[0] in ("A", "K3"): return RR.M3_member(mem, {k: np.asarray(v, float) for k, v in p.items()}, x, None)
    if p["mode"] != 1: return E.M3(p, x)
    if mem[0] == "MT1":
        lx, M, _ = RR.node_curve(mem, p, xlo=1e-6)
        return np.where(x >= p["xta"], p["X"], np.minimum(np.interp(np.log(np.maximum(x, 1e-300)), lx, M), p["X"]))
    lx, M, _ = RR.node_curve(mem, p)
    return np.where(x <= p["xset"], np.minimum(E.Mph(x), p["X"]), np.where(x >= p["xta"], p["X"], np.minimum(np.interp(np.log(np.maximum(x, 1e-300)), lx, M), p["X"])))
def dlogg(mem, p, x): return np.log10((1 + m3(mem, p, x)) / (1 + m3(("A",), p, x)))

RES = dict(lane="ROF1", part="single-system gates", criteria="CRITERIA.md 1a44876023", members=[MT(m) for m in MEMBERS], foot={})
# ---------------- SPARC (xj1_contain.py's loader and M_b rule, copied)
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = a_
GALS = Q8.load_sparc(); MASSES = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
XC = json.load(open(os.path.join(XJ, "xj1_contain.json")))["footings"]
def at0(S, c):
    o = np.argsort(S[:, 1]); return float(np.interp(0.0, S[o, 1], S[o, c]))
kasp = 0.0
for ft in FOOTS:
    Tsh = {M: np.array(json.load(open(os.path.join(XJ, "shells", f"xj1_shells_{ft}_M{M:g}.json")))["series"]) for M in MASSES}
    tab7 = np.array([at0(Tsh[M], 7) for M in MASSES])
    def R0(lM):
        if lM < MASSES[0]: return float(tab7[0] * 10 ** ((lM - MASSES[0]) / 3))
        if lM > MASSES[-1]: return float(tab7[-1] * 10 ** ((lM - MASSES[-1]) / 3))
        return float(10 ** np.interp(lM, MASSES, np.log10(tab7)))
    F = dict(sparc={}, mw={}, outer={}, forest={}, charge={}); SYS = {}
    for ups in (0.5, 0.3, 0.8):
        worst = 0.0; rows = []
        for q in GALS:
            r = q["R"]; VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + ups * q["Vdisk"] ** 2 + 1.4 * ups * q["Vbul"] ** 2
            lM = math.log10(max(float(np.max(np.clip(VB2 * r / G_KPC, 0, None))), 1e3)); worst = max(worst, float(r[-1]) / R0(lM)); rows.append((lM, np.asarray(r, float)))
        kasp = max(kasp, abs(worst / XC[ft][f"ups{ups}"]["R_3"]["worst_ratio"] - 1))
        for mem in MEMBERS:
            mx, nbey, nab = 0.0, 0, 0
            for lM, r in rows:
                key = (round(lM, 9),)
                if key not in SYS: SYS[key] = system(ft, lM, 0.0)
                p = SYS[key]; x = r * KPC / p["rM"]; nab += int(p["mode"] == 0); nbey += int(p["mode"] == 1 and np.any(x > p["xset"]))
                if mem[0] in ("K1", "K2", "LCAP") and p["mode"] == 1 and not np.any(x > p["xset"]): continue     # identity inside R_3 (theorem)
                mx = max(mx, float(np.max(np.abs(dlogg(mem, p, x)))))
            F["sparc"][f"{MT(mem)} ups{ups}"] = dict(max_abs_dlogg=mx, galaxies_beyond_R3=nbey, galaxies_above_vstar=nab, passes=bool(mx <= 0.01))
        P(f"[{ft}] SPARC mass-to-light {ups}: worst last radius / R_3 {worst:.4f} (xj1_contain {XC[ft][f'ups{ups}']['R_3']['worst_ratio']:.4f}); " +
          "; ".join(f"{MT(m)} max|dlog g| {F['sparc'][f'{MT(m)} ups{ups}']['max_abs_dlogg']:.4f}" for m in MEMBERS))
    # ---------------- Milky Way
    for dl, lab in ((0.0, "MW"), (-0.2, "MW-0.2")):
        p = system(ft, math.log10(6.681e10) + dl, 0.0); rr = np.linspace(1.0, 82.0, 400); x = rr * KPC / p["rM"]
        F["mw"][lab] = {MT(m): float(np.max(np.abs(dlogg(m, p, x)))) for m in MEMBERS}; F["mw"][lab]["R3_kpc"] = p["xset"] * p["rM"] / KPC
        P(f"[{ft}] {lab} (R_3 {p['xset'] * p['rM'] / KPC:.1f} kpc): max|dlog g| on 1-82 kpc: " + "; ".join(f"{MT(m)} {F['mw'][lab][MT(m)]:.4f}" for m in MEMBERS))
    p = system(ft, math.log10(6.681e10), 0.0); RO = np.array([100.0, 120.0, 150.0, 165.0, 200.0, 250.0]); x = RO * KPC / p["rM"]
    mA = m3(("A",), p, x); mL = np.minimum(E.Mph(x), p["X"])
    for m in MEMBERS:
        mk = m3(m, p, x); dA = np.log10((1 + mk) / (1 + mA)); btw = bool(np.all((mk - mA) * (mk - mL) <= 1e-12))
        F["outer"][MT(m)] = dict(radii_kpc=RO.tolist(), dex_vs_A=dA.tolist(), dex_law_vs_A=np.log10((1 + mL) / (1 + mA)).tolist(), between_A_and_law=btw, max_dex=float(np.max(np.abs(dA))))
        P(f"[{ft}] MW outer {MT(m)}: dex vs layout A at {', '.join(f'{v:g}' for v in RO)} kpc: {', '.join(f'{v:+.4f}' for v in dA)}; between A and the law: {btw}")
    P(f"[{ft}] MW outer, the law vs layout A (dex): {', '.join(f'{v:+.4f}' for v in np.log10((1 + mL) / (1 + mA)))}")
    # ---------------- G4 forest scaling (NOT a grade) and G5 charge
    XJF = {"canonical": [(0.5, 0.583), (0.625, 1.213), (0.75, 1.909), (1.0, 3.938), (2.0, 16.37), (3.0, 42.76)],
           "alt": [(0.5, 0.794), (0.625, 1.648), (0.75, 2.584), (1.0, 5.366), (2.0, 25.73), (3.0, 78.36)]}[ft]
    for m in MEMBERS + [("A",)]:
        fe = []
        for lm in (8.0, 9.0, 10.0):
            for z in (2.2, 3.0, 4.4):
                p = system(ft, lm, z)
                if p["mode"] != 1: continue
                if m[0] in ("K1", "K2", "LCAP"): D = RR.node_curve(m, p)[2]["D_end"]
                elif m[0] == "K3": D = float(RR.sigma_K3(m[1], p["vr"])) * p["Cin"]
                elif m[0] == "A": D = p["Cin"]
                else: D = RR.node_curve(m, p, xlo=1e-6)[2]["D_end"]
                xe = math.sqrt((D + 0.5) ** 2 - 0.25); fe.append(xe / p["xf"])
        fe = np.array(fe); dchi = np.interp(fe, [a for a, b in XJF], [b for a, b in XJF])
        F["forest"][MT(m)] = dict(f_eq=fe.tolist(), dchi2_scaling=dchi.tolist(), median_f=float(np.median(fe)), max_dchi2_scaling=float(dchi.max()))
        P(f"[{ft}] forest scaling {MT(m)}: f_eq (R_fold) {fe.min():.3f} to {fe.max():.3f}; Delta chi^2 by XJ1's table {dchi.min():.2f} to {dchi.max():.2f} (scaling, not a grade)")
    for lab, lm, z in (("MW z 0", math.log10(6.681e10), 0.0), ("log M_b 10.8 z 0.25", 10.8, 0.25)):
        p = system(ft, lm, z); F["charge"][lab] = {}
        for m in MEMBERS:
            if m[0] in ("K1", "K2", "LCAP"): D = RR.node_curve(m, p)[2]["D_end"]
            elif m[0] == "K3": D = float(RR.sigma_K3(m[1], p["vr"])) * p["Cin"]
            elif m[0] == "A": D = p["Cin"]
            else: D = RR.node_curve(m, p, xlo=1e-6)[2]["D_end"]
            tot = float(m3(m, p, np.array([p["xta"]]))[0])
            F["charge"][lab][MT(m)] = dict(law_charge_over_Cin=D / p["Cin"], law_charge_over_Mb=D, Cin_over_Mb=p["Cin"], total_at_xta_over_X=tot / p["X"])
            P(f"[{ft}] charge {lab} {MT(m)}: law-form charge {D:.2f} M_b = {D / p['Cin']:.3f} x C_law(R_3) ({p['Cin']:.2f} M_b); cold mass at r_ta / X {tot / p['X']:.6f}")
    RES["foot"][ft] = F
RES["KA_SP"] = dict(max_rel_dev=kasp, passes=bool(kasp <= 1e-9))
P(f"KA-SP SPARC containment against xj1_contain.json: max rel dev {kasp:.1e} -> {'PASS' if kasp <= 1e-9 else 'FAIL'}")
RES["runtime_s"] = time.time() - T0; RES["cpu_s"] = time.process_time() - CPU0
P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
json.dump(RES, open(os.path.join(HERE, f"rof1_light_{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"rof1_light_{TAG}.out"), "w").write("\n".join(OUT) + "\n")
