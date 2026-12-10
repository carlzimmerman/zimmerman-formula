#!/usr/bin/env python3
"""RVL1 G10c (section 3) and G10a (section 4), plus the analytic rows (G1, G2, G3, G6 numbers for MOG / EG), K0, K1
and MUTATE (a)-(c). Spec: FROZEN_CRITERIA.md. Rows: LAW2's measured-radius rows (law2_core.build()), LCU1's grade.
G10a: PD1 / QX8's SPARC grader (Upsilon nodes, weights, pooled rms; line 0.0660).
    python3 -B rvl1_g10.py  -> rvl1_g10.json / .out.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
_cwd = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
import law2_core as C                                                                  # noqa: E402
os.chdir(_cwd)
LC = C.LC; G, MSUN, KPC = C.G, C.MSUN, C.KPC; GK = LC["GK"]
OUT = []; RES = dict(lane="RVL1", part="G10 + analytic rows", K0={}, K1={}, MUTATE={}, G10c={}, G10a={}, analytic={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
CL = 2.99792458e8; MPC = 3.0856775814913673e22; AU = 1.495978707e11; PC = 3.0856775814913673e16
A0 = C.A0

# ------------------------------------------------------------------ rival constants (section 1)
EV_TO_ACC = 1.602176634e-19 / 1.054571817e-34 * CL           # eV -> m/s^2 (E/hbar * c)
MPL_RED = 2.435e27                                            # reduced Planck mass, eV
def a0_sfdm(alpha=5.7, Lam_meV=0.05): return alpha ** 3 * (Lam_meV * 1e-3) ** 2 / MPL_RED * EV_TO_ACC
A_SF = a0_sfdm()
H0_EG = 70.0 * 1e3 / MPC; A_EG = CL * H0_EG / 6
MOG_AL, MOG_MU = 8.89, 0.042 / KPC                            # per metre
def g_sfdm(gN, a=A_SF): gN = np.asarray(gN, float); return gN + np.sqrt(a * np.maximum(gN, 0))
def g_eg_point(gN, a=A_EG): gN = np.asarray(gN, float); return gN + np.sqrt(a * np.maximum(gN, 0))
def F_mog(r, al=MOG_AL, mu=MOG_MU): x = mu * np.asarray(r, float); return 1 + al - al * (1 + x) * np.exp(-x)
def g_mog_point(gN, r, al=MOG_AL): return np.asarray(gN, float) * F_mog(r, al)
def g_formB(gN, a0): y = np.asarray(gN, float) / a0; return gN * C.nu_B(y)

# ------------------------------------------------------------------ SIDM isothermal core (section 1)
_sol = solve_ivp(lambda x, s: [s[1], math.exp(-s[0]) - 2 * s[1] / x], (1e-6, 200.0), [1e-12 / 6, 1e-6 / 3], dense_output=True, rtol=1e-10, atol=1e-13, max_step=0.05)
XI = np.concatenate([[0.0], np.geomspace(1e-4, 200.0, 6000)]); PSI = np.concatenate([[0.0], _sol.sol(XI[1:])[0]]); DPSI = np.concatenate([[0.0], _sol.sol(XI[1:])[1]])
FX = np.exp(PSI) * DPSI / np.maximum(XI, 1e-300); FX[0] = 1 / 3
_imax = int(np.argmax(FX)); XR, FR = XI[:_imax + 1], FX[:_imax + 1]                # rising branch (smallest root)
SIG_CGS = 3.0; T_AGE = 10.0                                                          # cm^2/g, Gyr
CM2G_TO_KPC2_MSUN = 0.1 * 1.98847e30 / KPC ** 2                                      # 1 cm^2/g = 0.1 m^2/kg
KMS_TO_KPCGYR = 1.0227121650537077
def sidm_core(lM, c, kind, sig=SIG_CGS, iters=60):
    """vectorised over draws: returns (r1, r0, rho0, flag) in kpc / Msun kpc^-3; NFW outside r1."""
    D = 200.0 if kind == "200" else LC["DVIR"]; M = 10 ** np.asarray(lM, float); Rd = LC["RDelta"](M, D); rs = Rd / c
    rhos = M / (4 * math.pi * rs ** 3 * LC["fnfw"](c)); s0 = np.sqrt(GK * M * LC["fnfw"](1.0) / LC["fnfw"](c) / rs) * 0.8
    sk = sig * CM2G_TO_KPC2_MSUN; flag = np.zeros_like(s0, bool)
    for _ in range(iters):
        rate = sk * (4 / math.sqrt(math.pi)) * s0 * KMS_TO_KPCGYR * T_AGE; rho1 = 1.0 / np.maximum(rate, 1e-300)
        q = rhos / rho1; x = np.where(q > 1, np.cbrt(q), q)                          # solve x (1 + x)^2 = q
        for _n in range(60): x = np.maximum(x - (x * (1 + x) ** 2 - q) / ((1 + x) * (1 + 3 * x)), 1e-12)
        Q = LC["fnfw"](x) * (1 + x) ** 2 / x ** 2
        flag = Q > FR[-1]; x1 = np.interp(np.minimum(Q, FR[-1]), FR, XR)
        r1 = x * rs; r0 = r1 / np.maximum(x1, 1e-12); rho0 = rho1 * np.exp(np.interp(x1, XI, PSI))
        s_new = np.sqrt(4 * math.pi * GK * rho0 * r0 ** 2); s0 = 0.5 * s0 + 0.5 * s_new
    return r1, r0, rho0, rs, rhos, flag
def M_sidm(R, lM, c, kind, sig=SIG_CGS):
    r1, r0, rho0, rs, rhos, flag = sidm_core(lM, c, kind, sig)
    M_nfw = 4 * math.pi * rhos * rs ** 3 * LC["fnfw"](R / rs)
    xr = R / r0; M_iso = 4 * math.pi * rho0 * r0 ** 3 * xr ** 2 * np.interp(xr, XI, DPSI)
    return np.where(R < r1, M_iso, M_nfw), flag
def predict_gen(o, rel, rng, mass):
    """LCU1's predict, same draw order, enclosed halo mass from mass(R, lM, c, kind)."""
    r = LC["REL"][rel]; lx = o["lMs"] if r["inp"] == "Ms" else o["lMHI"]
    lM = LC["draw_halo"](rel, lx, rng, {}); c = 10 ** (LC["logc_DM"](lM, r["kind"], 0.0) + rng.normal(0, 0.11, LC["ND"]))
    out = []; flags = 0
    for R, gb in zip(o["R"], o["gbar"]):
        Me, fl = mass(R, lM, c, r["kind"]); flags += int(np.sum(fl)); out.append(np.log10(gb + G * Me * MSUN / (R * KPC) ** 2))
    return np.array(out), flags, lM, c
def run_halo(objs, rel, mass, seed):
    rng = np.random.default_rng(seed); dr = []; fl = 0
    for o in objs:
        d, f, _, _ = predict_gen(o, rel, rng, mass); dr.append(d.mean(axis=0)); fl += f
    ref = np.array([np.median(d) for d in dr]); obs = np.array([float(np.mean(np.log10(o["gobs"]))) for o in objs])
    return LC["grade"](objs, dr, ref, obs, seed + 1), dr, fl
def nfw_mass(R, lM, c, kind): return LC["Mhalo_enc"](R, lM, c, kind, "NFW"), np.zeros(len(np.atleast_1d(lM)), bool)
def sidm_mass(sig): return lambda R, lM, c, kind: M_sidm(R, lM, c, kind, sig)

# ------------------------------------------------------------------ LAW2's rows
O = C.build()
HS = {o["name"]: o["s"] for o in LC["HOBJ"]}; SS = {k: v["s"] for k, v in LC["SOBJ"].items()}
def lobj(o):
    s = HS.get(o["name"], SS.get(o["name"], 0.20)); lMHI = math.log10(max(o["Mgas"] / 1.33, 1e3))
    return dict(name=o["name"], R=np.array([o["R_kpc"]]), gbar=np.array([o["gbar"]]), gobs=np.array([o["gobs"]]),
                lMs=math.log10(max(o["Ms"], 1e3)), lMHI=lMHI, lMb=math.log10(o["Mb"]), rh=max(o["rh"], 0.05), s=s, Rm=o["R"])
GRP = ("HUD", "FRIDA", "AGC114905", "SPARC")
GR = {g: [lobj(o) for o in O if o["group"] == g] for g in GRP}
def law_ref(objs, fn): return np.array([float(np.log10(fn(o))) for o in objs])
LAWS = {"SFDM": lambda o: g_sfdm(o["gbar"][0]), "EG": lambda o: g_eg_point(o["gbar"][0]), "MOG": lambda o: g_mog_point(o["gbar"][0], o["Rm"]),
        "formB_canonical": lambda o: g_formB(o["gbar"][0], A0["canonical"]), "formB_alt": lambda o: g_formB(o["gbar"][0], A0["alt"]),
        "SFDM_a0x0": lambda o: g_sfdm(o["gbar"][0], 0.0), "MOG_alpha0": lambda o: g_mog_point(o["gbar"][0], o["Rm"], 0.0)}

# ------------------------------------------------------------------ K0 (G10c side)
k0 = LC["run_lcdm"](LC["HOBJ"], "R1", "NFW", {}, 11)[0]["median"]
RES["K0"]["LCU1_R1_NFW_HUD"] = dict(value=k0, record=-0.661, pass_=abs(k0 + 0.661) <= 0.005)
for f, rec in (("canonical", -0.507), ("alt", -0.545)):
    m = float(np.median([o["D"][f] for o in O if o["group"] == "HUD"])); RES["K0"][f"LAW2_HUD_{f}"] = dict(value=m, record=rec, pass_=abs(m - rec) <= 0.0005)
# predict_gen with NFW must equal LCU1's predict on the same seed (draw order)
o0 = GR["HUD"][0]; a = LC["predict"](o0, "R1", "NFW", {}, np.random.default_rng(5))[0]; b = predict_gen(o0, "R1", np.random.default_rng(5), nfw_mass)[0]
RES["K0"]["predict_gen_equals_LCU1"] = dict(max_abs=float(np.max(np.abs(a - b))), pass_=float(np.max(np.abs(a - b))) <= 1e-12)
P("K0: " + "; ".join(f"{k} {v['value'] if 'value' in v else v['max_abs']:+.4g} -> {'PASS' if v['pass_'] else 'FAIL'}" for k, v in RES["K0"].items()))

# ------------------------------------------------------------------ G10c
def agc_law(fn):
    o = GR["AGC114905"][0]; D = float(np.log10(o["gobs"][0]) - np.log10(fn(o))); return dict(Delta=D, s=o["s"], inside=abs(D) <= 2 * o["s"])
def agc_halo(rel, mass):
    o = GR["AGC114905"][0]; lg = predict_gen(o, rel, np.random.default_rng(11), mass)[0][0]
    V = np.sqrt(10 ** lg * o["R"][0] * KPC) / 1e3; pc = {k: float(np.percentile(V, k)) for k in (2.5, 16, 50, 84, 97.5)}
    return dict(Vc_pct=pc, inside=bool(pc[2.5] <= 23.7 <= pc[97.5]))
P(""); P("G10c on LAW2's measured rows (LCU1's grade; words FITS / FAILS LOW / FAILS HIGH / NO VERDICT):")
for name in ("SFDM", "EG", "MOG", "formB_canonical", "formB_alt"):
    row = {}
    for g in ("HUD", "FRIDA", "SPARC"):
        objs = GR[g]; ref = law_ref(objs, LAWS[name]); obs = np.array([float(np.log10(o["gobs"][0])) for o in objs])
        r = LC["grade"](objs, None, ref, obs, 11); row[g] = dict(median=r["median"], word=r["word"], p_low=r["p_low"], n=r["n"])
    row["AGC114905"] = agc_law(LAWS[name])
    ok = row["HUD"]["word"] == "FITS" and row["FRIDA"]["word"] == "FITS" and row["AGC114905"]["inside"]
    bad = row["HUD"]["word"].startswith("FAILS") or row["FRIDA"]["word"].startswith("FAILS") or not row["AGC114905"]["inside"]
    row["word"] = "PASSES" if ok else ("FAILS" if bad else "NOT DECIDED"); RES["G10c"][name] = row
    P(f"  {name:16s} HUD {row['HUD']['median']:+.3f} {row['HUD']['word']}; FRIDA {row['FRIDA']['median']:+.3f} {row['FRIDA']['word']}; SPARC R5 {row['SPARC']['median']:+.3f} {row['SPARC']['word']}; "
      f"AGC 114905 Delta {row['AGC114905']['Delta']:+.3f} (2s {2 * row['AGC114905']['s']:.2f}) -> G10c {row['word']}")
for name, mass in (("SIDM", sidm_mass(SIG_CGS)), ("FDM", nfw_mass)):
    rows = {}
    for rel in ("R1", "R2", "R3", "R4"):
        row = {}; fl = 0
        for g in ("HUD", "FRIDA", "SPARC"):
            r, _, f_ = run_halo(GR[g], rel, mass, 11); fl += f_; row[g] = dict(median=r["median"], word=r["word"], p_low=r["p_low"], n=r["n"])
        row["AGC114905"] = agc_halo(rel, mass); row["no_core_solution_draws"] = fl
        row["rel_fails"] = row["HUD"]["word"].startswith("FAILS") or row["FRIDA"]["word"].startswith("FAILS") or not row["AGC114905"]["inside"]
        row["rel_passes"] = row["HUD"]["word"] == "FITS" and row["FRIDA"]["word"] == "FITS" and row["AGC114905"]["inside"]
        rows[rel] = row; pc = row["AGC114905"]["Vc_pct"]
        P(f"  {name} {rel}: HUD {row['HUD']['median']:+.3f} {row['HUD']['word']}; FRIDA {row['FRIDA']['median']:+.3f} {row['FRIDA']['word']}; SPARC R5 {row['SPARC']['median']:+.3f} {row['SPARC']['word']}; "
          f"AGC 114905 V_c 2.5/50/97.5 % {pc[2.5]:.1f}/{pc[50]:.1f}/{pc[97.5]:.1f} km/s (23.7 inside: {row['AGC114905']['inside']}); no-core-solution draws {fl}")
    w = "PASSES" if any(r["rel_passes"] for r in rows.values()) else ("FAILS" if all(r["rel_fails"] for r in rows.values()) else "NOT DECIDED")
    RES["G10c"][name] = dict(relations=rows, word=w); P(f"  {name} -> G10c {w}")
# SIDM core sizes at the HUDs (information)
o = GR["HUD"]; lMs = np.array([x["lMs"] for x in o]); lMh = np.interp(lMs, LC["REL_F"]["R1"], LC["LMG"]); cc = 10 ** LC["logc_DM"](lMh, "200")
r1, r0, rho0, rs, rhos, flag = sidm_core(lMh, cc, "200"); Rm = np.array([x["R"][0] for x in o])
RES["G10c"]["SIDM_core_info"] = dict(median_r1_kpc=float(np.median(r1)), median_r0_kpc=float(np.median(r0)), median_R_kpc=float(np.median(Rm)), frac_R_inside_r1=float(np.mean(Rm < r1)))
P(f"  SIDM (R1 median halo) at the HUDs: median r1 {np.median(r1):.2f} kpc, core r0 {np.median(r0):.2f} kpc, measured R {np.median(Rm):.2f} kpc; R < r1 for {np.mean(Rm < r1):.0%}")
# FDM soliton size at the HUDs (information): r_c = 1.6 kpc (m22)^-1 (M_h / 1e9)^(-1/3)
rc = 1.6 * (10 ** lMh / 1e9) ** (-1 / 3); RES["G10c"]["FDM_rc_info"] = dict(median_rc_kpc=float(np.median(rc)), frac_R_over_3rc=float(np.mean(Rm > 3 * rc)))
P(f"  FDM soliton r_c at the HUDs: median {np.median(rc):.3f} kpc; R > 3 r_c for {np.mean(Rm > 3 * rc):.0%} (NFW mass there, as frozen)")

# ------------------------------------------------------------------ MUTATE (a), (b), (c) on G10c rows
newton = float(np.median([np.log10(o["gobs"][0] / o["gbar"][0]) for o in GR["HUD"]]))
sf0 = float(np.median(np.log10([o["gobs"][0] for o in GR["HUD"]]) - law_ref(GR["HUD"], LAWS["SFDM_a0x0"])))
mg0 = float(np.median(np.log10([o["gobs"][0] for o in GR["HUD"]]) - law_ref(GR["HUD"], LAWS["MOG_alpha0"])))
RES["MUTATE"]["a_SFDM_a0x0"] = dict(median=sf0, newton=newton, equal=abs(sf0 - newton) <= 1e-12, moves=abs(sf0 - RES["G10c"]["SFDM"]["HUD"]["median"]) > 0.3)
RES["MUTATE"]["c_MOG_alpha0"] = dict(median=mg0, newton=newton, equal=abs(mg0 - newton) <= 1e-12)
a = run_halo(GR["HUD"][:20], "R1", sidm_mass(1e-12), 21)[1]; b = run_halo(GR["HUD"][:20], "R1", nfw_mass, 21)[1]
dmax = float(max(np.max(np.abs(x - y)) for x, y in zip(a, b)))
RES["MUTATE"]["b_SIDM_sigma0_equals_NFW"] = dict(max_abs=dmax, pass_=dmax <= 1e-6)
P(""); P(f"MUTATE (a) SFDM a0 x 0: HUD median {sf0:+.4f} vs Newton {newton:+.4f}; moves > 0.3 dex: {RES['MUTATE']['a_SFDM_a0x0']['moves']}")
P(f"MUTATE (b) SIDM sigma/m -> 0 vs NFW, same draws: max |d log g| {dmax:.1e}")
P(f"MUTATE (c) MOG alpha 0: HUD median {mg0:+.4f} vs Newton {newton:+.4f}")

# ------------------------------------------------------------------ G10a (PD1 / QX8 SPARC grader)
CL6 = os.path.join(REPO, "closure_2026_11_06"); sys.path.insert(0, os.path.join(CL6, "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                                  # noqa: E402
sys.argv = a_
GALS = Q8.load_sparc(); lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
PRE = {f: [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]) for T in (np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))] for f in ("canonical", "alt")}
def pooled(lgp_of):
    wr2 = wr = ws = 0.0
    for i, q in enumerate(GALS):
        lgp = lgp_of(i, q); OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        a2 = (Wm * r * r).sum(0); a1 = (Wm * r).sum(0); a0_ = Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0_, 1e-300))); wr2 += a2[k]; wr += a1[k]; ws += a0_[k]
    return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
def glaw(g, a0): return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
def mog_sph(q, al=MOG_AL, mu=MOG_MU):
    R = q["Rm"]; GB = np.maximum(q["GB"], 0.0); M = np.maximum.accumulate(GB * R[:, None] ** 2 / G, axis=0)
    dm = np.diff(np.vstack([np.zeros((1, M.shape[1])), M]), axis=0); s = np.concatenate([[R[0] / 2], 0.5 * (R[1:] + R[:-1])])   # shells at mid-radii
    r = R[:, None]; ss = s[None, :]; inner = ss < r
    shin = np.sinh(mu * ss) / (mu * ss); kin = (1 + mu * r) * np.exp(-mu * r) * shin / r ** 2
    kout = np.exp(-mu * ss) / (mu * ss) * (mu * r * np.cosh(mu * r) - np.sinh(mu * r)) / r ** 2
    K = np.where(inner, -al * kin, al * kout)                                            # (npts, nshells)
    Min = np.where(inner[:, :, None], dm[None, :, :], 0.0).sum(1)
    return G * ((1 + al) * Min / r ** 2 + np.einsum("ij,jk->ik", K, dm))
def eg_sph(q):
    R = q["Rm"]; GB = np.maximum(q["GB"], 0.0); M = GB * R[:, None] ** 2 / G; X = M * R[:, None]
    dX = np.gradient(X, R, axis=0); MD = np.sqrt(np.maximum(CL * H0_EG * R[:, None] ** 2 / (6 * G) * dX, 0.0))
    return GB + G * MD / R[:, None] ** 2
def halo_add(q, sig):
    lMs = math.log10(max(0.5 * q["meta"]["L36"] * 1e9, 1e3)); lM = float(np.interp(lMs, LC["REL_F"]["R1"], LC["LMG"])); c = 10 ** float(LC["logc_DM"](lM, "200"))
    Rk = q["R"]; Me = (M_sidm(Rk, np.array([lM] * len(Rk)), np.array([c] * len(Rk)), "200", sig)[0] if sig is not None else LC["Mhalo_enc"](Rk, lM, c, "200", "NFW"))
    return G * Me * MSUN / q["Rm"] ** 2
P(""); P("G10a: PD1 / QX8's SPARC grader (175 galaxies, Upsilon refit, pooled weighted rms; line 0.0660):")
pd = json.load(open(os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.json")))
for f in ("canonical", "alt"):
    r = pooled(lambda i, q: np.log10(np.maximum(glaw(q["GB"], A0[f]), 1e-300)) + PRE[f][i]); rec = pd[f]["P2_SPARC"]["L0"]["all"]["rms"]
    RES["K0"][f"G10a_formB_exact_{f}"] = dict(value=r["rms"], record=rec, pass_=abs(r["rms"] - rec) <= 1e-4)
    alg = pooled(lambda i, q: np.log10(np.maximum(glaw(q["GB"], A0[f]), 1e-300))); RES["G10a"][f"formB_algebraic_{f}"] = alg
    P(f"  K0 form B {f} with QX8's exact-field table: rms {r['rms']:.5f} vs PD1 L0 {rec:.5f} -> {'PASS' if abs(r['rms'] - rec) <= 1e-4 else 'FAIL'}; form B algebraic (like for like) rms {alg['rms']:.5f} mean {alg['mean']:+.4f}")
G10A = {"SFDM": lambda i, q: np.log10(np.maximum(g_sfdm(q["GB"]), 1e-300)),
        "EG": lambda i, q: np.log10(np.maximum(eg_sph(q), 1e-300)),
        "MOG": lambda i, q: np.log10(np.maximum(mog_sph(q), 1e-300)),
        "SIDM": lambda i, q: np.log10(np.maximum(np.maximum(q["GB"], 0) + halo_add(q, SIG_CGS)[:, None], 1e-300)),
        "LCDM_NFW_twin": lambda i, q: np.log10(np.maximum(np.maximum(q["GB"], 0) + halo_add(q, None)[:, None], 1e-300))}
for n, fn in G10A.items():
    r = pooled(fn); r["word"] = "PASSES" if r["rms"] <= 0.0660 else "FAILS"; RES["G10a"][n] = r
    P(f"  {n:14s} rms {r['rms']:.4f} mean {r['mean']:+.4f} -> {r['word']}")
# MOG point-mass check: one shell at s -> 0 reproduces F_mog (internal)
qq = dict(Rm=np.array([1, 2, 5, 10, 20]) * KPC, GB=(G * 1e10 * MSUN / (np.array([1, 2, 5, 10, 20]) * KPC) ** 2)[:, None])
gm = mog_sph(qq)[:, 0]; ref = qq["GB"][:, 0] * F_mog(qq["Rm"]); RES["K1"]["MOG_shell_point_limit_maxrel"] = float(np.max(np.abs(gm / ref - 1)))

# ------------------------------------------------------------------ K1
RES["K1"]["SFDM_a0"] = dict(value=A_SF, paper=0.87e-10, pass_=abs(A_SF / 0.87e-10 - 1) <= 0.05)
RES["K1"]["EG_aM"] = dict(value=A_EG, quoted=1.13e-10, pass_=abs(A_EG / 1.13e-10 - 1) <= 0.01)
RES["K1"]["MOG_Ginf_over_G"] = dict(value=float(F_mog(1e30)), paper=9.89, range_kpc=1 / (MOG_MU * KPC), pass_=abs(F_mog(1e30) - 9.89) <= 1e-9)
RES["K1"]["FDM_rc_1e9"] = dict(value=1.6 * (1e9 / 1e9) ** (-1 / 3), paper=1.6, pass_=True)
lMt, ct = np.array([10.5, 11.0]), np.array([12.0, 10.0]); r1, r0, rho0, rs, rhos, fl = sidm_core(lMt, ct, "200")
xs = r1 / r0; Miso = 4 * math.pi * rho0 * r0 ** 3 * xs ** 2 * np.interp(xs, XI, DPSI); Mn = 4 * math.pi * rhos * rs ** 3 * LC["fnfw"](r1 / rs)
riso = rho0 * np.exp(-np.interp(xs, XI, PSI)); rn = rhos / ((r1 / rs) * (1 + r1 / rs) ** 2)
RES["K1"]["SIDM_continuity"] = dict(mass_rel=float(np.max(np.abs(Miso / Mn - 1))), rho_rel=float(np.max(np.abs(riso / rn - 1))), r1_kpc=r1.tolist(), r0_kpc=r0.tolist(), pass_=float(np.max(np.abs(Miso / Mn - 1))) <= 1e-3 and float(np.max(np.abs(riso / rn - 1))) <= 1e-3)
# EG general formula -> point-mass closed form
rr = np.geomspace(1, 1000, 50) * KPC; Mp = 1e11 * MSUN * np.ones_like(rr); MD = np.sqrt(CL * H0_EG * rr ** 2 / (6 * G) * np.gradient(Mp * rr, rr)); MDc = rr * np.sqrt(CL * H0_EG * 1e11 * MSUN / (6 * G))
RES["K1"]["EG_point_closed_form"] = dict(max_rel=float(np.max(np.abs(MD / MDc - 1))), pass_=float(np.max(np.abs(MD / MDc - 1))) <= 1e-6)
P(""); P("K1: " + "; ".join(f"{k} {json.dumps(v, default=float)[:140]}" for k, v in RES["K1"].items()))

# ------------------------------------------------------------------ analytic rows (G1, G2, G3, G6) for MOG and EG (as-isolated beside)
GMs = 1.32712440018e20
def mog_anom_frac(r, al=MOG_AL): return float(F_mog(r, al) - 1)
# G1: Galaxy's tidal field at the Sun, MOG minus Newton (point mass 6e10 Msun at 8.2 kpc), radial tidal eigenvalue
Mmw, d = 6e10 * 1.98847e30 * G, 8.2 * KPC
def tide(fn, dd=d, h=1e-4): return abs((fn(dd * (1 + h)) - fn(dd * (1 - h))) / (2 * h * dd))
tN = tide(lambda x: Mmw / x ** 2); tM = tide(lambda x: Mmw / x ** 2 * F_mog(x))
sunY = MOG_AL * MOG_MU ** 2 * GMs / 2                                      # Sun's own Yukawa term (radial, constant to leading order)
RES["analytic"]["G1_MOG"] = dict(tidal_newton=tN, tidal_mog=tM, anomalous=abs(tM - tN), line=5.2e-27, sun_yukawa_acc=sunY, word="PASSES" if abs(tM - tN) <= 5.2e-27 else "FAILS")
# G3: fractional anomaly at 0.39-9.6 AU vs W1's gamma band (D1)
fr = max(mog_anom_frac(x * AU) for x in (0.387, 1.0, 1.524, 5.2, 9.58))
RES["analytic"]["G3_MOG"] = dict(max_frac_anomaly=fr, band=2.5e-5, word="PASSES" if fr <= 2.5e-5 else "FAILS")
# G2: 20 kAU binary, 1.5 Msun total
r20 = 20000 * AU; gN20 = 1.5 * GMs / r20 ** 2
RES["analytic"]["G2_MOG"] = dict(gamma_v_minus_1=math.sqrt(1 + mog_anom_frac(r20)) - 1, word="FAILS (Newtonian)")
RES["analytic"]["G2_EG_as_isolated"] = dict(gN=gN20, gamma_v=math.sqrt(float(g_eg_point(gN20)) / gN20), note="beside only: EG's stated validity excludes non-isolated systems")
# G6: Pal 4, M ~ 3e4 Msun, r ~ 3 r_h ~ 70 pc
rP = 70 * PC; gP = 3e4 * GMs / rP ** 2
RES["analytic"]["G6_MOG"] = dict(frac_anomaly=mog_anom_frac(rP), word="PASSES" if mog_anom_frac(rP) <= 0.01 else "FAILS")
RES["analytic"]["G6_EG_as_isolated"] = dict(gN=gP, boost=float(g_eg_point(gP)) / gP, note="beside only")
P(""); P("Analytic rows: " + "; ".join(f"{k} {json.dumps(v, default=float)[:160]}" for k, v in RES["analytic"].items()))
RES["constants"] = dict(A_SF=A_SF, A_EG=A_EG, MOG_alpha=MOG_AL, MOG_mu_per_kpc=0.042, SIDM_sigma_cm2_g=SIG_CGS, SIDM_t_age_Gyr=T_AGE)
json.dump(RES, open(os.path.join(HERE, "rvl1_g10.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else (bool(x) if isinstance(x, np.bool_) else float(x)))
open(os.path.join(HERE, "rvl1_g10.out"), "w").write("\n".join(OUT) + "\n")
