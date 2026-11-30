#!/usr/bin/env python3
"""REB1 Part A / Part C for row 41 (CRITERIA.md de2b605e3e, AMENDMENTS.md A1): the gas lanes re-run under the adopted
rule-6 layout. Library + the ESZ1 / EUC21 and EXR1 harnesses + the SI hand check KA-H.
The lanes' own functions are imported read-only; only the gas body is replaced:
 (i)  the solve: the adopted engines (subclasses of EUC4's GasEngine and EUC8's Lens2) add M_b P[D](R_E / r_M) (slow)
      or take the baryons Newtonian plus M_b P[C_ref] (fast), M_b = B_star M_star + M_gas;
 (ii) the field in the hydrostatic integral: g_lawS(g_N) + G M_b D(r / r_M) / r^2 (slow) or g_N + G M_b C_ref / r^2 (fast).
  nice -n 19 python3 -I -B reb1_gas.py --lane esz1|euc21|exr1|exr1_inmask|kah [--mutate]
Writes runs/gas_<lane>[_MUTATE].json. kappa = 1/2 and 5.41 FITTED. Cold dark energy, never a particle. Adopts nothing."""
import os, sys, csv, json, math, time, io, shutil, contextlib, builtins
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import reb1_common as C                                               # noqa: E402
RL, REPO = C.RL, C.REPO
D12 = os.path.join(REPO, "closure_2026_11_12")
for _d in ("EUC1_eclipse_saturation_ceiling", "EUC4_wide_lenses", "EUC8_wide_lens_residual_profile", "ESZ1_wide_lens_gas_pressure", "EXR1_wide_lens_xray_cusp"):
    sys.path.insert(0, os.path.join(D12, _d))
for _k in ("ESZ1_MUTATE", "EUC1_MUTATE", "EUC4_MUTATE", "EUC8_MUTATE", "EXR1_MUTATE", "EUC5_MUTATE"): os.environ.pop(_k, None)
import euc1 as E                                                      # noqa: E402
import esz1 as Z                                                      # noqa: E402
G4, L8 = Z.G4, Z.L8
G, MSUN, KPC = E.G, E.MSUN, E.KPC
NS = RL.xj1(); G_l, Msun_l, A0_l = NS["S"]["G"], NS["S"]["Msun"], NS["S"]["A0"]
ESZ1D = os.path.join(D12, "ESZ1_wide_lens_gas_pressure"); EXR1D = os.path.join(D12, "EXR1_wide_lens_xray_cusp")
EUC21D = os.path.join(REPO, "closure_2026_11_14", "EUC21_mask_mass_gas_lane_reread")
MASK_TABLES = [os.path.join(REPO, "closure_2026_11_13", "EUC17_mask_aperture_mass_reread", "euc17_masks.csv"),
               os.path.join(REPO, "closure_2026_11_14", "EUC19_grade_b_mask_table", "euc19_masks.csv")]
LNJ = {r["unique_identifier"]: r for r in csv.DictReader(open(RL.MEMB_CSV, newline=""))}
FOOTS = C.FOOTS; SM = {"canonical": "s_model_can", "alt": "s_model_alt"}

# ------------------------------------------------------------------ configuration of the adopted body
GC = dict(mode="law", shift=0.0, memb="EUC20", T=None)
def footing(a0):
    ft = RL.footing_of(E, a0)
    if ft is None: raise RuntimeError("a0 matches no footing")
    return ft
def lmb(Mb_kg): return np.log10(np.maximum(np.asarray(Mb_kg, float), 1e-300) / MSUN) + GC["shift"]
def term(Mb_kg, RE, z, ft, branch):
    """projected adopted addition inside R_E (kg): slow M_b P[D] (table Q), fast M_b P[C_ref] (table R)."""
    lMl = lmb(Mb_kg); Mbl = 10.0 ** lMl * Msun_l; rM = np.sqrt(G_l * Mbl / A0_l[ft]); u = RE / rM; lu = np.log10(u); T = GC["T"][ft]
    if branch == "slow": return Mbl * RL.interp3(T["Q"], lMl, z, lu) * u * u
    return Mbl * 10.0 ** RL.interp3(T["R"], lMl, z, lu)

class AGas(G4.GasEngine):
    def __init__(self, RE, Re, n, Ms, rc, z):
        super().__init__(RE, Re, n, Ms, rc); self.RE_, self.Ms_, self.z_ = (np.asarray(v, float) for v in (RE, Ms, z)); self.branch = "law"
    def M2D(self, Mg, Bs, a0, law):
        if self.branch == "law" or law != "S": return super().M2D(Mg, Bs, a0, law)
        ft = footing(a0); Mg = np.broadcast_to(np.asarray(Mg, float), (self.N,)); Mb = Bs * self.Ms_ + Mg
        if self.branch == "slow": return super().M2D(Mg, Bs, a0, law) + term(Mb, self.RE_, self.z_, ft, "slow")
        return super().M2D(Mg, Bs, 1.0e-30, law) + term(Mb, self.RE_, self.z_, ft, "fast")
class AL2(L8.Lens2):
    def __init__(self, RE, Re, n, Ms, z):
        super().__init__(RE, Re, n, Ms); self.RE_, self.Ms_, self.z_ = (np.asarray(v, float) for v in (RE, Ms, z)); self.branch = "law"
    def M2D(self, Bs, A, gx, a0):
        if self.branch == "law": return super().M2D(Bs, A, gx, a0)
        ft = footing(a0); A = np.broadcast_to(np.asarray(A, float), (self.N,)); Mb = Bs * self.Ms_ + A
        if self.branch == "slow": return super().M2D(Bs, A, gx, a0) + term(Mb, self.RE_, self.z_, ft, "slow")
        return super().M2D(Bs, A, gx, 1.0e-30) + term(Mb, self.RE_, self.z_, ft, "fast")
def engines_a(RE, Re, n, Ms, z):
    L2 = AL2(RE, Re, n, Ms, z)
    return {"B30": AGas(RE, Re, n, Ms, 30.0 * KPC, z), "B100": AGas(RE, Re, n, Ms, 100.0 * KPC, z), "L2": L2, "gx2": L2.gx("2.0")}
def solve_branch(fam, eng, RE, Re, n, Ms, Mt, Bs, a0, branch):
    for k in ("B30", "B100", "L2"): eng[k].branch = branch
    try: return Z.solve_gas(fam, RE, Re, n, Ms, Mt, Bs, a0, eng)          # ESZ1's own solve (esz1.py:223-228)
    finally:
        for k in ("B30", "B100", "L2"): eng[k].branch = "law"

class Lenses:
    """the lane's lenses: arrays and the ids (for membership)."""
    def __init__(self, ids, z, RE, Re, n, Ms, ra=None, dec=None):
        self.ids, self.z, self.RE, self.Re, self.n, self.Ms, self.ra, self.dec = list(ids), z, RE, Re, n, Ms, ra, dec; self.N = len(z)
        self.eng = engines_a(RE, Re, n, Ms, z)
        self.smod = {ft: np.array([float(LNJ[i][SM[ft]]) if i in LNJ else np.nan for i in self.ids]) for ft in FOOTS}
        self.Mcom = np.array([10.0 ** float(LNJ[i]["log_Mstar_common"]) * MSUN if i in LNJ else np.nan for i in self.ids])
        self.e20 = {ft: np.array([i in s for i in self.ids]) for ft, s in RL.membership().items()}

def body(L, fam, Mt, Bs, a0):
    """gas mass (kg) and the fast mask under GC; with the per-lens slow / fast solutions and speeds (Part C)."""
    if GC["mode"] == "law":
        return dict(Mg=solve_branch(fam, L.eng, L.RE, L.Re, L.n, L.Ms, Mt, Bs, a0, "law"), fast=np.zeros(L.N, bool))
    ft = footing(a0)
    Ms_ = solve_branch(fam, L.eng, L.RE, L.Re, L.n, L.Ms, Mt, Bs, a0, "slow"); Mf_ = solve_branch(fam, L.eng, L.RE, L.Re, L.n, L.Ms, Mt, Bs, a0, "fast")
    with np.errstate(invalid="ignore"):
        ss = L.smod[ft] * ((Bs * L.Ms + Ms_) / L.Mcom) ** (1.0 / 3.0); sf = L.smod[ft] * ((Bs * L.Ms + Mf_) / L.Mcom) ** (1.0 / 3.0)
    ss = np.where(np.isfinite(ss), ss, 0.0); sf = np.where(np.isfinite(sf), sf, 0.0)
    fast = {"EUC20": L.e20[ft], "P": ss >= 1.0, "F": (ss >= 1.0) | (sf >= 1.0), "S": (ss >= 1.0) & (sf >= 1.0)}[GC["memb"]]
    cls = dict(consistent_slow=int(np.sum((ss < 1) & (sf < 1))), consistent_fast=int(np.sum((ss >= 1) & (sf >= 1))),
               two_way=int(np.sum((ss < 1) & (sf >= 1))), none=int(np.sum((sf < 1) & (ss >= 1))))
    return dict(Mg=np.where(fast, Mf_, Ms_), fast=fast, s_slow=ss, s_fast=sf, classes=cls, Mg_slow=Ms_, Mg_fast=Mf_)

def field(L, fam, r, Mg, Bs, a0, fast, gs0):
    """enclosed gas, density and the total field (N x Nr) on the lane's radial grid r."""
    Menc, rho = Z.gas_body(fam, Mg, r)
    gN = Bs * gs0 + G * Menc / r[None, :] ** 2
    g = E.g_law(gN, a0, "S")
    if GC["mode"] == "law": return Menc, rho, g
    ft = footing(a0); lMl = lmb(Bs * L.Ms + Mg)
    for i in range(L.N):
        Mbl = 10.0 ** lMl[i] * Msun_l
        if fast[i]:
            Rf = RL.reference(ft, float(lMl[i]), float(L.z[i])); x = r / Rf["rM"]
            g[i] = gN[i] + G_l * Mbl * np.asarray(Rf["C"](x), float) / r ** 2
        else:
            Ly = RL.layout(ft, float(lMl[i]), float(L.z[i])); x = r / Ly["rM"]
            g[i] = g[i] + C.TWIN * G_l * Mbl * np.asarray(Ly["D"](x), float) / r ** 2
    return Menc, rho, g

# ------------------------------------------------------------------ catalogue and the in-mask correction (EUC21's)
def catalogue(inmask):
    rows, _ = E.load(C.DATA); E.OUT.clear()
    if inmask:
        R = {}
        for t in MASK_TABLES:
            for r in csv.DictReader(open(t, newline="")):
                if r["has_mask"] == "1": R[r["unique_identifier"]] = float(r["mask_radius_arcsec"])
        for r in rows:                                                # euc21_run.py:43-47, 52-57 (scale 1.0)
            rm = R.get(r["id"])
            if rm is None or not (r["te"] > 0.0) or not (r["n"] > 0.0): continue
            r["lm"] = r["lm"] - math.log10(float(E.M2D_frac(rm, r["te"], r["n"])))
    radec = {}
    for r in csv.DictReader(open(os.path.join(C.DATA, "eclipse_dr1_catalogue_key_v20261103.csv"), newline="", encoding="utf-8")):
        radec[r["unique_identifier"]] = (E.fl(r["ra"]), E.fl(r["dec"]))
    S, _ = E.select(rows, ("A", "B")); S = sorted([r for r in S if np.isfinite(radec[r["id"]]).all()], key=lambda r: r["id"])
    return S, radec

def lenses_from(rows, radec):
    _, z, RE, Re, n, lm = E.build(rows)
    return Lenses([r["id"] for r in rows], z, RE, Re, n, 10.0 ** lm * MSUN, np.array([radec[r["id"]][0] for r in rows]), np.array([radec[r["id"]][1] for r in rows]))

# ------------------------------------------------------------------ ESZ1 / EUC21 (Compton-y)
def esz1_lane(lane):
    inmask = lane == "euc21"; base = os.path.join(EUC21D, "runs", "primary") if inmask else ESZ1D
    RESc = json.load(open(os.path.join(base, "esz1_results.json"))); PL = list(csv.DictReader(open(os.path.join(base, "esz1_per_lens.csv"), newline="")))
    S, radec = catalogue(inmask); byid = {r["id"]: r for r in S}
    Wl = [r for r in PL if r["is_W"] == "1"]; rows = [byid[r["unique_identifier"]] for r in Wl]
    L = lenses_from(rows, radec); MW = Z.Model(L.ra, L.dec, L.z, L.RE, L.Re, L.n, L.Ms)
    fin = lambda k: np.array([r[k] != "" for r in Wl]); fp, fc = fin("value_2arcmin_primary"), fin("value_2arcmin_cib")
    gA = np.array([r["grade"] == "A" for r in Wl]); zl = np.array([float(r["z_l"]) for r in Wl])
    SETS = {"primary": (0, fp), "CIB-deprojected map": (0, fc), "theta_d 1.5 arcmin": (1, fp), "theta_d 3.0 arcmin": (2, fp),
            "grade A only": (0, gA & fp), "z_l <= 0.6 only": (0, (zl <= 0.6) & fp)}
    MEAS = {"primary": RESc["partG"]["primary"]}; MEAS.update(RESc["partG"]["brackets"])
    Mt = math.pi * L.RE ** 2 * E.EUCLID.sigcr(L.z, L8.zs_case(L.z, "far")); Bs = 10.0 ** 0.10
    out = dict(N=L.N, fam={}, per_lens={}, body={})
    for nm, a0 in E.FOOT.items():
        for fam in Z.FAMS:
            b = body(L, fam, Mt, Bs, a0); rout = Z.FAMDEF[fam][2]; r = Z.grid(rout)[0]
            Menc, rho, g = field(L, fam, r, b["Mg"], Bs, a0, b["fast"], MW.gs0[rout])
            Pr = Z.pressure(r, rho, g); cap = np.einsum("tim,im->ti", MW.q[rout], Pr * (Z.MU / Z.MUE))   # esz1.py:213-216
            out["per_lens"]["%s|%s" % (nm, fam)] = ["%.4e" % v for v in cap[0]]
            out["body"]["%s|%s" % (nm, fam)] = dict(Mg_med=float(np.median(b["Mg"] / MSUN)), frac_zero=float(np.mean(b["Mg"] <= 0)), n_fast=int(b["fast"].sum()),
                                                     classes=b.get("classes"), Mg_med_slow_branch=float(np.median(b["Mg_slow"] / MSUN)) if "Mg_slow" in b else None)
            for sname, (t, sel) in SETS.items():
                pmin = float(cap[t][sel].mean())
                out["fam"]["%s|%s|%s" % (sname, nm, fam)] = dict(pred_min=pmin, N_sel=int(sel.sum()), meas=MEAS[sname]["meas"], sigma=MEAS[sname]["sigma"],
                                                                 word=Z.fam_word(MEAS[sname]["meas"], MEAS[sname]["sigma"], pmin))
    out["word"] = {sname: {nm: Z.lane_word({fam: out["fam"]["%s|%s|%s" % (sname, nm, fam)]["word"] for fam in Z.FAMS}, MEAS[sname]["N"], True) for nm in E.FOOT} for sname in SETS}
    # KA-G1 material: committed numbers
    com = {}
    for sname in SETS:
        src = RESc["partG"]["primary"] if sname == "primary" else RESc["partG"]["brackets"][sname]
        for nm in E.FOOT:
            for fam in Z.FAMS: com["%s|%s|%s" % (sname, nm, fam)] = src["fam"]["%s|%s" % (nm, fam)]["pred_min"]
    out["committed_pred_min"] = com
    out["committed_per_lens"] = {"%s|%s" % (nm, fam): [r["pred_min_%s_%s" % (fam, nm)] for r in Wl] for nm in E.FOOT for fam in Z.FAMS}
    return out

# ------------------------------------------------------------------ EXR1 (eRASS1), reading A1 by exr1_a1.py itself
def exr1_lane(inmask, run_dir):
    import exr1 as X1
    ext = os.path.join(REPO, "_external_data", "exr1_erass1")
    A = dict(np.load(os.path.join(EXR1D, "exr1_arrays.npz"))); ids = [str(x) for x in A["ids"]]
    S, radec = catalogue(inmask); byid = {r["id"]: r for r in S}; rows = [byid[i] for i in ids]
    L = lenses_from(rows, radec); NT = L.N
    eg = np.geomspace(0.04, 40.0, 6001); AP = X1.Apec(os.path.join(ext, "atomdb", "atomdb_v3.1.3"), eg)          # exr1.py:257-258
    RS = X1.Resp(os.path.join(ext, "srcprod_180135_00004", "x")); ecf_mine = RS.ecf_pl()
    NHI = {(r["kind"], r["id"]): float(r["NHI_cm2"]) for r in csv.DictReader(open(os.path.join(ext, "fetch", "nh_table.csv"), newline=""))}
    nhi = np.array([NHI[("W", i)] for i in ids]); DAT = E.EUCLID.DA(L.z); DLT = DAT * (1.0 + L.z) ** 2 * X1.CM
    Rsp = {fac: [X1.Lensresp(AP, RS, ecf_mine, L.z[i], DLT[i], fac * nhi[i]) for i in range(NT)] for fac in (2.0, 1.0)}   # exr1.py:314-315
    rap = np.minimum(X1.AP_TH * X1.ARCSEC * DAT, X1.RT)
    SETS = {"primary": ("far", 0.10, 0.1, 2.0, "ap", "RE"), "Z = 0 (H and He only)": ("far", 0.10, 0.0, 2.0, "ap", "RE"), "Z = 0.3": ("far", 0.10, 0.3, 2.0, "ap", "RE"),
            "N_H = 1 x N_HI": ("far", 0.10, 0.1, 1.0, "ap", "RE"), "point source": ("far", 0.10, 0.1, 2.0, "pt", "RE"), "r_in = R_E/2": ("far", 0.10, 0.1, 2.0, "ap", "RE2"),
            "r_in = 1 kpc": ("far", 0.10, 0.1, 2.0, "ap", "1kpc"), "Z = 1.0 (reported)": ("far", 0.10, 1.0, 2.0, "ap", "RE"),
            "central source (reported)": ("central", 0.10, 0.1, 2.0, "ap", "RE"), "b* = 0 (reported)": ("far", 0.0, 0.1, 2.0, "ap", "RE")}   # exr1.py:316-320
    RIN = {"RE": L.RE, "RE2": 0.5 * L.RE, "1kpc": np.full(NT, 1.0 * KPC)}
    r = Z.grid(300.0)[0]; gs0 = G * L.Ms[:, None] * E.M3D_frac(r[None, :], L.Re[:, None], L.n[:, None]) / r[None, :] ** 2
    def body_x(case, bs, a0):                                          # exr1.py:155-165, with (i) and (ii)
        Mt = math.pi * L.RE ** 2 * E.EUCLID.sigcr(L.z, L8.zs_case(L.z, case))
        b = body(L, "G2", Mt, 10.0 ** bs, a0)
        Menc, rho, g = field(L, "G2", r, b["Mg"], 10.0 ** bs, a0, b["fast"], gs0)
        b.update(r=r, Pr=Z.pressure(r, rho, g)); return b
    BOD, EMW, PRED, INFO = {}, {}, {}, {}
    def pred_of(W_, Zm, fac, apf): return np.array([apf * float(W_[i] @ Rsp[fac][i].comb(Rsp[fac][i].fcat, Zm)) for i in range(NT)])   # exr1.py:322-323
    for nm, a0 in X1.FOOT.items():
        for sname, (case, bs, Zm, fac, apm, rin) in SETS.items():
            if (nm, case, bs) not in BOD: BOD[(nm, case, bs)] = body_x(case, bs, a0)
            bd = BOD[(nm, case, bs)]; rout = rap if apm == "ap" else np.full(NT, X1.RT); kk = (nm, case, bs, apm, rin)
            if kk not in EMW: EMW[kk] = X1.em_weights(AP, bd["Mg"], bd["r"], bd["Pr"], RIN[rin], rout)
            PRED[(nm, sname)] = pred_of(EMW[kk], Zm, fac, X1.AP_FAC if apm == "ap" else 1.0)
        bd = BOD[(nm, "far", 0.10)]
        INFO[nm] = dict(Mg_med=float(np.median(bd["Mg"] / MSUN)), frac_zero=float(np.mean(bd["Mg"] <= 0)), n_fast=int(bd["fast"].sum()), classes=bd.get("classes"))
    keys = {("pred|%s|%s" % k).replace("/", " over "): v for k, v in PRED.items()}
    ka = {k: float(np.max(np.abs(keys[k] / np.where(A[k] != 0, A[k], 1.0) - np.where(A[k] != 0, 1.0, 0.0)))) for k in keys}
    os.makedirs(run_dir, exist_ok=True); B = dict(A); B.update(keys)
    np.savez_compressed(os.path.join(run_dir, "exr1_arrays.npz"), **B)
    shutil.copyfile(os.path.join(EXR1D, "exr1_results.json"), os.path.join(run_dir, "exr1_results.json"))
    src = os.path.join(EXR1D, "exr1_a1.py"); text = open(src).read(); os.environ.pop("EXR1_A1_MUTATE", None); buf = io.StringIO(); code = 0
    try:
        with contextlib.redirect_stdout(buf): exec(compile(text, src, "exec"), {"__name__": "__main__", "__file__": os.path.join(run_dir, "exr1_a1.py"), "__builtins__": builtins})
    except SystemExit as ex: code = ex.code
    A1 = json.load(open(os.path.join(run_dir, "exr1_a1_results.json")))
    return dict(N=NT, info=INFO, ka_pred_maxrel=ka, a1_exit=code, A1=A1["readings"]["A1"], R_word=A1["readings"]["R"]["word"],
                pred_mean={k: float(np.minimum(v, 1e-12).mean()) for k, v in keys.items()})

# ------------------------------------------------------------------ KA-H: SI hand check by an independent route
def ka_h():
    """one slow and one fast W lens of EUC21's set (G2, canonical, least setting): projected mass inside R_E by quad over
    t (r = R_E cosh t) of M_tot(r) / cosh^2 t, M_tot from the law-S field and XJ1's profile_E / Mph taken directly;
    pressure at R_E by quad of rho g."""
    from scipy.integrate import quad
    from scipy.special import gammainc
    S, radec = catalogue(True); byid = {r["id"]: r for r in S}
    PL = [r for r in csv.DictReader(open(os.path.join(EUC21D, "runs", "primary", "esz1_per_lens.csv"), newline="")) if r["is_W"] == "1"]
    rows = [byid[r["unique_identifier"]] for r in PL]; L = lenses_from(rows, radec); nm, a0 = "canonical", E.FOOT["canonical"]
    Mt = math.pi * L.RE ** 2 * E.EUCLID.sigcr(L.z, L8.zs_case(L.z, "far")); Bs = 10.0 ** 0.10
    GC.update(mode="adopted", shift=0.0, memb="EUC20"); b = body(L, "G2", Mt, Bs, a0)
    r = Z.grid(300.0)[0]; gs0 = G * L.Ms[:, None] * E.M3D_frac(r[None, :], L.Re[:, None], L.n[:, None]) / r[None, :] ** 2
    Menc, rho, g = field(L, "G2", r, b["Mg"], Bs, a0, b["fast"], gs0); Pr = Z.pressure(r, rho, g)
    cs = np.where((~b["fast"]) & (b["Mg"] > 0))[0]; cf = np.where(b["fast"] & (b["Mg"] > 0))[0]
    if not len(cf): cf = np.where(b["fast"])[0]
    picks = {"slow": int(cs[len(cs) // 2]) if len(cs) else None, "fast": int(cf[0]) if len(cf) else None}
    out = {}
    for br, i in picks.items():
        if i is None: out[br] = dict(ok=False, note="no lens of this branch"); continue
        RE, Re, n, Ms, z, Mg = L.RE[i], L.Re[i], L.n[i], L.Ms[i], L.z[i], b["Mg"][i]; RT = Z.RT
        Mb = Bs * Ms + Mg; lMb = math.log10(Mb / MSUN); Mbl = 10.0 ** lMb * Msun_l
        X, xs, xta, xf, rM = NS["halo"](nm, lMb, z)
        if br == "slow":
            _, M3, inf = NS["profile_E"](nm, lMb, z, "k3"); cold = lambda x: float(np.asarray(M3(np.array([x])), float)[0] - NS["Mph"](np.array([x]))[0])
            kinks = [min(inf["xset"], inf["xt"]) * rM, xta * rM]
        else:
            _, CR, _ = NS["profile_E"](nm, lMb, z, 0.0); cold = lambda x: float(np.asarray(CR(np.array([x])), float)[0]); kinks = [xta * rM]
        def Mbar(rr):                                                  # stars (Prugniel-Simien, EUC1's M3D_frac) + r^-2 gas
            return Bs * Ms * float(E.M3D_frac(np.array([rr]), Re, n)[0]) + Mg * min(rr, RT) / RT
        def Mtot(rr):
            gN = G * Mbar(rr) / rr ** 2
            gl = gN if br == "fast" else 0.5 * gN * (1.0 + math.sqrt(1.0 + 4.0 * a0 / gN))
            return gl * rr ** 2 / G + Mbl * cold(rr / rM)
        rmax = 1.0e6 * KPC; Tm = math.acosh(rmax / RE)
        brk = sorted(set([math.acosh(k / RE) for k in kinks + [RT] if RE < k < rmax]))
        m2d = quad(lambda t: Mtot(RE * math.cosh(t)) / math.cosh(t) ** 2, 0.0, Tm, limit=800, points=brk, epsabs=0, epsrel=1e-7)[0] + Mtot(rmax) * (1.0 - math.tanh(Tm))
        rel_m = m2d / Mt[i] - 1.0
        rho = lambda rr: Mg / (4.0 * math.pi * RT * rr ** 2)
        pk = sorted(set([math.log(k) for k in kinks if RE < k < RT]))
        P_RE = quad(lambda lr: rho(math.exp(lr)) * G * Mtot(math.exp(lr)) / math.exp(lr), math.log(RE), math.log(RT), limit=800, points=pk or None, epsabs=0, epsrel=1e-8)[0]
        P_h = float(np.exp(np.interp(math.log(RE), np.log(r), np.log(np.maximum(Pr[i], 1e-300)))))
        out[br] = dict(id=L.ids[i], Mt_kg=float(Mt[i]), M2D_quad_kg=m2d, rel_M2D=rel_m, P_quad_Pa=P_RE, P_harness_Pa=P_h, rel_P=P_h / P_RE - 1.0,
                       ok=bool(abs(rel_m) < 1e-3 and abs(P_h / P_RE - 1.0) < 1e-3))
    GC.update(mode="law")
    return out

# ------------------------------------------------------------------ driver
MODES = dict(law=("law", 0.0, "EUC20"), adopted=("adopted", 0.0, "EUC20"), Mm=("adopted", -0.3, "EUC20"), Mp=("adopted", 0.3, "EUC20"),
             memb_P=("adopted", 0.0, "P"), memb_F=("adopted", 0.0, "F"), memb_S=("adopted", 0.0, "S"))
if __name__ == "__main__":
    lane = sys.argv[sys.argv.index("--lane") + 1]; t0 = time.time(); GC["T"] = C.tables(); tag = "_MUTATE" if C.MUT else ""
    if lane == "kah":
        res = ka_h()
    else:
        modes = ["law", "adopted"] if C.MUT else list(MODES)
        if lane == "exr1_inmask": modes = ["law", "adopted", "memb_P"]
        res = {}
        for md in modes:
            GC.update(mode=MODES[md][0], shift=MODES[md][1], memb=MODES[md][2]); t1 = time.time()
            res[md] = esz1_lane(lane) if lane in ("esz1", "euc21") else exr1_lane(lane == "exr1_inmask", os.path.join(HERE, "runs", "%s_%s%s" % (lane, md, tag)))
            print(f"[{lane}] {md} done [{time.time() - t1:.0f} s]", file=sys.stderr, flush=True)
    res["_meta"] = dict(lane=lane, mutate=C.MUT, wall_s=round(time.time() - t0, 1))
    json.dump(res, open(os.path.join(HERE, "runs", "gas_%s%s.json" % (lane, tag)), "w"), indent=1, default=float)
    print(f"[{lane}] written [{time.time() - t0:.0f} s]")
