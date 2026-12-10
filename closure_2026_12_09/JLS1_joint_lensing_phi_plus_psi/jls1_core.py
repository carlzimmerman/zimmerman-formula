"""JLS1 core (FROZEN_CRITERIA.md sections 1-3): candidate potentials as equivalent masses, light from M_L = (M_phi + M_psi) / 2.

- kernels: the anti-Yukawa shell transform (d2 slip, c disformal), the cold redistribution (e2), a uniform sheet (e1/K3);
- G11a: the record's harness (EFG1 prefix as WEB1 loads it; rule 6 at P9, R6cX, CENTRAL, a1, c_F 0.013) with M3_formB patched
  to rule 6's M3 + Delta M_L for every body the harness builds;
- G13a: MASTER_CHARGE `mc_g13a` (ZN4's cells, `dsig_M` per cluster), banded as MUT2's `yukawa_g13`.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import contextlib, importlib, io, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CHG = 5.41
FOOTS = ("canonical", "alt")
HK_OF = {"canonical": "h0672", "alt": "h0686"}          # the CLOSURE_SHEET's order (+4.41 / +4.07)


# ---------------------------------------------------------------- kernels (r in Mpc, m in 1/Mpc)
def _K(r, s, m):
    """Yukawa enclosed-force kernel of a unit shell at s, read at r: r^2 dPhi_Yuk/dr / G per unit shell mass."""
    r = np.asarray(r, float)[:, None]; s = np.asarray(s, float)[None, :]
    mr = m * r; ms = m * s
    # s < r : sinh(ms)/(ms) (1+mr) e^{-mr}
    msc = np.maximum(ms, 1e-300)
    sh = np.where(ms < 1e-6, 1.0 + ms * ms / 6.0, np.sinh(np.minimum(ms, 30.0)) / msc)
    out_small = sh * np.exp(-np.minimum(mr, 700.0))
    out_big = np.exp(np.minimum(ms - mr, 0.0)) / (2.0 * msc)               # ms >= 30: sinh ~ e^{ms}/2
    Kout = np.where(ms < 30.0, out_small, out_big) * (1.0 + mr)
    # s > r : -e^{-ms} (mr cosh(mr) - sinh(mr)) / (ms)
    g_small = mr ** 3 / 3.0 + mr ** 5 / 30.0
    mrc = np.minimum(mr, 30.0)
    g_mid = (mrc * np.cosh(mrc) - np.sinh(mrc)) * np.exp(-np.minimum(ms, 700.0))
    g_big = np.exp(np.minimum(mr - ms, 0.0)) * (mr - 1.0) / 2.0              # mr >= 30
    gin = np.where(mr < 1e-2, g_small * np.exp(-np.minimum(ms, 700.0)), np.where(mr < 30.0, g_mid, g_big))
    Kin = -gin / msc
    return np.where(s <= r, Kout, Kin)


TG = np.geomspace(1e-6, 100.0, 1500)                                       # transform grid (Mpc)


def anti_yukawa(Mgrid, rgrid, rs):
    """A_rs[M](r) = M(r) - sum_s dm_s K(r, s); exact for spherical shells. Returns values on rgrid."""
    m = 1.0 / rs
    dm = np.diff(Mgrid, prepend=0.0)                                       # first entry = central point mass
    s = np.concatenate([[0.0], 0.5 * (rgrid[1:] + rgrid[:-1])])           # shell radii (point at s = 0)
    out = np.empty(len(rgrid)); B = 500
    for i in range(0, len(rgrid), B):
        with np.errstate(all="ignore"):                                    # unselected branches of np.where only
            K = _K(rgrid[i:i + B], s, m)
        assert np.isfinite(K).all()
        out[i:i + B] = Mgrid[i:i + B] - np.einsum("ij,j->i", K, dm)
    return out


def redistribution(r, r1, r2, rc):
    """Unit lobe in [r1, r2] minus the same mass in [r2, rc] (uniform densities): enclosed fraction."""
    r = np.asarray(r, float)
    lob = np.clip((r ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0.0, 1.0)
    dfc = np.clip((r ** 3 - r2 ** 3) / (rc ** 3 - r2 ** 3), 0.0, 1.0)
    return lob - dfc


def shape_radii(sh, r_ta):
    if sh["key"] == "T": return sh["x1"] * r_ta, sh["x2"] * r_ta, sh["xc"] * r_ta
    return sh["x1"], sh["x2"], sh["xc"]


# ---------------------------------------------------------------- G11a: the record's harness
def load_g11():
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "WEB1_nonlinear_environment_lensing"))
    import web1_harness
    H = web1_harness.load(); NS = H["NS"]; E = H["E"]; node = H["node"]
    # forked workers must not share a lazy zip handle (MASTER_CHARGE's note): make every npz table eager
    for ns in (H, NS, getattr(E, "__dict__", {})):
        for name, val in list(ns.items()):
            if isinstance(val, np.lib.npyio.NpzFile):
                ns[name] = {k: np.array(val[k]) for k in val.files}; val.close()
    M3_orig = NS["M3_formB"]

    def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):          # WEB1 / ISO1 / FBR1 verbatim
        if not str(sup).startswith("R6"): return M3_orig(f, Mb, z, k, sup, mult, t1)
        p = node(f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f])
        return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    NS["M3_formB"] = M3_rule6
    return dict(NS=NS, E=E, node=node, M3_rule6=M3_rule6)


def g11_dM(G, cand, f, Mb, sup):
    """Delta M_L(r) function for one body of the G11a harness (None = no change)."""
    if cand is None or cand["type"] == "zero": return None
    NS, node = G["NS"], G["node"]
    t = cand["type"]
    if t == "slip":                      # Delta M_L = eps A_rs[M3]
        base = G["M3_rule6"](f, Mb, 0.3, 3, sup)
        Mg = base(TG); D = cand["eps"] * (anti_yukawa(Mg, TG, cand["rs"]) - 0.0)
        return lambda r, D=D: np.interp(np.asarray(r, float), TG, D, left=0.0, right=D[-1])
    if t == "redis":
        p = node(f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); rta = p["xta"] * rM
        r1, r2, rc = shape_radii(cand["shape"], rta); amp = cand["A"] * CHG * Mb
        return lambda r, r1=r1, r2=r2, rc=rc, amp=amp: amp * redistribution(r, r1, r2, rc)
    if t == "point":                     # K2(ii): a point mass at the centre
        return lambda r, M=cand["M"]: np.full(np.shape(np.asarray(r, float)), M)
    if t == "uniform":                   # K3: a uniform-density sheet (rho = M / (4/3 pi R^3) out to the grid's end)
        return lambda r, c=cand["rho"]: c * 4.0 / 3.0 * math.pi * np.asarray(r, float) ** 3
    raise ValueError(t)


LEAN = True
def lean_components(NS, f):
    """The harness's `components` (KRR1 with EFG1's A2 a1 line) for model B, k 3, CENTRAL, R6cX, mult 1, returning only the
    terms `assemble(a="a1")` reads (base, a1, host); a2 and t1 are not computed. Checked against the full call (D1)."""
    model, k, sup, mult = "B", 3, "R6cX", 1.0
    dall = 0.095; dimf = NS["FIMF"]["central"]; res = []
    for b in NS["BINS"]:
        base = NS["lens_stack"](NS["lens_fun"](model, f, b["z"], k, sup, mult), b, dall, dimf)
        dnb = dall + 0.5 * dimf
        a1 = NS["nb_esd_ex"](NS["NCNT"][NS["BINS"].index(b)], model, f, k, b, dall, dimf, dnb, sup, mult)
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm
        Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"])
        host = NS["offset_esd"](NS["host_M3"](model, f, k, b["z"], 3 * Mg, sup, mult), 0.68 * Rh)
        res.append(dict(base=base, a1=a1, host=host))
    return res


def g11_vec(G, f, cand=None):
    """The record's G11a CENTRAL model vector with the candidate's M_L patched into every body."""
    NS = G["NS"]; base = G["M3_rule6"]

    def patched(f_, Mb, z, k, sup="S1", mult=1.0, t1=False):
        M0 = base(f_, Mb, z, k, sup, mult, t1)
        if not str(sup).startswith("R6"): return M0
        d = g11_dM(G, cand, f_, Mb, sup)
        if d is None: return M0
        return lambda r, M0=M0, d=d: M0(r) + d(r)
    NS["M3_formB"] = patched; NS["_cache"].clear()
    try:
        comp = lean_components(NS, f) if LEAN else NS["components"]("B", f, 3, "central", "R6cX", 1.0)
        v = NS["assemble"](comp, a="a1", cF=0.013)
        base_only = np.concatenate([c["base"] for c in comp])
    finally:
        NS["M3_formB"] = base; NS["_cache"].clear()
    return v, base_only


def g11_summ(G, v):
    g = G["NS"]["grade"](v); GR = G["NS"]["GROUPS"]
    return dict(chi2=g["chi2"], p=g["p"], row_pass=bool(g["pass_"]),
                groups={k: dict(A=g[k]["A"], sigma=g[k]["sigma"], logA=g[k]["logA"], nsig=g[k]["nsig"], inside=bool(g[k]["pass_"])) for k in GR})


# ---------------------------------------------------------------- G13a: ZN4's cell through mc_g13a
_M13 = {}
def load_g13():
    if "m" not in _M13:
        d = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE9", "MASTER_CHARGE")
        if d not in sys.path: sys.path.insert(0, d)
        a = sys.argv; sys.argv = [a[0]]
        with contextlib.redirect_stdout(io.StringIO()):
            _M13["m"] = importlib.import_module("mc_g13a")
        sys.argv = a
        m13 = _M13["m"]; info = {}
        for hk in m13.HK:
            rows = []
            for a_, i in enumerate(m13.IDS):
                Mbt, rta = m13.baryons_record(i, hk)
                rows.append(dict(rta=float(rta), Mb=float(Mbt[-1]) / m13.MSUN))
            info[hk] = rows
        _M13["info"] = info
    return _M13["m"], _M13["info"]


def g13_dM_L(m13, info, hk, a, cand):
    """Delta M_L (kg on m13.RG) of cluster a (index into IDS) for the candidate."""
    MB3 = m13.GLOB[hk]["MB3"][a]; S1 = (1.0 + CHG) * MB3
    t = cand["type"]
    if t == "zero": return np.zeros_like(MB3)
    if t == "slip":
        Mg = np.interp(TG, m13.RG, S1, left=0.0, right=S1[-1])
        D = anti_yukawa(Mg, TG, cand["rs"])
        return cand["eps"] * np.interp(m13.RG, TG, D)
    if t == "redis":
        rw = info[hk][a]; r1, r2, rc = shape_radii(cand["shape"], rw["rta"])
        return cand["A"] * CHG * rw["Mb"] * m13.MSUN * redistribution(m13.RG, r1, r2, rc)
    if t == "pair":                       # K1: explicit (Delta M_phi, Delta M_psi) arrays; light reads their mean
        dphi, dpsi = cand["phi"][hk][a], cand["psi"][hk][a]
        return 0.5 * (dphi + dpsi) if not cand.get("mutate_phi_only") else dphi
    if t == "uniform":
        return cand["rho_kg_m3"] * 4.0 / 3.0 * math.pi * m13.RM ** 3
    raise ValueError(t)


def g13_resp(cand):
    """Banded coefficients {hk: {outer: (base, dU), mid: (base, dU)}}, as MUT2's yukawa_g13."""
    m13, info = load_g13(); out = {}
    for hk in m13.HK:
        Gg = m13.GLOB[hk]; Wm, Pz, S1 = Gg["Wm"], Gg["Pz"], Gg["S1"]
        U = np.empty((len(m13.IDS), 8))
        for a, i in enumerate(m13.IDS):
            if cand["type"] == "redis":
                # D2: X2's project_floor interpolates log rho and floors rho <= 0, so a deficit cannot be projected as a
                # negative density. Lobe and deficit are projected separately as positive densities and subtracted
                # (MASTER_CHARGE's route for its compensated shells).
                rw = info[hk][a]; r1, r2, rc = shape_radii(cand["shape"], rw["rta"]); amp = cand["A"] * CHG * rw["Mb"] * m13.MSUN
                rg = m13.RG
                lob = amp * np.clip((rg ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0.0, 1.0)
                dfc = amp * np.clip((rg ** 3 - r2 ** 3) / (rc ** 3 - r2 ** 3), 0.0, 1.0)
                z_, o_ = float(m13.zc[i]), float(m13.off[i])
                U[a] = m13.dsig_M(lob, o_, z_, hk) - m13.dsig_M(dfc, o_, z_, hk)
                continue
            dM = g13_dM_L(m13, info, hk, a, cand)
            U[a] = m13.dsig_M(dM, float(m13.off[i]), float(m13.zc[i]), hk) if np.any(dM) else 0.0
        co = {}
        for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
            den = (Wm[:, jj] * Pz[:, jj]).sum()
            co[band] = (float((Wm[:, jj] * S1[:, jj]).sum() / den), float((Wm[:, jj] * U[:, jj]).sum() / den))
        out[hk] = co
    return out


def g13_Z(co, scale=1.0):
    m13, _ = load_g13(); Z = {}
    for hk in m13.HK:
        o, mi = co[hk]["outer"], co[hk]["mid"]
        c, cm = m13.ZN4[hk]["G-OUT-M3"], m13.ZN4[hk]["G-MID-T3"]
        Z[hk] = dict(out=(c["meas"] - c["pred"] * (1 + scale * o[1] / o[0])) / c["s"],
                     mid=(cm["meas"] - cm["pred"] * (1 + scale * mi[1] / mi[0])) / cm["s"])
    return Z
