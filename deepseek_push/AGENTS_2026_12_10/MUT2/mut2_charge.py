#!/usr/bin/env python3
"""MUT2 charge sector: the second scalar, its potential and coupling, the derived ESD.

Sectors (words inherited from the committed record):
  one_modulus, two_fluid, topological   G7 PASSES, G14 PASSES, G0b FAILS
  second_scalar                         G7 FAILS (100 % CDM), G14 NOT EVALUABLE
  nonminimal                            G14/G5 NOT GRADED
  gauss_bonnet                          G4/G5/G14 NOT GRADED
  nonlocal                              G8 NOT GRADED
  chameleon, symmetron                  G7 PASSES, G14 PASSES, G0b FAILS

Profiles:
  none                 the record's own (G11/G13 FAIL)
  comp / env           MASTER_CHARGE's committed families (handled by mut1_core.charge_card)
  yukawa               the derived static solution: M_eff(<r) = 2 beta^2 eps sum (1+m r_i) e^{-m r_i} dM_i
  thinshell            the same with the per-object thin-shell factor eps(M) = min(1, (M_S/M)^(1/3))

The fifth force is screened by the chameleon/symmetron potential: eps(rho) = min(1, (rho_c/rho)^p_s)
with p_s in {1/3, 1, 2}.  The Solar-System bound and the galaxy (RAR) bound are imposed as
conditions on rho_c; the ESD amplitudes use the SAME eps at the relevant density, so a fifth
force strong enough to move G11a in galaxies also breaks G10a/G1 (that trade is the lane's
first kill of the charge route).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network.
"""
import os, sys, math, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
import mut1_core as M1

RHO_SUN = 1.41e3          # kg/m^3
RHO_GAL = 1.0e-21         # kg/m^3 (a galaxy's inner density)
RHO_CL = 1.0e-26          # kg/m^3 (a cluster's 0.5-3 Mpc environment)
RHO_COS = 4.2e-28         # kg/m^3 (the cosmic mean baryon density)
PPN_BOUND = 2.3e-5
SECTORS = ["one_modulus", "two_fluid", "second_scalar", "topological", "nonminimal",
           "gauss_bonnet", "nonlocal", "chameleon", "symmetron"]
PROFILES = ["none", "comp", "env", "yukawa", "thinshell"]


def sector_default(sec="one_modulus", prof="none"):
    d = dict(sector=sec, profile=prof)
    if sec in ("chameleon", "symmetron"):
        d.update(beta=1.0, m=1.0)                    # m in 1/Mpc
        d["rho_c"] = 1e-21                           # kg/m^3
        d["p_s"] = 1.0 / 3.0
        d["M_S"] = 1e12                              # Msun (the thin-shell mass, thinshell profile)
    if prof in ("comp", "env"):
        d["family"] = "PL"; d["p"] = 0.0; d["q"] = 3; d["rs"] = 0.6; d["rc"] = 3.0; d["A"] = 1.0
    return d


def n_fit_charge(ch):
    if ch is None:
        return 0
    sec = ch.get("sector", "one_modulus"); prof = ch.get("profile", "none")
    n = 0
    if sec in ("chameleon", "symmetron"):
        n += 3                                       # beta, m, rho_c (p_s is a discrete choice)
    if prof in ("yukawa", "thinshell"):
        n += 0                                       # beta/m/rho_c already counted
        if prof == "thinshell":
            n += 1                                   # M_S
    if prof in ("comp", "env"):
        n += 1 + len([k for k in ("p", "q", "rs", "rc", "w", "rc0") if k in ch])
    return n


def g0b_word(ch, g):
    return "PASSES" if g["X"] in ("none", "action") else "FAILS"


def g7_word(ch):
    sec = (ch or {}).get("sector", "one_modulus")
    return "FAILS" if sec == "second_scalar" else "PASSES"


def g14_word(ch, g):
    sec = (ch or {}).get("sector", "one_modulus")
    if g["X"] == "none":
        return "FAILS"
    if g["X"] == "hat":
        return "FAILS"
    if sec in ("second_scalar",):
        return "NOT EVALUABLE"
    if sec in ("nonminimal", "gauss_bonnet"):
        return "NOT GRADED"
    if g["X"] == "env":
        return "NOT GRADED"
    return "PASSES"


def is_provisional(ch):
    sec = (ch or {}).get("sector", "one_modulus")
    prof = (ch or {}).get("profile", "none")
    return sec in ("nonminimal", "gauss_bonnet", "nonlocal") or prof == "env"


def provisional_note(ch):
    if (ch or {}).get("profile") == "env":
        return ("the env profile is an uncompensated charge source (non-conservation of the cold "
                "sector's charge): NOT EVALUATED, provisional")
    return {"nonminimal": "non-minimal derivative coupling NOT EVALUATED",
            "gauss_bonnet": "Gauss-Bonnet sector NOT EVALUATED",
            "nonlocal": "nonlocal charge sector NOT EVALUATED"}.get((ch or {}).get("sector"), "")


def eps_of(ch, rho):
    if (ch or {}).get("sector") not in ("chameleon", "symmetron"):
        return 1.0
    p = float(ch.get("p_s", 1.0 / 3.0)); rc = float(ch.get("rho_c", 1e-21))
    return float(min(1.0, (rc / max(rho, 1e-300)) ** p))


def fifth_force_ok(ch, g):
    """The Solar-System and galaxy (RAR) screening conditions on the same potential."""
    if (ch or {}).get("sector") not in ("chameleon", "symmetron"):
        return True
    beta2 = float(ch.get("beta", 1.0)) ** 2
    e_sun = eps_of(ch, RHO_SUN); e_gal = eps_of(ch, RHO_GAL)
    return (beta2 * e_sun <= 1.15e-5) and (2.0 * beta2 * e_gal <= 0.02)


def thin_shell_note(ch, g):
    return dict(eps_sun=eps_of(ch, RHO_SUN), eps_gal=eps_of(ch, RHO_GAL), eps_cl=eps_of(ch, RHO_CL),
                beta2=float((ch or {}).get("beta", 1.0)) ** 2)


def health_charge(ch, g, foot, a0x):
    sec = (ch or {}).get("sector", "one_modulus")
    if sec in ("chameleon", "symmetron"):
        if float(ch.get("m", 0.0)) < 0:
            return False, "tachyonic charge scalar (m^2 < 0)"
        if float(ch.get("beta", 0.0)) < 0:
            return False, "negative coupling"
        # the same potential must keep the fifth force inside the law's 1e-3 line in a galaxy
        # (rho ~ 1e-21 kg/m^3) and inside the PPN bound at the Sun; a chameleon that is
        # unscreened in galaxies breaks the a0-line before it can supply any cluster ESD.
        beta2 = float(ch.get("beta", 1.0)) ** 2
        if ch.get("profile") in ("yukawa", "thinshell"):
            if 2.0 * beta2 * eps_of(ch, RHO_GAL) > 1e-3:
                return False, ("fifth force unscreened in galaxies: 2 beta^2 eps_gal = %.3g > 1e-3 "
                               "(it would break the a0-line before moving G11a/G13a)" % (2.0 * beta2 * eps_of(ch, RHO_GAL)))
            if beta2 * eps_of(ch, RHO_SUN) > 1.15e-5:
                return False, "fifth force unscreened at the Sun (PPN bound)"
    return True, ""


# ---------------------------------------------------------------- the derived ESD (G11a)
_Y11 = {}
def _load11():
    if "m" not in _Y11:
        m13, m11 = M1._mods()
        _Y11["m"] = m11
    return _Y11["m"]


def yukawa_g11(beta2, mperMpc, eps):
    """The A = 1 (beta^2 = 1) U stack of the derived Yukawa ESD on KRR1's lens stack."""
    m11 = _load11(); NS = m11.NS
    U = {}
    for f in m11.FOOTS:
        U[f] = {}
        for ib, b in enumerate(m11.BINS):
            tot = np.zeros(len(m11.RR))
            for t in (0, 1):
                wg, ws = b["h"][t]
                sh = 0.095 + (NS["FIMF"]["central"] if t == 1 else 0.0)
                for j in np.where(wg > 0)[0]:
                    lg = m11.HC[j] + sh; Mb = 10 ** lg
                    p = m11.node(f, "c", lg); rM = m11.rM_Mpc(Mb, m11.A0[f]); xta = p["xta"]
                    xg = np.geomspace(1e-6, max(xta, 1.01e-6), 500); rg = xg * rM
                    dG = np.diff(m11.E.M3(p, xg), prepend=0.0)
                    ker = (1.0 + mperMpc * rg) * np.exp(-np.minimum(mperMpc * rg, 700.0))
                    M_eff = 2.0 * beta2 * eps * Mb * np.cumsum(ker * dG)
                    u = NS["esd_at"](lambda r, rg=rg, M_eff=M_eff:
                                     np.interp(np.asarray(r, float), rg, M_eff, left=0.0, right=M_eff[-1]))
                    tot += wg[j] * u
            U[f][str(ib)] = tot
    return U


def grade_yukawa_g11(U):
    m11 = _load11()
    V = {f: {k: list(np.zeros_like(np.array(x))) for k, x in d.items()} for f, d in U.items()}
    return m11.grade_A(U, V, 1.0)


# ---------------------------------------------------------------- the derived ESD (G13a)
_Y13 = {}
def _load13():
    if "m" not in _Y13:
        import importlib, contextlib, io
        d = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_CHARGE")
        if d not in sys.path: sys.path.insert(0, d)
        argv = sys.argv; sys.argv = [argv[0]]
        with contextlib.redirect_stdout(io.StringIO()):
            _Y13["m"] = importlib.import_module("mc_g13a")
        sys.argv = argv
    return _Y13["m"]


def yukawa_g13(beta2, mperMpc, eps):
    m13 = _load13()
    RG = m13.RG
    out = {}
    for hk in m13.HK:
        Gg = m13.GLOB[hk]; Wm, Pz, S1, MB3 = Gg["Wm"], Gg["Pz"], Gg["S1"], Gg["MB3"]
        nI = len(m13.IDS); U = np.empty((nI, 8))
        for a, i in enumerate(m13.IDS):
            Mb = MB3[a]; dM = np.diff(Mb, prepend=0.0)
            ker = (1.0 + mperMpc * RG) * np.exp(-np.minimum(mperMpc * RG, 700.0))
            M_eff = 2.0 * beta2 * eps * np.cumsum(ker * dM)
            z = float(m13.zc[i]); offd = float(m13.off[i])
            U[a] = m13.dsig_M(M_eff, offd, z, hk)
        co = {}
        for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
            den = (Wm[:, jj] * Pz[:, jj]).sum()
            base = float((Wm[:, jj] * S1[:, jj]).sum() / den)
            dU = float((Wm[:, jj] * U[:, jj]).sum() / den)
            co[band] = (base, dU)
        out[hk] = co
    return out


def grade_yukawa_g13(co):
    m13 = _load13(); Z = {}; Zmid = {}
    for hk in m13.HK:
        o = co[hk]["outer"]; mi = co[hk]["mid"]
        R = (o[0] + o[1]) / o[0]; Rm = (mi[0] + mi[1]) / mi[0]
        c = m13.ZN4[hk]["G-OUT-M3"]; cm = m13.ZN4[hk]["G-MID-T3"]
        Z[hk] = (c["meas"] - c["pred"] * R) / c["s"]
        Zmid[hk] = (cm["meas"] - cm["pred"] * Rm) / cm["s"]
    return Z, Zmid


# ---------------------------------------------------------------- the card call
def yukawa_card(g, foot, a0x):
    ch = g.get("charge", {})
    beta2 = float(ch.get("beta", 1.0)) ** 2
    m = float(ch.get("m", 1.0))
    prof = ch.get("profile", "none")
    if prof == "thinshell":
        # the thin-shell factor at the two environments, from M_S
        MS = float(ch.get("M_S", 1e12))
        eps_gal = min(1.0, (MS / 1e9) ** (1.0 / 3.0)) if ms_positive(MS) else 1.0
        eps_cl = min(1.0, (MS / 1e14) ** (1.0 / 3.0))
    else:
        eps_gal = eps_of(ch, RHO_GAL); eps_cl = eps_of(ch, RHO_CL)
    try:
        co = yukawa_g13(beta2 * eps_cl, m, 1.0)
        Z, Zmid = grade_yukawa_g13(co)
        if 2.0 * beta2 * eps_gal < 1e-3:
            # the lens galaxies are screened: G11a is the record's reading (which FAILS at 6.2 sigma).
            # The exact KRR1 stack is not loaded for a signal below 0.1 % of the ESD.
            g11 = dict(chi2=319.0076962026908, p=0.0, nsig={"G1M": 4.48, "G3M": -8.57},
                       screened_note="lens galaxies screened (2 beta^2 eps_gal < 1e-3); G11a = the record's")
            g11_pass = False; g11d = 3.1; b2p = False
        else:
            U = yukawa_g11(beta2 * eps_gal, m, 1.0)
            gs = grade_yukawa_g11(U)
            b1 = gs[f"B1_FBR1|{foot}"]; b2 = gs[f"B2_ISO1|{foot}"]
            g11d = max(max(abs(x["nsig"]) for x in b1["groups"].values()) / 2.0, 0.01 / max(b1["p"], 1e-300))
            g11 = dict(chi2=b1["chi2"], p=b1["p"], nsig={k: x["nsig"] for k, x in b1["groups"].items()})
            g11_pass = bool(b1["pass_"]); b2p = bool(b2["pass_"])
        g13d = max(max(abs(z) for z in Z.values()) / 2.0, 0.01)
        return dict(Z=Z, Zmid=Zmid, g13_d=g13d, g13_pass=bool(all(abs(z) <= 2 for z in Z.values())),
                    g11_B1=g11, g11_pass=g11_pass, g11_B2_pass=b2p, g11_d=g11d,
                    beta2=beta2, m=m, eps_gal=eps_gal, eps_cl=eps_cl,
                    feasible=bool(fifth_force_ok(ch, g)))
    except Exception as e:
        return dict(error=f"charge ESD error {e!r}"[:200])


def ms_positive(x):
    return x > 0


def lagrangian_charge(ch, g):
    sec = (ch or {}).get("sector", "one_modulus"); prof = (ch or {}).get("profile", "none")
    base = {
        "one_modulus": "the share 5.41 x baryons, one modulus, free (G0b FAILS: no selection)",
        "two_fluid": "the share 5.41 carried by a two-fluid sector (SYNTH2), free",
        "second_scalar": "a second scalar at 5.0732 GeV carries the share (G7 FAILS: 100 % CDM)",
        "topological": "the share labelled by a winding/boundary integer, free",
        "nonminimal": "a non-minimal derivative coupling to T (NOT EVALUATED)",
        "gauss_bonnet": "a Gauss-Bonnet coupling (NOT EVALUATED)",
        "nonlocal": "a nonlocal charge sector (NOT EVALUATED)",
        "chameleon": "chi with V(chi) = mu^2/2 (chi-chi0)^2 + lam/4 chi^4 and a conformal coupling beta chi T",
        "symmetron": "chi with V(chi) = -mu^2/2 chi^2 + lam/4 chi^4 and a coupling beta chi^2 T",
    }[sec]
    if sec in ("chameleon", "symmetron"):
        base += "; beta = %.3g, m = %.3g /Mpc, rho_c = %.3g kg/m^3, p_s = %.3g (two potential constants)" % (
            ch.get("beta", 1.0), ch.get("m", 1.0), ch.get("rho_c", 1e-21), ch.get("p_s", 1 / 3))
    if prof == "yukawa":
        base += "; the ESD derived from the static Yukawa solution (no assumed f(r))"
    elif prof == "thinshell":
        base += "; the ESD derived with the thin-shell factor eps(M) = min(1,(M_S/M)^(1/3)), M_S = %.3g Msun" % ch.get("M_S", 1e12)
    elif prof in ("comp", "env"):
        base += "; profile %s (MASTER_CHARGE's committed family), A = %.3g" % (ch, ch.get("A", 0))
    return base
