#!/usr/bin/env python3
"""MBF9: one time-dependent run of part A (FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md A2-A3), phase 1 (radial plunge,
axisymmetric). Adapted from ../MBF5_hosted_numerics/mbf5_run.py (copied and extended; MBF5's file is not edited).

Scaled units G = M_b = a0 = 1, body frame, axis z = the fall direction (the host pulls the baryons along +z at x_e; the
host's held charge has Xi_host = phi_host = -x_e z, so it exerts no force on any charge). Starts (CANDIDATES section 3):
  rel    S-REL: the static EFE held state released at t = 0 (control)
  hold   held at rest (a_drive = 0): the static state must stay (control)
  cof    S-COF: isolated held charge inside D (radius R), MBF4's layer on D's surface, static EFE charge outside
  cofr   S-COF relaxed for 0.25 t_f with the charge inside D held to move with the baryons, then released
  slow   S-SLOW: a_drive = x_e min(1, t / T_r)
  form1  S-FORM1: baryon mass grows as min(1, t / T_g); no own charge at t = 0
  form2  S-FORM2: Plummer scale a(t) = a_f [10 - 9 min(1, t / T_c)]; bracket i (no own charge) or ii (the diffuse
         cloud's static EFE charge)
  relax  (L* only) damped relaxation of the line-47 state with the stiffness on, body held at rest; writes the cache
Back-reaction in every run: a_body = a_drive(t) + S(t) - S_ref, S = (baryon-weighted -d_z phi) - a_host (MBF5 selfb).
Writes runs/<tag>.json (runs/<tag>_MUTATE<k>.json under MBF9_MUTATE=k).
"""
import argparse
import json
import math
import os
import resource
import sys
import time

import numpy as np

VERBOSE = os.environ.get("MBF9_VERBOSE", "0") == "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mbf9_core as C  # noqa: E402

RES = {"lo": (0.08, 32), "hi": (0.053, 48), "xlo": (0.12, 24)}
SYSF = os.path.join(HERE, "mbf9_systems.json")
CACHE = os.path.join(HERE, "cache")


def law_s(gN):
    return C.law_g(gN, 1.0)


def tag_of(a):
    t = f"{a.sys}_{a.footing}_{a.screen}_{a.reading}_{a.start}"
    if a.start in ("cof", "cofr", "cofnl"):
        t += f"_R{a.R}"
    if a.start in ("slow", "form1", "form2"):
        t += f"_T{a.T:g}"
    if a.start == "form2":
        t += f"_{a.bracket}"
    if a.pert != "none":
        t += f"_{a.pert}"
    if a.stream:
        t += "_stream"
    t += f"_{a.res}"
    if a.rin_fac:
        t += f"_rin{a.rin_fac:g}"
    if a.layer_fac != 1.0:
        t += f"_layer{a.layer_fac:g}"
    if a.tagx:
        t += "_" + a.tagx
    return t


def system(a):
    sysd = json.load(open(SYSF))["systems"][f"{a.sys}|{a.footing}"]
    return sysd


def make_body(kind, M, aP):
    return C.PointBody(M) if kind == "point" else C.PlummerBody(M, aP)


def pull_b(model, grid, dd, phi, weights=None):
    """MBF5 selfb pull (+z) on the baryons: baryon-weighted -d_z phi over the grid plus the core baryons pulled by the
    box charge dd. weights: an unscaled baryon shape (used when the baryon mass is zero, S-FORM1 at t = 0)."""
    fr_, ft_ = grid.cell_grad(phi, model.outer_value())
    az = -(fr_ * grid.ct - ft_ * grid.st)
    if weights is None:
        wb, wcore = model.rho_b * grid.V, model.Mb_in
    else:
        wb, wcore = weights
    mg = float(wb.sum())
    # MBF9 fix (DEPARTURES D4): the core baryons also feel the host's uniform field a_host = -g_ext, as the grid
    # baryons do through -d_z phi; MBF5 left it out, which is a constant for a body of fixed shape (it cancels against
    # the reference), but drifts when baryons move into the core (S-FORM2 of the wide binary)
    return (float((wb * az).sum()) + wcore * (C.self_pull_z(grid, dd) - model.g_ext)) / (mg + wcore)


def omega_of(grid, rho, Xi, u_out):
    gr, gt = grid.cell_grad(Xi, u_out)
    x = np.hypot(gr, gt)
    om2 = C.FOURPIG * np.abs(rho) * x * (x + 2.0)
    return float(np.sqrt(om2.max())) if om2.size else 0.0


def cache_path(a, which, aP=None):
    s = f"{a.sys}_{a.footing}_{a.res}_rin{a.rin_fac:g}_{which}"
    if aP is not None:
        s += f"_a{aP:.6g}"
    return os.path.join(CACHE, s + "_Lstar.npz")


def static_states(a, grid, model, sysd, gammaL, kind, aP):
    """returns (m_efe, Min_efe, m_iso, Min_iso) for the body currently in the model; L*: the relaxed states."""
    held_efe = model.static_held()
    held_iso = model.static_held(isolated=True)
    if gammaL <= 0:
        return held_efe["m_held"], held_efe["M_in0"], held_iso["m_held"], held_iso["M_in0"], held_efe
    out = []
    for which in ("efe", "iso"):
        p = cache_path(a, which, aP)
        if not os.path.exists(p):
            raise SystemExit(f"missing relaxed L* state {os.path.basename(p)}: run --start relax first")
        z = np.load(p)
        out += [z["m"], float(z["M_in"])]
    return out[0], out[1], out[2], out[3], held_efe


def run(a):
    t0 = time.time()
    sysd = system(a)
    xe = sysd["xe_graded"]
    tf = sysd["t_f"]
    kind = sysd["kind"]
    dlnr, nt = RES[a.res]
    if kind == "point":
        aP = None
        rin = a.rin_fac if a.rin_fac else 0.3
    else:
        aP = sysd["a_scaled"]
        rin = (a.rin_fac if a.rin_fac else 0.05) * aP
    grid = C.Grid(rin, a.rout, dlnr, nt)
    gammaL = C.FOURPIG * sysd["Lstar_scaled"] ** 2 / 2.0 if a.screen == "Lstar" else 0.0
    # ---------------------------------------------------------------- body (final shape) and its static states
    a_final = aP
    if a.start == "form2":
        a_final = sysd["a_scaled"] if kind == "plummer" else 0.1
    body_final = make_body("point" if (kind == "point" and a.start != "form2") else "plummer", 1.0, a_final)
    model = C.Model(grid, body_final, muK=0.0, g_ext=-xe)
    u_out = model.outer_value()
    g_ext_r = model.g_ext * grid.ct * np.ones((grid.nr, 1))
    relax_mode = a.start == "relax"
    if relax_mode:
        return relax(a, grid, model, sysd, gammaL, aP, t0)
    m_efe, Min_efe, m_iso, Min_iso, held_efe = static_states(a, grid, model, sysd, gammaL, kind, a_final)
    rho_u = sysd["rhoG_scaled"]
    zeros = np.zeros((grid.nr, grid.nt))
    # reference fields of the static EFE state (f_EFE) and of the isolated state (f_iso, L*)
    Xs, Ps, _, _ = model.fields(m_efe, Min_efe, held_efe["psi"].copy(), held_efe["psi"].copy())
    gst_efe = C.radial_g(grid, Ps, u_out) - g_ext_r
    S_static = pull_b(model, grid, m_efe, Ps) - xe          # grid static self-pull of the EFE state
    Rg = [r for r in sysd["rgr_scaled"] if grid.rf[0] * 1.05 < r < grid.rf[-1]]
    # D radius
    R = None
    if a.start in ("cof", "cofr", "cofnl") or a.pert != "none":
        if a.R == "rt":
            R = sysd["r_t"]
        elif gammaL <= 0:
            R = sysd["r_t_law_bare"]
        else:
            R = rtlaw_lstar(grid, model, m_iso, Min_iso, xe)
        if R is None:
            out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, not_constructible=True,
                       reason="the isolated field nowhere reaches g_ext: D is empty (R = r_t,law undefined)",
                       runtime_s=time.time() - t0)
            save(out)
            print(out["tag"], "S-COF NOT CONSTRUCTIBLE:", out["reason"])
            return out
    extra_r = []
    if R is not None:
        extra_r = [0.5 * R, R]
    Rmeas = sorted(set(Rg + [r for r in extra_r if grid.rf[0] * 1.05 < r]))
    Rfine = [float(x) for x in np.geomspace(grid.rf[0] * 1.15, min(200.0, grid.rf[-1] / 3), 70)]
    Rall = sorted(set(Rmeas + Rfine))
    gst_s = C.sample(grid, gst_efe, Rall)
    gN = {r: float(body_final.gN(r)) for r in Rall}
    if gammaL > 0:
        Xi_i, Pi_i, _, _ = model.fields(m_iso, Min_iso, held_efe["psi"].copy(), held_efe["psi"].copy())
        giso_s = C.sample(grid, C.radial_g(grid, Pi_i, u_out) - g_ext_r, Rall)
        giso = {r: giso_s[r]["avg"] for r in Rall}
    else:
        giso = {r: float(law_s(gN[r])) for r in Rall}
    # ---------------------------------------------------------------- start
    info = {}
    a_host0 = xe
    M_in = Min_efe
    m0 = m_efe.copy()
    S_ref = S_static
    a_body0 = xe
    body = body_final
    bscale = 1.0
    jR = None
    Xi_guess = None
    if a.start in ("cof", "cofr"):
        jR = int(np.argmin(np.abs(grid.rf - R)))          # face index nearest to R
        R_eff = float(grid.rf[jR])
        inside = np.zeros((grid.nr, grid.nt), bool)
        inside[:jR] = True
        mu_e = xe / (1.0 + xe)
        s_amp = -3.0 * (1.0 - mu_e) * xe / C.FOURPIG * a.layer_fac      # sigma = s_amp cos(theta)
        # exact integral of cos(theta) over each theta cell times 2 pi R^2
        tf_ = grid.tf
        lay_mass = s_amp * 2 * math.pi * R_eff ** 2 * 0.5 * (np.sin(tf_[1:]) ** 2 - np.sin(tf_[:-1]) ** 2)
        layer = np.zeros((grid.nr, grid.nt))
        layer[jR - 1] += 0.5 * lay_mass / grid.V[jR - 1]
        layer[jR] += 0.5 * lay_mass / grid.V[jR]
        m_D = np.where(inside, m_iso, 0.0)
        m0 = m_D + layer + np.where(inside, 0.0, m_efe)
        M_in = Min_iso
        M_D = M_in + float((m_D * grid.V).sum())
        a_body0 = xe / (1.0 + M_D)
        info.update(R=R, R_eff=R_eff, jR=jR, M_D=M_D, mu_e=mu_e, layer_abs_mass=float(np.abs(lay_mass).sum()),
                    layer_net=float(lay_mass.sum()), a_body0_formula=a_body0,
                    M_D_analytic=(float(law_s(float(body_final.gN(R_eff)))) - float(body_final.gN(R_eff))) * R_eff ** 2
                    if gammaL <= 0 else None)
    elif a.start == "cofnl":
        # DEPARTURE variant (information): the layer that the non-linear hold equation itself needs for a screened
        # interior: Xi = Xi_iso + C inside D (no uniform part), the exterior hold problem solved with the EFE charge
        # outside, the layer = the flux mismatch in the last cell inside R, C chosen so that the layer's net is zero.
        jR = int(np.argmin(np.abs(grid.rf - R)))
        R_eff = float(grid.rf[jR])
        inside = np.zeros((grid.nr, grid.nt), bool)
        inside[:jR] = True
        mu_e = xe / (1.0 + xe)
        held_iso = model.static_held(isolated=True)
        lay_mass, Xi_nl, Cnl, nl_info = nl_layer(grid, model, held_iso["psi"], m_iso, Min_iso, m_efe, jR, held_efe)
        if lay_mass is None:
            out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, start_failed="non-linear layer: " + nl_info,
                       runtime_s=time.time() - t0)
            save(out)
            print(out["tag"], "START FAILED:", out["start_failed"])
            return out
        layer = np.zeros((grid.nr, grid.nt))
        layer[jR - 1] += lay_mass / grid.V[jR - 1]
        m_D = np.where(inside, m_iso, 0.0)
        m0 = m_D + layer + np.where(inside, 0.0, m_efe)
        M_in = Min_iso
        M_D = M_in + float((m_D * grid.V).sum()) + float(lay_mass.sum())
        a_body0 = xe / (1.0 + M_D)
        info.update(R=R, R_eff=R_eff, jR=jR, M_D=M_D, mu_e=mu_e, layer_abs_mass=float(np.abs(lay_mass).sum()),
                    layer_net=float(lay_mass.sum()), a_body0_formula=a_body0, nl_C=Cnl, nl=nl_info,
                    layer_vs_mbf4=float(np.abs(lay_mass).sum() / (3 * (1 - mu_e) * xe / C.FOURPIG * 2 * math.pi
                                                                   * R_eff ** 2)),
                    layer_profile=[round(float(x), 6) for x in lay_mass])
        Xi_guess = Xi_nl
    elif a.start == "form1":
        m0 = zeros.copy()
        M_in = 0.0
        bscale = 0.0
    elif a.start == "form2":
        body = make_body("plummer", 1.0, 10 * a_final)
        model.set_baryons(body, 1.0)
        if a.bracket == "ii":
            if gammaL > 0:
                z = np.load(cache_path(a, "efe", 10 * a_final))
                m0, M_in = z["m"], float(z["M_in"])
            else:
                hd = model.static_held()
                m0, M_in = hd["m_held"], hd["M_in0"]
                Xi_guess = hd["psi"]
        else:
            m0 = zeros.copy()
            M_in = 0.0
    if a.start == "form1":
        model.set_baryons(body_final, 0.0)
    shape_w = (body_final.rho(grid) * grid.V, body_final.m_in(grid.rf[0]))
    # perturbation p1: displace the charge inside D (layer included, core excluded) by 0.1 R toward -z
    if a.pert == "p1":
        dsp = m0 * 0.0
        dsp[:jR + 1] = m0[:jR + 1]
        dsp[jR] = layer[jR]          # cell jR holds the EFE charge plus half the layer: only the layer half moves
        rest = m0 - dsp
        tot = float((dsp * grid.V).sum())
        shifted = shift_z(grid, dsp, -0.1 * R)
        tot2 = float((shifted * grid.V).sum())
        shifted *= tot / tot2 if tot2 != 0 else 1.0
        info.update(p1_shift=-0.1 * R, p1_total=tot, p1_total_before_renorm=tot2)
        m0 = rest + shifted
    # fluids
    fluids = []
    V0 = sysd["W"] if a.stream else 0.0
    if a.reading == "MS":
        fl = C.Fluid(grid, m0.copy(), zeros.copy(), zeros.copy(), 0.0, 0.0)
        fl.inner_reflect = True
        fluids.append(fl)
        fluids.append(C.Fluid(grid, rho_u + zeros, -V0 + zeros, zeros.copy(), rho_u, -V0))
    else:
        if V0 != 0.0:
            r = grid.rc[:, None] * np.ones((1, grid.nt))
            wts = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
            avg_abs = (np.abs(m0) * wts[None, :]).sum(axis=1)
            below = np.nonzero(avg_abs < max(rho_u, 1e-300))[0]
            r_eq = float(grid.rc[below[0]]) if len(below) else float(grid.rf[-1])
            S_ = r * r / (r * r + r_eq * r_eq)
            Sp = 2 * r * r_eq * r_eq / (r * r + r_eq * r_eq) ** 2
            vr = -V0 * grid.ct * (S_ + r * Sp)
            vt = V0 * S_ * grid.st
            vz = vr * grid.ct - vt * grid.st
            vR = vr * grid.st + vt * grid.ct
            info["r_eq"] = r_eq
        else:
            vz, vR = zeros.copy(), zeros.copy()
        fl = C.Fluid(grid, rho_u + m0, vz, vR, rho_u, -V0)
        fl.inner_reflect = a.core == "reflect"
        fluids.append(fl)

    def drho():
        tot = sum(f.rho for f in fluids)
        return tot - rho_u, tot

    # ---------------------------------------------------------------- schedules
    T = a.T * tf

    def a_host(t):
        if a.pert == "p2" and t < sysd["t_peri"]:
            return xe * sysd["p2_factor"]
        return xe

    def a_drive(t):
        if a.start == "hold":
            return 0.0
        if a.start == "slow":
            return a_host(t) * min(1.0, t / T)
        return a_host(t)

    def baryons_at(t):
        if a.start == "form1":
            return body_final, min(1.0, t / T)
        if a.start == "form2":
            return make_body("plummer", 1.0, a_final * (10.0 - 9.0 * min(1.0, t / T))), 1.0
        return body_final, 1.0

    t_relax = 0.25 * tf if a.start == "cofr" else 0.0
    tend = a.tend * tf if a.tend > 0 else 10.0 * tf
    if a.start in ("slow", "form1", "form2"):
        tend += T
    if a.pert == "p2":
        tend += sysd["t_peri"]
    tend += t_relax
    # ---------------------------------------------------------------- t = 0 fields
    d, tot = drho()
    model.g_ext = -a_host(0.0)
    u_out = model.outer_value()
    model.a_body = a_body0 if a.start in ("cof", "cofr", "cofnl") else a_drive(0.0)
    if a.start == "form1":
        model.a_body = a_drive(0.0)
    breakdown = None
    if a.start == "form1" or (a.start == "form2" and a.bracket == "i"):
        # MBF9 (departure, core): with no own charge the solver's relative residual has no scale; for these starts
        # only, the hold solver's normalisation gets the source of one body mass (4 pi G M_b), so its absolute
        # tolerance is the one it has in the runs with a held charge; the t = 0 host field is solved from the
        # uniform field with up to 200 Newton steps (as the static states)
        model.hold.scale_floor = C.FOURPIG * 1.0
        Xi_guess, rn_h, it_h = model.hold.solve(model.g_ext * grid.Z, np.zeros((grid.nr, grid.nt)), 0.0,
                                                model.outer_value(), tol=model.hold_tol, maxit=200)
        info.update(host_field_solve=dict(residual=rn_h, iterations=it_h))
    try:
        Xg = Xi_guess if Xi_guess is not None else held_efe["psi"].copy()
        Xi, phi, rnx, itx = model.fields(d, M_in, Xg.copy(), held_efe["psi"].copy())
    except RuntimeError as exc:
        out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, start_failed=str(exc), info=info,
                   runtime_s=time.time() - t0)
        save(out)
        print(out["tag"], "START FAILED:", exc)
        return out
    # S_ref: the static self-pull reference
    if a.start in ("cof", "cofr", "cofnl"):
        S_ref = S_static
        S0 = pull_b(model, grid, d, phi) - a_host(0.0)
        info["backreaction_a0"] = a_drive(0.0) + S0 - S_ref
    elif a.start == "form1":
        S_ref = pull_b(model, grid, d, phi, weights=shape_w) - a_host(0.0)
    else:
        S_ref = pull_b(model, grid, d, phi) - a_host(0.0)
    info["S_ref"] = S_ref
    info["S_static_grid_selfpull_over_gext"] = S_static / xe
    Fz, FR = model.force(Xi, phi)
    # residual at release (S-COF: inside D, the layer cells; S-REL: the same masks with the primary R)
    if jR is not None:
        info["residual"] = residual(grid, Fz, FR, m0, jR, xe)
        if gammaL > 0:                       # with the stiffness force -gamma_L grad rho_+ included (L* runs)
            Pz0, PR0, _ = C.stiff_force(grid, drho()[1], gammaL)
            info["residual_with_stiffness"] = residual(grid, Fz + Pz0, FR + PR0, m0, jR, xe)
    elif a.residual_R and a.start == "rel":
        jj = int(np.argmin(np.abs(grid.rf - (sysd["r_t_law_bare"] or sysd["r_t"]))))
        info["residual_REL_same_mask"] = residual(grid, Fz, FR, m0, jj, xe)
    if a.only_t0:
        out = dict(tag=tag_of(a) + "_t0", args=vars(a), mutate=C.MUTATE_MODE, info=info, hold_res=rnx,
                   runtime_s=time.time() - t0)
        save(out)
        print(out["tag"], json.dumps(info))
        return out
    omega = omega_of(grid, m0, Xi, u_out)
    dtf = a.dtf if a.dtf else min(0.5 / max(omega, 1e-30), a.dtf_cap)
    # reference g of the unperturbed co-falling state (f_rel)
    gcof0 = None
    if a.start in ("cof", "cofr", "cofnl"):
        if a.pert != "none":
            mU = m0_unperturbed(grid, m_iso, m_efe, layer, jR)
            _, phU, _, _ = model.fields(mU, M_in, Xi.copy(), phi.copy())
            gcof0 = C.sample(grid, C.radial_g(grid, phU, u_out) - g_ext_r, Rall)
        else:
            gcof0 = C.sample(grid, C.radial_g(grid, phi, u_out) - g_ext_r, Rall)
    mask_D = None
    if a.start == "cofr":
        mask_D = np.zeros((grid.nr, grid.nt), bool)
        mask_D[:jR] = True

    def measure():
        g_ext_now = model.g_ext * grid.ct * np.ones((grid.nr, 1))
        gnow = C.radial_g(grid, phi, model.outer_value()) - g_ext_now
        gs = C.sample(grid, gnow, Rall)
        fe, fi, fr = {}, {}, {}
        for r in Rall:
            fe[r] = (gs[r]["avg"] - gN[r]) / (gst_s[r]["avg"] - gN[r])
            fi[r] = (gs[r]["avg"] - gN[r]) / (giso[r] - gN[r])
            if gcof0 is not None:
                fr[r] = (gs[r]["avg"] - gN[r]) / (gcof0[r]["avg"] - gN[r])
        return fe, fi, fr

    def r_cross(fmap, rmax):
        rs = None
        for r in reversed(Rfine):
            if r > rmax:
                continue
            if fmap[r] < 0.5:
                rs = r
            else:
                break
        return rs

    series = []
    t = 0.0
    V = V0
    step, nfield = 0, 0
    passed = 0.0
    t_next_field = dtf
    t_next_out = 0.0
    max_res = rnx
    abody = model.a_body
    hmin_r, hmin_t = grid.hmin_r, grid.hmin_t
    rmax_read = 5.0 * max(Rmeas) if Rmeas else 50.0
    while True:
        if t >= t_next_out - 1e-12 or t >= tend - 1e-12:
            fe, fi, fr = measure()
            m_own = float((fluids[0].rho * grid.V).sum()) if a.reading == "MS" else None
            rec = dict(t=round(t, 5), f_efe={f"{r:.5g}": round(fe[r], 5) for r in Rmeas},
                       f_iso={f"{r:.5g}": round(fi[r], 5) for r in Rmeas}, a_body=round(abody, 7),
                       a_over_gext=round(abody / xe, 5), M_in=M_in, hold_res=rnx, own_charge_in_box=m_own,
                       r_s=r_cross(fe, rmax_read))
            if gcof0 is not None:
                rec["f_rel"] = {f"{r:.5g}": round(fr[r], 5) for r in Rmeas}
                rec["r_e"] = r_cross(fr, 5.0 * R)
            series.append(rec)
            t_next_out += a.dtout
            if t >= tend - 1e-12:
                break
        if time.time() - t0 > a.wallcap:
            breakdown = dict(t=t, error=f"wall-time cap {a.wallcap:.0f} s reached")
            break
        Fz_t, FR_t = Fz, FR
        cs_rate = 0.0
        if gammaL > 0:
            _, tot_now = drho()
            Pz, PR, cs = C.stiff_force(grid, tot_now, gammaL)
            Fz_t, FR_t = Fz + Pz, FR + PR
            cs_rate = float(np.max(cs / np.minimum(hmin_r, hmin_t)))
        rate = max([f.max_rate() for f in fluids] + [1e-30]) + cs_rate
        fmag = float(np.max(np.hypot(Fz_t, FR_t)))
        hmin = float(np.min(np.minimum(hmin_r, hmin_t)))
        dt = a.cfl / rate
        if fmag > 0:
            dt = min(dt, a.cfl * math.sqrt(hmin / fmag))
        dt = min(dt, t_next_field - t, t_next_out - t, tend - t)
        dt = max(dt, 1e-12)
        if VERBOSE and step % 2000 == 0:
            print(f"step {step} t {t:.5f} dt {dt:.3e} rate {rate:.3e} fmag {fmag:.3e} hmin {hmin:.3e} dtf {dtf:.3e} "
                  f"V {V:.3e}", flush=True)
        for f in fluids:
            absorbed = f.step(dt, Fz_t, FR_t)
            if a.core == "pass" and f is fluids[0] and a.reading != "MS":
                passed += absorbed
            else:
                M_in += absorbed
        if mask_D is not None and t < t_relax:
            fluids[0].vz[mask_D] = 0.0
            fluids[0].vR[mask_D] = 0.0
        t += dt
        V += abody * dt
        for f in fluids:
            f.in_vz = -V                       # as MBF5: the host charge streams at -V(t) in the body frame
        step += 1
        if t >= t_next_field - 1e-12:
            bnow, sc = baryons_at(t)
            if a.start in ("form1", "form2"):
                model.set_baryons(bnow, sc)
            model.g_ext = -a_host(t)
            d, tot = drho()
            try:
                Xi, phi, rnx, itx = model.fields(d, M_in, Xi, phi)
            except RuntimeError as exc:
                fe, fi, fr = measure()
                breakdown = dict(t=t, error=f"hold/Poisson solve failed: {exc}",
                                 f_efe_last={f"{r:.5g}": fe[r] for r in Rmeas},
                                 f_rel_last={f"{r:.5g}": fr[r] for r in Rmeas} if fr else None)
                break
            if a.start == "cofr" and t < t_relax:
                abody = a_body0
            else:
                w = shape_w if a.start == "form1" else None
                abody = a_drive(t) + (pull_b(model, grid, d, phi, weights=w) - a_host(t)) - S_ref
            model.a_body = abody
            max_res = max(max_res, rnx)
            Fz, FR = model.force(Xi, phi)
            nfield += 1
            t_next_field = t + dtf
            if a.start == "cofr" and abs(t - t_relax) < dtf and "residual_after_relax" not in info:
                if t >= t_relax - 1e-12:
                    info["residual_after_relax"] = residual(grid, Fz, FR, fluids[0].rho - (0 if a.reading == "MS" else rho_u), jR, xe)
                    if gammaL > 0:
                        Pz1, PR1, _ = C.stiff_force(grid, drho()[1], gammaL)
                        info["residual_after_relax_with_stiffness"] = residual(
                            grid, Fz + Pz1, FR + PR1, fluids[0].rho - (0 if a.reading == "MS" else rho_u), jR, xe)
            if not np.isfinite(Xi).all():
                breakdown = dict(t=t, error="non-finite Xi")
                break
    last = series[-1]
    # settling: first output time after which f_EFE stays within 0.02 of its last value
    t_f_settle = {}
    for key in last["f_efe"]:
        fin = last["f_efe"][key]
        tt = last["t"]
        for s_ in reversed(series):
            if abs(s_["f_efe"][key] - fin) > 0.02:
                break
            tt = s_["t"]
        t_f_settle[key] = tt
    fe_fin, fi_fin, fr_fin = measure() if breakdown is None else (None, None, None)
    fine = None
    if fe_fin is not None:
        fine = {f"{r:.5g}": dict(f_efe=round(fe_fin[r], 5), f_iso=round(fi_fin[r], 5),
                                 f_rel=round(fr_fin[r], 5) if fr_fin else None) for r in Rfine}
    out = dict(tag=tag_of(a), args=vars(a), mutate=C.MUTATE_MODE, system=dict(
        xe=xe, t_f=tf, t_M_Myr=sysd["t_M_Myr"], r_M_pc=sysd["r_M_pc"], r_M_au=sysd["r_M_au"], kind=kind, a_scaled=aP,
        gammaL=gammaL, Lstar_scaled=sysd["Lstar_scaled"], rho_unif=rho_u),
        grid=dict(nr=grid.nr, nt=grid.nt, r_in=grid.rf[0], r_out=grid.rf[-1]),
        static=dict(M_in_efe=Min_efe, M_in_iso=Min_iso, held_charge_efe=float((m_efe * grid.V).sum()),
                    extra_over_newton_efe={f"{r:.5g}": gst_s[r]["avg"] / gN[r] - 1 for r in Rmeas},
                    extra_over_newton_iso={f"{r:.5g}": giso[r] / gN[r] - 1 for r in Rmeas}),
        info=info, omega_max=omega, dtf=dtf, steps=step, field_solves=nfield, max_hold_residual=max_res,
        tend=tend, t_f_settle=t_f_settle, series=series, final=last, breakdown=breakdown, fine_final=fine,
        runtime_s=time.time() - t0, maxrss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
    save(out)
    return out


def nl_layer(grid, model, psi_iso, m_iso, Min_iso, m_efe, jR, held_efe):
    """exterior hold problem with Xi = psi_iso + C fixed in cells i < jR; returns the layer mass per theta cell in cell
    jR - 1 (the flux mismatch), the full Xi, C, and a note. C is set by the secant method so the layer's net is 0."""
    import scipy.sparse as sp_
    import scipy.sparse.linalg as spla_
    hold = model.hold
    u_out = model.outer_value()
    F_in = grid.Ar[0] * C.G * Min_iso / grid.rf[0] ** 2
    rho_out = np.where(np.arange(grid.nr)[:, None] < jR, 0.0, m_efe)
    rhs = C.FOURPIG * rho_out * grid.V
    fixed = np.zeros((grid.nr, grid.nt), bool)
    fixed[:jR] = True
    fidx = np.nonzero(fixed.ravel())[0]
    u = held_efe["psi"].copy()

    def solve_ext(Cc, u):
        ufix = psi_iso + Cc
        u = np.where(fixed, ufix, u)
        scale = np.abs(rhs).sum() + 1e-30
        rn = None
        for it in range(80):
            r_, J = hold.residual(u, rhs, F_in, u_out, want_jac=True)
            r_ = np.where(fixed, 0.0, r_)
            rn = np.abs(r_).sum() / scale
            if rn < 1e-11:
                break
            J = J.tolil()
            for i_ in fidx:
                J.rows[i_] = [i_]
                J.data[i_] = [1.0]
            J = J.tocsc()
            du = spla_.spsolve(J, r_.ravel()).reshape(u.shape)
            lam = 1.0
            while lam > 1e-6:
                un = u - lam * du
                rr = np.where(fixed, 0.0, hold.residual(un, rhs, F_in, u_out))
                if np.abs(rr).sum() / scale < rn:
                    break
                lam *= 0.5
            u = un
        # full residual with the true charge (iso inside, EFE outside)
        rho_full = np.where(fixed, m_iso, m_efe)
        rf_ = hold.residual(u, C.FOURPIG * rho_full * grid.V, F_in, u_out)
        lay = rf_[jR - 1] / C.FOURPIG                    # layer mass per theta cell needed in cell jR - 1
        inner_res = float(np.abs(rf_[:jR - 1]).sum() / (np.abs(C.FOURPIG * rho_full * grid.V).sum() + 1e-30))
        return u, lay, rn, inner_res

    # bracket C with the secant method on the net layer mass
    C0 = float(np.mean(held_efe["psi"][jR]) - np.mean(psi_iso[jR - 1]))
    try:
        u0, l0, rn0, ir0 = solve_ext(C0, u)
        C1 = C0 + 0.05
        u1, l1, rn1, ir1 = solve_ext(C1, u0)
        for _ in range(12):
            n0, n1 = l0.sum(), l1.sum()
            if abs(n1) < 1e-8 * np.abs(l1).sum():
                break
            C2 = C1 - n1 * (C1 - C0) / (n1 - n0)
            C0, l0 = C1, l1
            C1 = C2
            u1, l1, rn1, ir1 = solve_ext(C1, u1)
    except Exception as exc:  # noqa: BLE001
        return None, None, None, f"exterior solve failed: {exc}"
    if rn1 > 1e-6:
        return None, None, None, f"exterior hold solve did not converge (relative residual {rn1:.2e})"
    note = dict(ext_residual=rn1, inner_residual_rel=ir1, net=float(l1.sum()), abs=float(np.abs(l1).sum()))
    return l1, u1, C1, note


def m0_unperturbed(grid, m_iso, m_efe, layer, jR):
    inside = np.zeros((grid.nr, grid.nt), bool)
    inside[:jR] = True
    return np.where(inside, m_iso, 0.0) + layer + np.where(inside, 0.0, m_efe)


def residual(grid, Fz, FR, rho, jR, xe):
    """force on the charge in the body frame (grad(Xi - phi) - a_body z) inside D (cells below the inner layer cell)
    and on the two layer cells, as fractions of g_ext."""
    w = np.abs(rho) * grid.V
    out = {}
    for name, sl in (("inside_D", slice(0, jR - 1)), ("layer_cells", slice(jR - 1, jR + 1))):
        ww = w[sl]
        if ww.sum() <= 0:
            continue
        out[name] = dict(mean_z=float((ww * Fz[sl]).sum() / ww.sum() / xe),
                         rms=float(np.sqrt((ww * (Fz[sl] ** 2 + FR[sl] ** 2)).sum() / ww.sum()) / xe),
                         max_abs=float(np.max(np.hypot(Fz[sl], FR[sl])) / xe))
    return out


def shift_z(grid, q, dz):
    """q displaced rigidly by dz along z: q'(x) = q(x - dz z-hat), bilinear in (ln r, theta) on cell centres; 0 where
    the source point is inside the core."""
    R = grid.rc[:, None] * np.sin(grid.tc)[None, :]
    Z = grid.rc[:, None] * np.cos(grid.tc)[None, :] - dz
    rs = np.hypot(R, Z)
    ts = np.arccos(np.clip(Z / np.maximum(rs, 1e-300), -1, 1))
    lr = np.log(grid.rc)
    out = np.zeros_like(q)
    li = np.interp(np.log(np.maximum(rs, 1e-300)), lr, np.arange(grid.nr))
    ti = np.interp(ts, grid.tc, np.arange(grid.nt))
    i0 = np.clip(np.floor(li).astype(int), 0, grid.nr - 2)
    j0 = np.clip(np.floor(ti).astype(int), 0, grid.nt - 2)
    fi = np.clip(li - i0, 0, 1)
    fj = np.clip(ti - j0, 0, 1)
    out = ((1 - fi) * (1 - fj) * q[i0, j0] + fi * (1 - fj) * q[i0 + 1, j0] + (1 - fi) * fj * q[i0, j0 + 1]
           + fi * fj * q[i0 + 1, j0 + 1])
    out[rs < grid.rf[0]] = 0.0
    return out


def rtlaw_lstar(grid, model, m_iso, Min_iso, xe):
    """outer radius where the relaxed isolated stiffness state's direction-averaged pull equals x_e (None if never)."""
    ge, model.g_ext = model.g_ext, 0.0
    try:
        u0 = np.zeros((grid.nr, grid.nt))
        _, ph, _, _ = model.fields(m_iso, Min_iso, u0.copy(), u0.copy())
        g = C.radial_g(grid, ph, model.outer_value())
    finally:
        model.g_ext = ge
    w = (np.cos(grid.tf[:-1]) - np.cos(grid.tf[1:])) / 2.0
    gav = (g * w[None, :]).sum(axis=1)
    above = np.nonzero(gav >= xe)[0]
    if len(above) == 0:
        return None
    i = above[-1]
    if i + 1 >= grid.nr:
        return float(grid.rc[i])
    x0, x1 = math.log(grid.rc[i]), math.log(grid.rc[i + 1])
    y0, y1 = gav[i] - xe, gav[i + 1] - xe
    return math.exp(x0 + (x1 - x0) * y0 / (y0 - y1))


def relax(a, grid, model, sysd, gammaL, aP, t0):
    """damped relaxation of the line-47 held state with the stiffness on, body held at rest (a_body = 0)."""
    which = a.which
    a_use = aP
    if a.relax_scale != 1.0:
        a_use = aP * a.relax_scale if aP is not None else None
        model.set_baryons(make_body("plummer", 1.0, a_use), 1.0)
    if which == "iso":
        model.g_ext = 0.0
    held = model.static_held()
    u_out = model.outer_value()
    rho_u = sysd["rhoG_scaled"] if which == "efe" else 0.0
    m = held["m_held"].copy()
    M_in = held["M_in0"]
    zeros = np.zeros((grid.nr, grid.nt))
    fl = C.Fluid(grid, m.copy(), zeros.copy(), zeros.copy(), 0.0, 0.0)
    fl.inner_reflect = True
    model.a_body = 0.0
    Xi, phi, rnx, _ = model.fields(fl.rho, M_in, held["psi"].copy(), held["psi"].copy())
    gref = C.radial_g(grid, phi, u_out) - model.g_ext * grid.ct
    Rfine = [float(x) for x in np.geomspace(grid.rf[0] * 1.15, min(200.0, grid.rf[-1] / 3), 70)]
    g0 = C.sample(grid, gref, Rfine)
    gNf = {r: float(model.body.gN(r)) for r in Rfine}
    Fz, FR = model.force(Xi, phi)
    omega = held["omega_max"]
    dtf = min(0.5 / max(omega, 1e-30), a.dtf_cap)
    tau = a.tau
    t, t_next_field, t_next_chk = 0.0, dtf, a.chk
    prev = None
    hist = []
    hmin_rt = np.minimum(grid.hmin_r, grid.hmin_t)
    converged = False
    nbelow = 0
    while t < a.relax_tmax:
        Pz, PR, cs = C.stiff_force(grid, fl.rho + rho_u, gammaL)
        rate = fl.max_rate() + float(np.max(cs / hmin_rt))
        Ft, Rt = Fz + Pz, FR + PR
        fmag = float(np.max(np.hypot(Ft, Rt)))
        dt = a.cfl / max(rate, 1e-30)
        if fmag > 0:
            dt = min(dt, a.cfl * math.sqrt(float(hmin_rt.min()) / fmag))
        dt = min(dt, t_next_field - t, t_next_chk - t)
        dt = max(dt, 1e-12)
        fl.step(dt, Ft, Rt)
        damp = math.exp(-dt / tau)
        fl.vz *= damp
        fl.vR *= damp
        t += dt
        if t >= t_next_field - 1e-12:
            Xi, phi, rnx, _ = model.fields(fl.rho, M_in, Xi, phi)
            Fz, FR = model.force(Xi, phi)
            t_next_field = t + dtf
        if t >= t_next_chk - 1e-12:
            gs = C.sample(grid, C.radial_g(grid, phi, u_out) - model.g_ext * grid.ct, Rfine)
            sh = {r: (gs[r]["avg"] - gNf[r]) / (g0[r]["avg"] - gNf[r]) for r in Rfine}
            vmax = float(np.max(np.hypot(fl.vz, fl.vR)))
            dmax = None if prev is None else max(abs(sh[r] - prev[r]) for r in Rfine if r < 60.0)
            hist.append(dict(t=round(t, 3), vmax=vmax, dshare_max=dmax,
                             share={f"{r:.4g}": round(sh[r], 5) for r in Rfine[::7]}))
            print(f"relax {which} t {t:.1f} vmax {vmax:.3e} dshare {dmax}", flush=True)
            nbelow = nbelow + 1 if (dmax is not None and dmax < a.relax_tol) else 0
            if nbelow >= 3:
                converged = True
                prev = sh
                break
            prev = sh
            t_next_chk = t + a.chk
    os.makedirs(CACHE, exist_ok=True)
    np.savez(cache_path(a, which, a_use), m=fl.rho, M_in=M_in)
    out = dict(tag=f"relax_{a.sys}_{a.footing}_{which}_{a.res}_rin{a.rin_fac:g}" + (
        f"_a{a_use:.6g}" if a.relax_scale != 1.0 else ""), args=vars(a), mutate=C.MUTATE_MODE, converged=converged, t=t,
        history=hist, gammaL=gammaL, M_in=M_in, charge_total=float((fl.rho * grid.V).sum()),
        charge_total_start=float((m * grid.V).sum()), runtime_s=time.time() - t0)
    save(out)
    print(out["tag"], "converged" if converged else "NOT converged", "t", round(t, 2), "charge", out["charge_total"],
          "start", out["charge_total_start"], "runtime %.0f s" % out["runtime_s"])
    return out


def save(out):
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    suf = "" if C.MUTATE_MODE == "0" else "_MUTATE" + C.MUTATE_MODE
    with open(os.path.join(HERE, "runs", out["tag"] + suf + ".json"), "w") as fh:
        json.dump(out, fh, separators=(",", ":"))


def parser():
    p = argparse.ArgumentParser()
    p.add_argument("--sys", default="WB", choices=["WB", "Pal3", "Pal4"])
    p.add_argument("--footing", default="canonical", choices=["canonical", "alt"])
    p.add_argument("--screen", default="bare", choices=["bare", "Lstar"])
    p.add_argument("--reading", default="MS", choices=["MS", "SS"])
    p.add_argument("--start", default="rel",
                   choices=["rel", "hold", "cof", "cofr", "cofnl", "slow", "form1", "form2", "relax"])
    p.add_argument("--R", default="rtlaw", choices=["rtlaw", "rt"])
    p.add_argument("--pert", default="none", choices=["none", "p1", "p2"])
    p.add_argument("--T", type=float, default=10.0, help="ramp / growth / contraction time in plunge t_f")
    p.add_argument("--bracket", default="i", choices=["i", "ii"])
    p.add_argument("--stream", action="store_true")
    p.add_argument("--core", default="reflect", choices=["reflect", "pass"])
    p.add_argument("--res", default="xlo")
    p.add_argument("--rin_fac", type=float, default=0.0)
    p.add_argument("--rout", type=float, default=2000.0)
    p.add_argument("--tend", type=float, default=0.0, help="run length after ramps in plunge t_f (0: 10)")
    p.add_argument("--dtout", type=float, default=1.0)
    p.add_argument("--dtf", type=float, default=0.0)
    p.add_argument("--dtf_cap", type=float, default=0.05)
    p.add_argument("--cfl", type=float, default=0.4)
    p.add_argument("--wallcap", type=float, default=5000.0)
    p.add_argument("--residual_R", action="store_true")
    p.add_argument("--layer_fac", type=float, default=1.0, help="diagnostic only: scale of MBF4's layer")
    p.add_argument("--only_t0", action="store_true", help="diagnostic: stop after the t = 0 solve and residual")
    p.add_argument("--tagx", default="")
    # relaxation
    p.add_argument("--which", default="efe", choices=["efe", "iso"])
    p.add_argument("--tau", type=float, default=30.0)
    p.add_argument("--chk", type=float, default=10.0)
    p.add_argument("--relax_tmax", type=float, default=2000.0)
    p.add_argument("--relax_tol", type=float, default=1e-3)
    p.add_argument("--relax_scale", type=float, default=1.0)
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    o = run(a)
    if "series" in o:
        fin = o["final"]
        print(o["tag"], "steps", o["steps"], "fields", o["field_solves"], "runtime %.0f s" % o["runtime_s"],
              "breakdown", o["breakdown"])
        print("  info", json.dumps(o["info"])[:1500])
        print("  final f_efe", fin["f_efe"], "f_rel", fin.get("f_rel"), "r_e", fin.get("r_e"), "r_s", fin["r_s"],
              "a/g", fin["a_over_gext"])
