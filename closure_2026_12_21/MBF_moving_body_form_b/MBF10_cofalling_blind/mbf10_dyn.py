"""MBF10 co-falling blind: the charge around a freely falling body (axisymmetric, body frame).

Extended from MBF6's mbf6_dyn.py (same equations, grid, particle lattice, CIC, time step, SS-HJ merge, held core):
  charge elements:  Dv/Dt = -grad(phi - Xi) - A z_hat        (MUTATE: -grad phi - A z_hat)
  hold:             div[(1 - mu) grad Xi] = 4 pi G rho_tau,   Xi -> host field -g_ext z at the outer boundary
  Poisson:          lap phi = 4 pi G (rho_b + rho_tau)
  body (back-reaction, CANDIDATES 2):
     (M + q_h) A = M x_e(t) - F_ext(t) + [P(t) - P_0] + [F_h(t) - F_h,0]
Starts (CANDIDATES 3-4): HC2 (held at rest), REL, COF (R = law | rt; pert p1 | p2; relax), SLOW, FORM1, FORM2i, FORM2ii.

Usage: python3 mbf10_dyn.py SYSTEM FOOTING START READING [key=value ...]
   SYSTEM WB | PAL4, FOOTING canonical | alt, START as above, READING MS | SSHJ
   keys: R=law|rt  pert=p1|p2  relax=1  tend=<T>  tag=<str>
MUTATE twin: environment MBF10_MUTATE=1 (outputs mbf10_mutate_*).
"""
import os
import sys
import json
import time
import numpy as np
import mbf10_core as C
from mbf10_mw_rho import rho_G as mw_rho_G

MUTATE = os.environ.get('MBF10_MUTATE', '0') == '1'
OUT_PREFIX = 'mbf10_mutate' if MUTATE else 'mbf10_dyn'
DEBUG = int(os.environ.get('MBF10_DEBUG', '0'))          # print the step's limits every DEBUG steps
STOPREG = os.environ.get('MBF10_STOPREG', '1') == '1'   # stop STOPREG_TF t_f after the regularisation threshold
STOPREG_TF = float(os.environ.get('MBF10_STOPREG_TF', '0.25'))   # 1.0 for the first runs under the rule (DEPARTURES 3)
STEPRULE = os.environ.get('MBF10_STEPRULE', 'pos')       # 'pos' (from 07:40 on) or 'all' (MBF6's rule)

# scheduled plunge t_f in T units = 1.1 x MBF6's record strip time (f_EFE < 0.5 at the graded radius) (CANDIDATES 6)
TF_SCHED = {('WB', 'canonical'): 1.1 * 1.70, ('WB', 'alt'): 1.1 * 2.00,
            ('PAL4', 'canonical'): 1.1 * 39.0, ('PAL4', 'alt'): 1.1 * 43.0}
M_MW = 6.9e10                   # MBF6's Milky Way baryons (Msun), for Pal 4's p2 pulse
MSUN_KG = C.GM_SUN / C.G_SI


def named_radii(cfg):
    if cfg['body'] == 'WB':
        nm = ['2kAU', '5kAU', '10kAU', '20kAU', '30kAU']
        rr = [2e3, 5e3, 10e3, 20e3, 30e3]
        return nm, [x * C.AU / cfg['rM'] for x in rr], '10kAU'
    r_h = 15.9 * C.PC / cfg['rM']
    return ['r_h', '2r_h'], [r_h, 2 * r_h], 'r_h'


def pal4_pulse(cfg, footing):
    """p2 for Pal 4 (CANDIDATES 4): factor 104.1/65 and duration r_peri/v_peri, in code time."""
    a0 = C.FOOT[footing]
    v_c = (C.GM_SUN * M_MW * a0) ** 0.25
    w = 152e3
    r_now, r_p = 104.1, 65.0
    v_p = np.sqrt(w ** 2 + 2 * v_c ** 2 * np.log(r_now / r_p))
    t_p = r_p * C.KPC / v_p
    return r_now / r_p, t_p / cfg['T'], v_c, v_p


def plummer_sb(g, a):
    shellm = C.plummer_m(g.re[1:], a) - C.plummer_m(g.re[:-1], a)
    return (4 * np.pi * shellm / (4 * np.pi / 3 * (g.re[1:] ** 3 - g.re[:-1] ** 3)))[:, None] * np.ones(g.nth)


def main(system, footing, start, reading, opt):
    cfg = C.setup_body(system, footing)
    if 'nth' in opt:   # information only (DEPARTURES): angular resolution check of the negative clump's time
        cfg['nth'] = int(opt['nth'])
    x_e0 = cfg['x_e']
    tf = TF_SCHED[(system, footing)]
    Rchoice = opt.get('R', 'law')
    pert = opt.get('pert', 'none')
    relax = int(opt.get('relax', 0))
    tag = opt.get('tag', '')
    if start in ('HC2',):
        t_end_def = 1.0 if system == 'WB' else 10.0
    elif start in ('SLOW', 'FORM1', 'FORM2i', 'FORM2ii'):
        t_end_def = 15.0 * tf
    else:
        t_end_def = 10.0 * tf + (tf if relax else 0.0)
    t_end = float(opt.get('tend', t_end_def))
    t_end_plan = t_end
    sname = start + (('_R' + Rchoice) if start == 'COF' else '') + (('_' + pert) if pert != 'none' else '') + \
        ('_relax' if relax else '')
    name = f"{OUT_PREFIX}_{system}_{footing}_{sname}_{reading}{('_' + tag) if tag else ''}"
    log = []

    def P(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        log.append(s)

    P(f"# {name}  MUTATE={MUTATE}  x_e={x_e0:.4f}  r_M={cfg['rM']:.4e} m  T={cfg['T']:.4e} s  t_f(sched)={tf:.3f} T  "
      f"t_end={t_end:.3f} T")
    st = C.static_efe(cfg, verbose=False)            # the final body's static EFE-held state: reference Q_EFE
    g = st['grid']
    P(f"static AQUAL residual {st['aqual_res']:.2e} ({st['aqual_it']} steps); Poisson consistency {st['pois_consistency']:.2e}")
    nm, rnamed, graded = named_radii(cfg)
    r_core = cfg['r_fz']
    R = None
    if start == 'COF':
        R = C.r_t_law(cfg) if Rchoice == 'law' else C.r_t_newton(cfg)
    ladder = list(np.exp(np.linspace(np.log(0.05), np.log(30.0), 120)))
    extra = [R / 2, R] if R else []
    allr = rnamed + extra + ladder
    nN = len(rnamed); nX = len(extra)
    qE = g.enclosed(st['sV_ph'], st['q_in'], allr)
    qI = C.q_iso(cfg, np.array(allr))
    Zo = g.re[-1] * np.cos(g.tc)

    # ------------------------------------------------------------ initial charge, boundaries, baryons
    a_pl = cfg['a_pl']
    s_b = st['s_b'].copy()
    Mfun = lambda t: 1.0
    afun = None
    host_charge = False
    uout_X = st['uout'].copy(); uout_P = st['uout'].copy()
    sV0 = st['sV_ph'].copy(); q_in = st['q_in']; fh_in = st['fh_in'].copy(); fp_in = st['fp_in'].copy()
    st_init = st
    layer = None
    M_D = None
    rhoG = mw_rho_G(footing, system)
    s_G = 4 * np.pi * C.G_SI * rhoG * cfg['rM'] / cfg['a0']
    if start == 'COF':
        sV0, iR = C.cof_charge(cfg, st, R)
        M_D = float(C.q_iso(cfg, np.array([R]))[0])
        gN_in = C.m_enc(cfg, g.re[0]) / g.re[0] ** 2
        g_in = C.law_g(gN_in)
        fh_in = (g_in - gN_in) * g.Ar[0]; fp_in = g_in * g.Ar[0]
        q_in = fh_in.sum() / (4 * np.pi)
        layer = C.layer_rings(cfg, g, R)
    elif start in ('FORM1', 'FORM2i'):
        host_charge = True
        sV0 = s_G * g.V
        q_in = s_G * (g.re[0] ** 3) / 3.0
        fh_in = s_G * (2 * np.pi / 3) * g.re[0] ** 3 * g.dcos
    elif start == 'FORM2ii':
        cfg_d = dict(cfg); cfg_d['a_pl'] = 10.0 * a_pl
        st_init = C.static_efe(cfg_d, grid=g, verbose=False)
        P(f"diffuse cloud static AQUAL residual {st_init['aqual_res']:.2e}")
        sV0 = st_init['sV_ph'].copy(); q_in = st_init['q_in']
        fh_in = st_init['fh_in'].copy()
        uout_X = st_init['uout'].copy(); uout_P = st_init['uout'].copy()
    if start == 'FORM1':
        T_g = 10.0 * tf
        Mfun = lambda t: min(1.0, max(t, 0.0) / T_g)
    if start in ('FORM2i', 'FORM2ii'):
        T_c = 10.0 * tf
        afun = lambda t: a_pl * (10.0 - 9.0 * min(1.0, max(t, 0.0) / T_c))
    if start in ('FORM1', 'FORM2i'):
        uout_X = -x_e0 * Zo

    def baryons(t):
        """s_b (Poisson source), inner Poisson flux, pull-weight mass profile at time t."""
        M = Mfun(t)
        if cfg['kind'] == 'point':
            sb = np.zeros((g.nr, g.nth)); m_in = M; menc = M * np.ones(g.nr)
        else:
            a = afun(t) if afun else a_pl
            sb = plummer_sb(g, a) if afun else s_b
            m_in = C.plummer_m(g.re[0], a); menc = C.plummer_m(g.rc, a)
        fp = (m_in + q_in) / g.re[0] ** 2 * g.Ar[0]
        return sb, fp, menc, M

    # outer Poisson boundary for the formation starts (the host's field plus the box's own mass)
    def uoutP_of(t):
        if start in ('FORM1', 'FORM2i'):
            return -x_e0 * Zo - Mfun(t) / g.re[-1]
        return uout_P

    # p2 pulse
    pulse = None
    if pert == 'p2':
        if system == 'WB':
            pulse = (1.2, tf, tf)                     # factor, start, duration
        else:
            fac, tp, v_c, v_p = pal4_pulse(cfg, footing)
            pulse = (fac, tf, tp)
            P(f"p2 Pal 4: factor {fac:.4f}, v_c {v_c / 1e3:.1f} km/s, v_peri {v_p / 1e3:.1f} km/s, "
              f"duration {tp:.3f} T = {tp * cfg['T'] / C.YR / 1e6:.1f} Myr")
            t_end = max(t_end, tf + tp + 3.0 * tf) if 'tend' not in opt else t_end
            t_end_plan = t_end

    def xe_of(t):
        if pulse and pulse[1] <= t < pulse[1] + pulse[2]:
            return x_e0 * pulse[0]
        return x_e0

    def Fext_of(t):
        if start == 'SLOW':
            T_r = 10.0 * tf
            return x_e0 * max(0.0, 1.0 - t / T_r)
        return 0.0

    # ------------------------------------------------------------ particles
    core_cell = (g.rc[:, None] < r_core) & np.ones((1, g.nth), bool)
    mobile_cell = (g.rc[:, None] >= r_core) & (g.rc[:, None] <= cfg['r_pmax']) & np.ones((1, g.nth), bool)
    off = np.array([-1.0, 0.0, 1.0]) / 3.0
    ii, jj = np.nonzero(mobile_cell)
    lr = (g.lc[ii][:, None, None] + off[None, :, None] * g.dln) * np.ones((1, 1, 3))
    th = (g.tc[jj][:, None, None] + off[None, None, :] * g.dth) * np.ones((1, 3, 1))
    r_p = np.exp(lr).ravel(); th_p = th.ravel()
    wq = np.repeat(sV0[ii, jj] / 9.0, 9)
    kind = np.full(r_p.size, 2 if host_charge else 0, int)
    sV0_tot = sV0.copy()
    if layer is not None:
        iL, w1, w2, sVring, sigma0 = layer
        for (ic, wc) in ((iL, w1), (iL + 1, w2)):
            r_p = np.concatenate([r_p, np.full(g.nth, g.rc[ic])])
            th_p = np.concatenate([th_p, g.tc.copy()])
            wq = np.concatenate([wq, wc * sVring])
            kind = np.concatenate([kind, np.ones(g.nth, int)])
            sV0_tot[ic] += wc * sVring
        P(f"S-COF: R = {R:.5f} r_M ({'r_t,law' if Rchoice == 'law' else 'r_t'}; r_t,law {C.r_t_law(cfg):.5f}, "
          f"r_t {C.r_t_newton(cfg):.5f}); M_D = Q_iso(<R) = {M_D:.5f} M_b; Q_EFE(<R) = "
          f"{g.enclosed(st['sV_ph'], st['q_in'], [R])[0]:.5f}; layer sigma0 = {sigma0:.5e} (code), cells {iL},{iL + 1} "
          f"weights {w1:.3f},{w2:.3f}; layer net {wq[kind == 1].sum() / (4 * np.pi):.2e}; "
          f"layer dipole sum q cos = {(wq[kind == 1] * np.cos(th_p[kind == 1])).sum() / (4 * np.pi):.5e}")
    idx, w = g.cic_weights(r_p, th_p)
    dep0 = g.deposit(idx, w, wq)
    sV_bg = sV0_tot - dep0                    # frozen: core cells, far cells, CIC correction (net zero), MBF6's way
    lay_dep_err = 0.0
    if layer is not None:
        il, wl = g.cic_weights(r_p[kind == 1], th_p[kind == 1])
        dl = g.deposit(il, wl, wq[kind == 1])
        lay_dep_err = float(np.abs(sV_bg[iL:iL + 2]).sum() / max(np.abs(dl).sum(), 1e-300))
    q0_all = g.enclosed(sV0_tot, q_in, allr)          # Q_COF(<r, 0) (or the start's own Q(<r, 0))
    if start == 'COF':
        # check against the formula: Q_iso(<r) inside R, Q_iso(<R) + Q_EFE(<r) - Q_EFE(<R) outside (away from R's cell)
        lad = np.array(ladder)
        qform = np.where(lad <= R, C.q_iso(cfg, lad),
                         M_D + g.enclosed(st['sV_ph'], st['q_in'], lad) - g.enclosed(st['sV_ph'], st['q_in'], [R])[0])
        away = np.abs(np.log(lad / R)) > 1.5 * g.dln
        P(f"Q_COF(<r) against the formula, ladder radii away from R's cell: max rel diff "
          f"{np.max(np.abs(q0_all[nN + nX:][away] / qform[away] - 1)):.2e}; layer deposit residue {lay_dep_err:.1e}")
    if pert == 'p1':
        sel = (kind == 0) & (r_p < R)
        Rq = r_p * np.sin(th_p); Zq = r_p * np.cos(th_p) - 0.1 * R * sel
        r_p = np.hypot(Rq, Zq); th_p = np.arctan2(Rq, Zq)
        P(f"p1: {sel.sum()} particles inside D displaced by -0.1 R z (charge {wq[sel].sum() / (4 * np.pi):.5f})")
    Rp = r_p * np.sin(th_p); Zp = r_p * np.cos(th_p)
    vR = np.zeros_like(Rp); vZ = np.zeros_like(Zp)
    held_p = np.zeros(r_p.size, bool)
    t_relax = tf if relax else 0.0
    if relax:
        held_p = ((kind == 0) & (r_p < R)) | (kind == 1)
    qh = [(np.where(core_cell, sV_bg, 0.0).sum()) / (4 * np.pi) + q_in, 0.0]   # held core, absorbed
    lu = g.poisson_lu()
    cosc = np.cos(g.tc)[None, :]; sinc = np.sin(g.tc)[None, :]

    # ------------------------------------------------------------ fields and forces
    cache = {}
    Xi = (st_init['psi'] if start not in ('FORM1', 'FORM2i') else -x_e0 * g.ZZ).copy()

    def fields(Xi, sV_tau, t):
        sb, fp, menc, M = baryons(t)
        xe = xe_of(t)
        uX = uout_X - (xe - x_e0) * Zo
        uP = uoutP_of(t) - (xe - x_e0) * Zo
        Xi, res, it = C.newton_chord(g, Xi, uX, C.k_hold, sV_tau, fh_in, cache)
        R0, _ = g.resid_jac(np.zeros_like(Xi), uP, C.k_pois, sb * g.V + sV_tau, fp, want_jac=False)
        phi = lu.solve(-R0.ravel()).reshape(Xi.shape)
        if MUTATE:
            Vf = phi; Vo = uP
        else:
            Vf = phi - Xi; Vo = uP - uX
        Gr, Gt = g.grads(Vf, Vo)[:2]
        GrX, GtX = g.grads(Xi, uX)[:2]
        xcell = np.hypot(GrX, GtX)
        return Xi, res, it, -Gr, -Gt, xcell, menc, M, xe

    def pulls(sV_tot, ar, at, menc, M, r_p, th_p, wq):
        pw = M * menc[:, None] * cosc / g.rc[:, None] ** 2 / (4 * np.pi)
        Pp = (sV_tot * pw).sum()
        az = ar * cosc - at * sinc
        Fh = (np.where(core_cell, sV_bg, 0.0) * az).sum() / (4 * np.pi)
        qhp = 0.0
        if held_p.any():
            idx, w = g.cic_weights(r_p[held_p], th_p[held_p])
            azp = g.interp(idx, w, az)
            Fh += (wq[held_p] * azp).sum() / (4 * np.pi)
            qhp = wq[held_p].sum() / (4 * np.pi)
        return Pp, Fh, qhp

    def state(r_p, th_p, wq):
        idx, w = g.cic_weights(r_p, th_p)
        return g.deposit(idx, w, wq) + sV_bg

    # static self-pull of the EFE-held state on this grid (P_0, F_h,0), CANDIDATES 2
    if start in ('FORM1', 'FORM2i'):
        P0 = 0.0; Fh0 = 0.0
        # frozen balance of the host's standing charge (its own uniform field; balanced in the host), CANDIDATES 4
        R0, _ = g.resid_jac(np.zeros((g.nr, g.nth)), -x_e0 * Zo, C.k_pois, sV0, q_in / g.re[0] ** 2 * g.Ar[0], want_jac=False)
        phiG = lu.solve(-R0.ravel()).reshape(sV0.shape)
        XiG, _, _ = g.newton(-x_e0 * g.ZZ, -x_e0 * Zo, C.k_hold, sV0, fh_in)
        VG = (phiG if MUTATE else phiG - XiG)
        GrG, GtG = g.grads(VG, (-x_e0 * Zo) if MUTATE else np.zeros(g.nth))[:2]
        corr_r, corr_t = GrG, GtG                   # added to the force (= minus the t = 0 self force)
    else:
        corr_r = corr_t = None
        stref = st_init
        sVs = stref['sV_ph']
        cache_s = {}
        Xs, _, _ = C.newton_chord(g, stref['psi'].copy(), stref['uout'], C.k_hold, sVs, stref['fh_in'], cache_s)
        sb_s, fp_s, menc_s, M_s = baryons(0.0)
        R0, _ = g.resid_jac(np.zeros_like(Xs), stref['uout'], C.k_pois, sb_s * g.V + sVs, stref['fp_in'], want_jac=False)
        phs = lu.solve(-R0.ravel()).reshape(Xs.shape)
        Gr, Gt = g.grads((phs if MUTATE else phs - Xs), (stref['uout'] if MUTATE else np.zeros(g.nth)))[:2]
        az_s = -Gr * cosc + Gt * sinc
        pw = M_s * menc_s[:, None] * cosc / g.rc[:, None] ** 2 / (4 * np.pi)
        P0 = float((sVs * pw).sum())
        core_s = (np.where(core_cell, sVs, 0.0) * az_s).sum() / (4 * np.pi)
        Fh0 = float(core_s)
    P(f"static self-pull on the grid (subtracted): P_0 = {P0:.3e}, F_h,0 = {Fh0:.3e} (x_e {x_e0:.4f}); "
      f"rho_G {rhoG:.3e} kg/m^3 = s_G {s_G:.3e}")

    sV_tot = state(r_p, th_p, wq)
    Xi, res, it, ar, at, xcell, menc, M, xe = fields(Xi, sV_tot, 0.0)

    def body_acc(t, sV_tot, ar, at, menc, M, xe):
        if start == 'HC2':
            return 0.0, 0.0, 0.0
        Pp, Fh, qhp = pulls(sV_tot, ar, at, menc, M, r_p, th_p, wq)
        if host_charge:
            # formation from the host's standing charge only (CANDIDATES 4, DEPARTURES): the core holds only host
            # charge (~1e-6 M_b), whose inertia and self-force are left out; A = g_ext + the charge's pull per unit
            # baryon mass, which stays finite as M -> 0
            Pu, _, _ = pulls(sV_tot, ar, at, menc, 1.0, r_p, th_p, wq)
            return xe + Pu, Pp, Fh
        A = (M * xe - Fext_of(t) + (Pp - P0) + (Fh - Fh0)) / (M + qh[0] + qhp)
        return A, Pp, Fh

    A_br0, Pp0, Fhp0 = body_acc(0.0, sV_tot, ar, at, menc, M, xe)
    A = A_br0
    if start == 'COF':
        A = x_e0 / (1.0 + M_D)                # A2's initial fall rate
    P(f"particles {r_p.size}, q_held {qh[0]:.5f}, q_in {q_in:.3e}; t=0: P {Pp0:.4e}, F_h {Fhp0:.4e}; "
      f"back-reaction A(0)/x_e = {A_br0 / x_e0 if x_e0 else 0:.5f}; A used at t=0 /x_e = {A / x_e0:.5f}; hold residual {res:.1e}")

    # residual at release (COF): cell-centred body-frame force on the charge inside D
    resid = None
    if start == 'COF':
        az = ar * cosc - at * sinc - A
        aRr = ar * sinc + at * cosc
        amag = np.hypot(az, aRr)
        rcc = g.rc[:, None] * np.ones((1, g.nth))
        lay = np.zeros((g.nr, g.nth), bool); lay[iL] = True; lay[iL + 1] = True
        resid = {}
        for lab, msk in (('inside_D', (rcc < R) & ~lay), ('inside_R/2', (rcc < R / 2) & ~lay),
                         ('outside_R_to_1.5R', (rcc > R) & (rcc < 1.5 * R) & ~lay),
                         ('layer_cells', lay)):
            qq = sV0_tot[msk]
            mean = float((qq * az[msk]).sum() / qq.sum()) / x_e0 if abs(qq.sum()) > 0 else float('nan')
            rms = float(np.sqrt((np.abs(qq) * amag[msk] ** 2).sum() / np.abs(qq).sum())) / x_e0
            resid[lab] = dict(mean_az_over_gext=mean, rms_over_gext=rms, charge=float(qq.sum() / (4 * np.pi)))
        P("residual at release (body frame, fraction of g_ext): " +
          '; '.join(f"{k}: mean_z {v['mean_az_over_gext']:+.4f}, rms {v['rms_over_gext']:.4f} (q {v['charge']:.4f})"
                    for k, v in resid.items()))

    def accel(r_p, th_p, ar, at, A):
        idx, w = g.cic_weights(r_p, th_p)
        a_r = g.interp(idx, w, ar); a_t = g.interp(idx, w, at)
        if corr_r is not None:
            a_r = a_r + g.interp(idx, w, corr_r); a_t = a_t + g.interp(idx, w, corr_t)
        s_, c_ = np.sin(th_p), np.cos(th_p)
        aR = a_r * s_ + a_t * c_
        aZ = a_r * c_ - a_t * s_ - A
        aR[held_p] = 0.0; aZ[held_p] = 0.0
        return aR, aZ

    aR, aZ = accel(r_p, th_p, ar, at, A)
    # momentum bookkeeping (host frame)
    Vb = 0.0
    Pexp = 0.0
    bg_nc = np.where(core_cell, 0.0, sV_bg).sum() / (4 * np.pi)

    def mom(Vb, M):
        return (wq * (vZ + Vb)).sum() / (4 * np.pi) + (M + qh[0]) * Vb + bg_nc * Vb

    P_init = mom(0.0, M)
    t = 0.0
    hist = []
    snaps = []
    ndiag = 200
    dt_diag = t_end / ndiag
    next_diag = 0.0
    nstep = 0
    n_flag_tot = 0
    max_x = 0.0
    max_newton = 0
    max_pdrift = 0.0
    t_collapse = [None]
    t_reg = [None]
    n_tiny = [0]
    lad = np.array(ladder)
    i_lo = 2 * r_core

    def r_e_of(frel_l):
        if R is None:
            return None
        sel = (lad >= i_lo) & (lad <= R)
        rr = lad[sel]; ff = frel_l[sel]
        if ff.size == 0 or ff[-1] >= 0.5:
            return None                        # not below 0.5 at R
        k = ff.size - 1
        while k > 0 and ff[k - 1] < 0.5:
            k -= 1
        if k == 0:
            return float(rr[0])                # below 0.5 from 2 core radii out to R
        f1, f2 = ff[k - 1], ff[k]
        u = (f1 - 0.5) / (f1 - f2)
        return float(np.exp(np.log(rr[k - 1]) + u * (np.log(rr[k]) - np.log(rr[k - 1]))))

    t0 = time.time()
    while True:
        if t >= next_diag - 1e-12 or t >= t_end:
            q = g.enclosed(sV_tot, q_in, allr)
            fE = q / qE
            frel = q / q0_all
            r_e = r_e_of(frel[nN + nX:])
            Ptot = mom(Vb, M)
            pdr = abs((Ptot - P_init) - Pexp) / max(abs(Pexp), x_e0 * max(t, 1e-9) * 1.0)
            if t > 0:
                max_pdrift = max(max_pdrift, pdr)
            # where the exact law has no Xi now: cells (with moved charge) at x > 1e3, their charge and the largest x
            mxn = np.abs(sV_tot - sV_bg) > 0
            hi = mxn & (xcell > 1e3)
            dq = np.abs(sV_tot - sV_bg) / (4 * np.pi)
            if mxn.any():
                jm = np.unravel_index(np.argmax(np.where(mxn, xcell, -1.0)), xcell.shape)
                xhi = dict(x_now=float(xcell[jm]), r_now=float(g.rc[jm[0]]), th_now=float(g.tc[jm[1]]),
                           q_abs_hi=float(dq[hi].sum()), q_abs_moved=float(dq[mxn].sum()),
                           r_min_hi=(float(g.rc[np.nonzero(hi)[0]].min()) if hi.any() else None))
            else:
                xhi = None
            hist.append(dict(t=t, A=A, Vb=Vb, M=M, xe=xe, fE=fE[:nN + nX].tolist(), frel=frel[:nN + nX].tolist(),
                             r_e=r_e, n=int(r_p.size), max_x=float(max_x), q_held=qh[0], pdrift=pdr, xhi=xhi))
            if len(hist) % 10 == 1 or t >= t_end:
                snaps.append(dict(t=t, fE_lad=fE[nN + nX:].tolist(), frel_lad=frel[nN + nX:].tolist()))
            labs = nm + (['R/2', 'R'] if R else [])
            P(f"t={t:9.4f} A/x_e={A / x_e0:7.4f} " +
              ' '.join(f"{lb}:fE={fE[k]:.4f}" + (f",fr={frel[k]:.4f}" if start == 'COF' else '')
                       for k, lb in enumerate(labs)) +
              (f" r_e={r_e if r_e is None else round(r_e, 4)}" if R else '') +
              f" n={r_p.size} maxx={max_x:.1f} newt={max_newton} fac={cache.get('nfac', 0)} flag={n_flag_tot} "
              f"pdr={pdr:.1e} wall={time.time() - t0:.0f}s")
            next_diag += dt_diag
            # stop rule (DEPARTURES): once the exact law has no Xi for some charge (largest x above 1e3) and the momentum
            # bookkeeping is off by more than 0.2, the evolution rests on the regularisation; run one more t_f and stop
            if STOPREG and t_reg[0] is None and t > 0 and max_x > 1e3 and pdr > 0.2 and start not in ('HC2', 'FORM1', 'FORM2i'):
                t_reg[0] = t
                P(f"  regularisation threshold crossed at t={t:.4f} T (max x {max_x:.1f}, momentum drift {pdr:.2f}); "
                  f"the run stops at t = {t + STOPREG_TF * tf:.4f} T")
                t_end = min(t_end, t + STOPREG_TF * tf)
                dt_diag = (t_end - t) / 20.0
                next_diag = t + dt_diag
            if len(hist) % 10 == 0:
                json.dump(dict(partial=True, name=name, history=hist), open(name + '_partial.json', 'w'))
            if t >= t_end:
                break
        if relax and held_p.any() and t >= t_relax:
            P(f"release after relaxation at t={t:.4f}")
            held_p[:] = False
        mob = np.abs(sV_tot - sV_bg) > 0
        omc = np.abs(sV_tot / g.V) * xcell * (2 + xcell)
        if STEPRULE == 'pos':
            # stiffness limit over cells of positive charge density only (oscillating modes, Omega^2 > 0); cells of
            # negative density have Omega^2 < 0 (they clump) and are limited by the displacement rule (DEPARTURES)
            mp = mob & (sV_tot > 0)
            Om2 = omc[mp].max() if mp.any() else 1.0
            mn = mob & (sV_tot < 0)
            if mn.any():
                omn = omc[mn].max()
                if t_collapse[0] is None and t > 0 and 0.25 / np.sqrt(omn) < 1e-3 * (0.02 if system == 'WB' else 0.05):
                    t_collapse[0] = t
                    P(f"  negative-density clump: its stiffness step {0.25 / np.sqrt(omn):.2e} T fell below 1e-3 of the "
                      f"step cap at t={t:.4f} T")
        else:
            Om2 = omc[mob].max() if mob.any() else 1.0
        amag = np.hypot(aR, aZ) + 1e-30
        dacc = 0.3 * np.min(np.sqrt(r_p * g.dln / amag)) if r_p.size else 1.0     # no particles left: cap only
        dt = min(0.25 / np.sqrt(Om2), dacc, 0.02 if system == 'WB' else 0.05, t_end - t + 1e-12)
        # step-collapse guard (DEPARTURES): 3000 steps in a row below 1e-4 of the step cap end the run here, with a
        # last diagnostic (the clump drives |a| up before x passes 1e3 on the grid)
        cap = 0.02 if system == 'WB' else 0.05
        n_tiny[0] = n_tiny[0] + 1 if dt < 1e-4 * cap else 0
        if n_tiny[0] >= 3000 and t_end > t + 1e-9:   # always on (also with MBF10_STOPREG=0)
            P(f"  step collapse: 3000 steps in a row below 1e-4 of the step cap at t={t:.4f} T (dt {dt:.2e} T); "
              f"the run ends here")
            if t_reg[0] is None:
                t_reg[0] = t
            t_end = t
            next_diag = t
            continue
        # do not step over the switches (relaxation end, pulse edges, ramp end)
        for ts in ([t_relax] if relax else []) + ([pulse[1], pulse[1] + pulse[2]] if pulse else []):
            if t < ts < t + dt:
                dt = ts - t + 1e-12
        dt = max(dt, 1e-7)
        if DEBUG and nstep % DEBUG == 0 and r_p.size:
            iam = int(np.argmin(np.sqrt(r_p * g.dln / amag)))
            P(f"  dbg step {nstep} t={t:.5f} dt={dt:.3e} Om-limit {0.25 / np.sqrt(Om2):.3e} acc-limit "
              f"{0.3 * np.sqrt(r_p[iam] * g.dln / amag[iam]):.3e} at r={r_p[iam]:.4f} th={th_p[iam]:.3f} |a|={amag[iam]:.3e} "
              f"kind={kind[iam]} newton it={it} res={res:.1e} fac={cache.get('nfac', 0)} wall={time.time() - t0:.1f}")
        A_old = A
        vR += 0.5 * dt * aR; vZ += 0.5 * dt * aZ
        Vb += 0.5 * dt * A_old
        Pexp += 0.5 * dt * (M * xe - Fext_of(t))
        Rp = Rp + dt * vR; Zp = Zp + dt * vZ
        neg = Rp < 0
        Rp[neg] = -Rp[neg]; vR[neg] = -vR[neg]
        r_p = np.hypot(Rp, Zp); th_p = np.arctan2(Rp, Zp)
        low = r_p < g.re[0] * 1.02
        if low.any():
            fac = g.re[0] * 1.02 / r_p[low]
            Rp[low] *= fac; Zp[low] *= fac
            vr = (vR[low] * Rp[low] + vZ[low] * Zp[low]) / (g.re[0] * 1.02)
            vR[low] -= 2 * vr * Rp[low] / (g.re[0] * 1.02); vZ[low] -= 2 * vr * Zp[low] / (g.re[0] * 1.02)
            r_p = np.hypot(Rp, Zp); th_p = np.arctan2(Rp, Zp)
        absorb = (r_p < 0.75 * r_core) & ~held_p
        if absorb.any():
            ia, wa = g.cic_weights(r_p[absorb], th_p[absorb])
            sV_bg += g.deposit(ia, wa, wq[absorb])
            qa = wq[absorb].sum() / (4 * np.pi)
            qh[0] += qa; qh[1] += qa
            keep0 = ~absorb
            Rp, Zp, vR, vZ, r_p, th_p, wq, kind, held_p = (x[keep0] for x in (Rp, Zp, vR, vZ, r_p, th_p, wq, kind, held_p))
        keep = r_p < 0.95 * g.re[-1]
        if not keep.all():
            Rp, Zp, vR, vZ, r_p, th_p, wq, kind, held_p = (x[keep] for x in (Rp, Zp, vR, vZ, r_p, th_p, wq, kind, held_p))
        t += dt
        sV_tot = state(r_p, th_p, wq)
        Xi, res, it, ar, at, xcell, menc, M, xe = fields(Xi, sV_tot, t)
        max_newton = max(max_newton, it)
        mx = np.abs(sV_tot - sV_bg) > 0
        max_x = max(max_x, float(xcell[mx].max()) if mx.any() else 0.0)
        A, _, _ = body_acc(t, sV_tot, ar, at, menc, M, xe)
        aR, aZ = accel(r_p, th_p, ar, at, A)
        vR += 0.5 * dt * aR; vZ += 0.5 * dt * aZ
        Vb += 0.5 * dt * A
        Pexp += 0.5 * dt * (M * xe - Fext_of(t))
        if held_p.any():
            vR[held_p] = 0.0; vZ[held_p] = 0.0
        if reading == 'SSHJ' and r_p.size:
            cell = g.ngp(r_p, th_p)
            ncell = g.N
            cnt = np.bincount(cell, minlength=ncell)
            out_v = []
            for v in (vR, vZ):
                vmin = np.full(ncell, np.inf); vmax = np.full(ncell, -np.inf)
                np.minimum.at(vmin, cell, v); np.maximum.at(vmax, cell, v)
                out_v.append((vmin, vmax))
            spread = np.maximum(out_v[0][1] - out_v[0][0], out_v[1][1] - out_v[1][0])
            rcell = np.repeat(g.rc, g.nth)
            gloc = np.maximum(M * C.m_enc(cfg, rcell) / rcell ** 2, x_e0)
            vthr = 0.3 * np.sqrt(gloc * rcell)
            flag = (cnt >= 2) & (spread > vthr)
            if flag.any():
                n_flag_tot += int(flag.sum())
                pf = flag[cell] & ~held_p
                newR = 0.5 * (out_v[0][0] + out_v[0][1]); newZ = 0.5 * (out_v[1][0] + out_v[1][1])
                vR[pf] = newR[cell[pf]]; vZ[pf] = newZ[cell[pf]]
        nstep += 1

    summ = dict(name=name, system=system, footing=footing, start=start, reading=reading, R_choice=Rchoice if R else None,
                pert=pert, relax=relax, mutate=MUTATE, steprule=STEPRULE, eps=C.EPS, t_collapse=t_collapse[0], t_reg=t_reg[0], t_end_planned=t_end_plan, stopreg_tf=STOPREG_TF, x_e=x_e0, rM_m=cfg['rM'], T_s=cfg['T'], tf_sched=tf,
                t_end=t_end, r_core=r_core, R=R, M_D=M_D, names=nm + (['R/2', 'R'] if R else []), graded=graded,
                radii_named=rnamed + extra, ladder=ladder, qEFE=qE.tolist(), qiso=qI.tolist(), q0=q0_all.tolist(),
                P0=P0, Fh0=Fh0, A_br0=A_br0, A_used0=(x_e0 / (1.0 + M_D)) if M_D is not None else A_br0,
                residual=resid, layer_dep_residue=lay_dep_err, pulse=pulse, rho_G=rhoG, s_G=s_G,
                q_held_final=qh[0], q_absorbed=qh[1], steps=nstep, max_x=max_x, max_newton=max_newton,
                n_factorisations=cache.get('nfac', 0), max_pdrift=max_pdrift, flagged_cells_total=n_flag_tot,
                history=hist, snaps=snaps, wall_s=time.time() - t0)
    P(f"FINAL t={t:.4f} steps={nstep} max_pdrift={max_pdrift:.2e} q_absorbed={qh[1]:.4e} wall={time.time() - t0:.0f}s")
    json.dump(summ, open(name + '.json', 'w'))
    if os.path.exists(name + '_partial.json'):
        os.remove(name + '_partial.json')
    open(name + '.out', 'w').write("\n".join(log) + "\n")
    return summ


if __name__ == '__main__':
    a = sys.argv[1:]
    system, footing, start, reading = a[:4]
    opt = dict(kv.split('=', 1) for kv in a[4:])
    main(system, footing, start, reading, opt)
