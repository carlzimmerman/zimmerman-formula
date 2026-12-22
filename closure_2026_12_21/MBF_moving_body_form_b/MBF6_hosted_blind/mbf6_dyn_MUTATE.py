"""MUTATE TWIN of mbf6_dyn.py (drops the grad Xi force on the charge; must change the result). MBF6 hosted blind: time-dependent charge around a body in a host's held field (axisymmetric, body frame).

System (derived in RESULT.md section 1): charge elements (signed rings) move with
    Dv/Dt = -grad(phi - Xi) - A z_hat
where phi solves Poisson with baryons + charge, Xi solves the hold equation div[(1 - mu) grad Xi] = 4 pi G rho_tau
with the host's uniform held field in its outer boundary (Xi -> -g_ext z), and A is the body's acceleration
(0 when the body is held at rest relative to the host charge; free fall: A = (g_ext + pull of the non-core charge on
the baryons, minus its t = 0 value) / (1 + q_core)). A core r < r_fz of held charge moves with the body (assumption).

Readings: MS (streams pass through each other), SSHJ (one clock; cells where streams cross get the mass-blind
Hamilton-Jacobi velocity (v_min + v_max)/2), SSMOM (bracket: momentum-conserving sticky, |q|-weighted mean).
Mode STREAM adds the host stream's ram acceleration rho_G w^2 / Sigma_col(R) (only used with SSMOM; in MS the stream
passes through and is bounded analytically; in SSHJ the host clock sweeps the body's clock, done analytically).

Usage: python3 mbf6_dyn.py BODY FOOTING MODE READING START [jitter] [tag]
"""
import sys
import json
import time
import numpy as np
import mbf6_core as C
from mbf6_mw_rho import rho_G as mw_rho_G

DROP_XI_FORCE = True           # MUTATE: the grad Xi force on the charge is dropped
OUT_PREFIX = 'mbf6_mutate'     # MUTATE outputs never share a name (or a case variant) with the main ones


def main(body, footing, mode, reading, start, jitter=0.0, tag='', t_end=None):
    cfg = C.setup_body(body, footing)
    if t_end is None:
        t_end = cfg['t_end'] if mode != 'HC2' else (5.0 if body == 'WB' else 10.0)
    name = f"{OUT_PREFIX}_{body}_{footing}_{mode}_{reading}_{start}{('_' + tag) if tag else ''}"
    log = []

    def P(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        log.append(s)

    P(f"# {name}  x_e={cfg['x_e']:.4f}  r_M={cfg['rM']:.4e} m  T={cfg['T']:.4e} s  w={cfg['w']:.3f} (code)")
    st = C.static_efe(cfg, verbose=False)
    g = st['grid']
    P(f"static AQUAL residual {st['aqual_res']:.2e} ({st['aqual_it']} steps); Poisson consistency {st['pois_consistency']:.2e}")
    uout = st['uout']
    psi = st['psi']
    fh_in, fp_in = st['fh_in'], st['fp_in']
    q_in = st['q_in']
    sV_b = st['s_b'] * g.V
    sV_efe = st['sV_ph']
    radii = list(cfg['radii'])
    ladder = list(np.exp(np.linspace(np.log(0.1), np.log(30.0), 40)))
    allr = radii + ladder
    qE = g.enclosed(sV_efe, q_in, allr)
    qI = C.q_iso(cfg, np.array(allr))

    # initial charge
    if start == 'EFE':
        sV0 = sV_efe.copy()
    else:   # isolated held charge, spherical, truncated at r_t = 10 r_M
        r_t = 10.0
        qe = C.q_iso(cfg, g.re)
        dq = np.diff(qe)
        dq[g.rc > r_t] = 0.0
        sV0 = (4 * np.pi * dq)[:, None] * (g.dcos / 2.0)[None, :]
    mobile_cell = (g.rc[:, None] >= cfg['r_fz']) & (g.rc[:, None] <= cfg['r_pmax']) & np.ones((1, g.nth), bool)
    core_cell = (g.rc[:, None] < cfg['r_fz']) & np.ones((1, g.nth), bool)
    # particles: 3 x 3 sub-lattice per mobile cell
    off = np.array([-1.0, 0.0, 1.0]) / 3.0
    ii, jj = np.nonzero(mobile_cell)
    lr = (g.lc[ii][:, None, None] + off[None, :, None] * g.dln) * np.ones((1, 1, 3))
    th = (g.tc[jj][:, None, None] + off[None, None, :] * g.dth) * np.ones((1, 3, 1))
    r_p = np.exp(lr).ravel(); th_p = th.ravel()
    wq = np.repeat(sV0[ii, jj] / 9.0, 9)
    idx, w = g.cic_weights(r_p, th_p)
    dep0 = g.deposit(idx, w, wq)
    sV_bg = sV0 - dep0                       # frozen part: core cells + CIC correction (net zero outside the core)
    rng = np.random.default_rng(12345)
    if jitter > 0:                           # stability test: displace the mobile charge after fixing the background
        r_p = r_p * np.exp(jitter * g.dln * rng.uniform(-0.5, 0.5, r_p.size))
        th_p = np.clip(th_p + jitter * g.dth * rng.uniform(-0.5, 0.5, th_p.size), 1e-6, np.pi - 1e-6)
    Rp = r_p * np.sin(th_p); Zp = r_p * np.cos(th_p)
    vR = np.zeros_like(Rp); vZ = np.zeros_like(Zp)
    if start == 'EFE':
        bg_noncore = np.where(core_cell, 0.0, sV_bg)
    else:
        bg_noncore = np.where(core_cell, 0.0, sV_bg)
    q_core = (np.where(core_cell, sV0, 0.0).sum()) / (4 * np.pi) + q_in
    menc_c = C.m_enc(cfg, g.rc)[:, None] * np.ones((1, g.nth))
    cosc = np.cos(g.tc)[None, :]
    pull_w = menc_c * cosc / g.rc[:, None] ** 2 / (4 * np.pi)   # z-pull on baryons per unit sV
    lu = g.poisson_lu()

    # host stream (ram) for STREAM + SSMOM
    rhoG = mw_rho_G(footing, body)
    s_G = 4 * np.pi * C.G_SI * rhoG * cfg['rM'] / cfg['a0']
    Rb = np.exp(np.linspace(np.log(1e-3), np.log(cfg['r_out']), 120))
    cellRbin = np.clip(np.searchsorted(Rb, g.RR) - 1, 0, Rb.size - 2)
    ann = np.pi * (Rb[1:] ** 2 - Rb[:-1] ** 2)
    use_ram = (mode == 'STREAM' and reading == 'SSMOM')

    Xi = psi.copy()

    def fields(Xi, sV_tau):
        Xi, res, it = g.newton(Xi, uout, C.k_hold, sV_tau, fh_in)
        R0, _ = g.resid_jac(np.zeros_like(Xi), uout, C.k_pois, sV_b + sV_tau, fp_in, want_jac=False)
        phi = lu.solve(-R0.ravel()).reshape(Xi.shape)
        if DROP_XI_FORCE:
            Vf = phi; Vo = uout
        else:
            Vf = phi - Xi; Vo = np.zeros_like(uout)
        Gr, Gt = g.grads(Vf, Vo)[:2]
        GrX, GtX = g.grads(Xi, uout)[:2]
        xcell = np.hypot(GrX, GtX)
        return Xi, res, it, -Gr, -Gt, xcell

    def accel(r_p, th_p, Rp, ar, at, A, sV_tot):
        idx, w = g.cic_weights(r_p, th_p)
        a_r = g.interp(idx, w, ar); a_t = g.interp(idx, w, at)
        s_, c_ = np.sin(th_p), np.cos(th_p)
        aR = a_r * s_ + a_t * c_
        aZ = a_r * c_ - a_t * s_ - A
        if use_ram:
            col = np.bincount(cellRbin.ravel(), weights=np.abs(sV_tot).ravel(), minlength=Rb.size - 1) / ann
            aram = s_G * cfg['w'] ** 2 / np.maximum(col, 1e-30)
            aram = np.minimum(aram, 100.0 * max(cfg['x_e'], 1.0))
            kb = np.clip(np.searchsorted(Rb, Rp) - 1, 0, Rb.size - 2)
            aZ = aZ - aram[kb]
        return aR, aZ

    def state(r_p, th_p, wq):
        idx, w = g.cic_weights(r_p, th_p)
        dep = g.deposit(idx, w, wq)
        return dep + sV_bg

    qc = [q_core, 0.0]                       # held core charge (grows when mobile charge falls into it), absorbed

    def body_acc(sV_tot, g_cb0):
        if mode == 'HC2':
            return 0.0, 0.0
        gcb = (np.where(core_cell, 0.0, sV_tot) * pull_w).sum()
        return (cfg['x_e'] + gcb - g_cb0) / (1.0 + qc[0]), gcb

    sV_tot = state(r_p, th_p, wq)
    g_cb_all0 = (sV_tot * pull_w).sum()
    g_cb0 = (np.where(core_cell, 0.0, sV_tot) * pull_w).sum()
    Xi, res, it, ar, at, xcell = fields(Xi, sV_tot)
    A, _ = body_acc(sV_tot, g_cb0)
    P(f"particles {r_p.size}, q_core {q_core:.5f}, q_in {q_in:.3e}, pull of all charge on baryons at t=0 "
      f"{g_cb_all0:.3e} (x_e {cfg['x_e']:.3f}); non-core {g_cb0:.3e}; rho_G {rhoG:.3e} kg/m^3 = s_G {s_G:.3e}; "
      f"hold residual {res:.1e} ({it})")
    aR, aZ = accel(r_p, th_p, Rp, ar, at, A, sV_tot)
    t = 0.0
    hist = []
    next_diag = 0.0
    dt_diag = t_end / 100.0
    nstep = 0
    n_flag_tot = 0
    max_x = 0.0
    max_newton = 0
    t0 = time.time()
    while True:
        if t >= next_diag - 1e-12 or t >= t_end:
            q = g.enclosed(sV_tot, q_in, allr)
            fE = q / qE; fI = q / qI
            inner = r_p < 2.0
            zc = (wq[inner] * Zp[inner]).sum() / max(np.abs(wq[inner]).sum(), 1e-30)
            hist.append(dict(t=t, A=A, q=q.tolist(), fE=fE.tolist(), fI=fI.tolist(), n=int(r_p.size),
                             zc_inner=zc, max_x=float(max_x)))
            P(f"t={t:8.4f} A/x_e={A / cfg['x_e'] if cfg['x_e'] else 0:7.4f} " +
              ' '.join(f"fE[{nm}]={fE[k]:.4f} fI={fI[k]:.4f}" for k, nm in enumerate(cfg['radii_names'])) +
              f" n={r_p.size} zc={zc:.3f} maxx={max_x:.1f} newt={max_newton} flag={n_flag_tot} wall={time.time() - t0:.0f}s")
            next_diag += dt_diag
            if len(hist) % 5 == 0:             # partial record, removed when the run ends
                json.dump(dict(partial=True, name=name, radii_names=cfg['radii_names'], qEFE=qE.tolist(),
                               qiso=qI.tolist(), ladder=ladder, T_s=cfg['T'], rM_m=cfg['rM'], x_e=cfg['x_e'],
                               history=hist), open(name + '_partial.json', 'w'))
            if t >= t_end:
                break
        # time step
        mob = np.abs(sV_tot - sV_bg) > 0
        Om2 = (np.abs(sV_tot / g.V) * xcell * (2 + xcell))[mob].max() if mob.any() else 1.0
        amag = np.hypot(aR, aZ) + 1e-30
        dt = min(0.25 / np.sqrt(Om2), 0.3 * np.min(np.sqrt(r_p * g.dln / amag)), 0.02 if body == 'WB' else 0.05,
                 t_end - t + 1e-12)
        dt = max(dt, 1e-7)
        # KDK
        vR += 0.5 * dt * aR; vZ += 0.5 * dt * aZ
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
        absorb = r_p < 0.75 * cfg['r_fz']     # charge falling into the stiff near zone joins the held core
        if absorb.any():
            ia, wa = g.cic_weights(r_p[absorb], th_p[absorb])
            sV_bg += g.deposit(ia, wa, wq[absorb])
            qc[0] += wq[absorb].sum() / (4 * np.pi); qc[1] += wq[absorb].sum() / (4 * np.pi)
            keep0 = ~absorb
            Rp, Zp, vR, vZ, r_p, th_p, wq = (x[keep0] for x in (Rp, Zp, vR, vZ, r_p, th_p, wq))
        keep = r_p < 0.95 * g.re[-1]
        if not keep.all():
            Rp, Zp, vR, vZ, r_p, th_p, wq = (x[keep] for x in (Rp, Zp, vR, vZ, r_p, th_p, wq))
        sV_tot = state(r_p, th_p, wq)
        Xi, res, it, ar, at, xcell = fields(Xi, sV_tot)
        max_newton = max(max_newton, it)
        max_x = max(max_x, float(xcell[np.abs(sV_tot - sV_bg) > 0].max()) if r_p.size else 0.0)
        A, _ = body_acc(sV_tot, g_cb0)
        aR, aZ = accel(r_p, th_p, Rp, ar, at, A, sV_tot)
        vR += 0.5 * dt * aR; vZ += 0.5 * dt * aZ
        if reading in ('SSHJ', 'SSMOM') and r_p.size:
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
            gloc = np.maximum(C.m_enc(cfg, rcell) / rcell ** 2, cfg['x_e'])
            vthr = 0.3 * np.sqrt(gloc * rcell)
            flag = (cnt >= 2) & (spread > vthr)
            if flag.any():
                n_flag_tot += int(flag.sum())
                pf = flag[cell]
                if reading == 'SSHJ':
                    newR = 0.5 * (out_v[0][0] + out_v[0][1]); newZ = 0.5 * (out_v[1][0] + out_v[1][1])
                else:
                    aw = np.abs(wq)
                    sw = np.bincount(cell, weights=aw, minlength=ncell) + 1e-300
                    newR = np.bincount(cell, weights=aw * vR, minlength=ncell) / sw
                    newZ = np.bincount(cell, weights=aw * vZ, minlength=ncell) / sw
                vR[pf] = newR[cell[pf]]; vZ[pf] = newZ[cell[pf]]
        t += dt
        nstep += 1
    # final summary
    qf = np.array(hist[-1]['q']); fE = qf / qE; fI = qf / qI
    nlab = len(radii)
    lad = np.array(ladder); fEl = fE[nlab:]
    below = np.nonzero(fEl < 0.5)[0]
    r_s = float(lad[below[0]]) if below.size else None
    # t90 per graded radius
    t90 = []
    ts = np.array([h['t'] for h in hist])
    for k in range(nlab):
        fk = np.array([h['fE'][k] for h in hist])
        tot = abs(fk[0] - fk[-1])
        if tot < 1e-3:
            t90.append(0.0); continue
        ok = np.abs(fk - fk[-1]) <= 0.1 * tot
        last_bad = np.nonzero(~ok)[0]
        t90.append(float(ts[last_bad[-1] + 1]) if last_bad.size else 0.0)
    summ = dict(name=name, body=body, footing=footing, mode=mode, reading=reading, start=start, jitter=jitter,
                x_e=cfg['x_e'], rM_m=cfg['rM'], T_s=cfg['T'], w_code=cfg['w'], rho_G_kg_m3=rhoG, s_G=s_G,
                r_fz=cfg['r_fz'], q_core=q_core, radii=radii, radii_names=cfg['radii_names'],
                ladder=ladder, qEFE=qE.tolist(), qiso=qI.tolist(),
                fE_final=fE[:nlab].tolist(), fI_final=fI[:nlab].tolist(), fE_ladder=fEl.tolist(),
                r_s_code=r_s, r_s_phys_m=(r_s * cfg['rM'] if r_s else None), t90_code=t90,
                t90_yr=[x * cfg['T'] / C.YR for x in t90], t_end=t_end, steps=nstep, A_final=hist[-1]['A'],
                max_x=max_x, max_newton=max_newton, flagged_cells_total=n_flag_tot,
                q_absorbed_into_core=qc[1], q_core_final=qc[0],
                g_cb_all0=g_cb_all0, history=hist, wall_s=time.time() - t0)
    P(f"FINAL fE={np.round(fE[:nlab], 4).tolist()} fI={np.round(fI[:nlab], 4).tolist()} r_s={r_s} "
      f"t90={np.round(t90, 3).tolist()} steps={nstep} wall={time.time() - t0:.0f}s")
    json.dump(summ, open(name + '.json', 'w'), indent=1)
    import os
    if os.path.exists(name + '_partial.json'):
        os.remove(name + '_partial.json')
    open(name + '.out', 'w').write("\n".join(log) + "\n")
    return summ


if __name__ == '__main__':
    a = sys.argv[1:]
    body, footing, mode, reading, start = a[:5]
    jitter = float(a[5]) if len(a) > 5 else 0.0
    tag = a[6] if len(a) > 6 else ''
    tend = float(a[7]) if len(a) > 7 else None
    main(body, footing, mode, reading, start, jitter, tag, tend)
