#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- 1D spherical collapse with the shift-symmetric braid current.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/scripts/collapse.py

Device (stated in FROZEN_CRITERIA.md section 6, simplified here and declared):
  * two Lagrangian shell sets, N=480: baryon shells (5.41 M_b, gravity only) and charge shells
    (59.5 M_b, gravity + the record's carrier force W'(p), p = (Q-C)/x^2);
  * initial state at turnaround: charge in the record's held configuration, p_i = g_i/(1+g_i),
    C_i = Q_i - p_i x_i^2 (so a_c = 0 initially), baryons at rest;
  * the carrier profile C is frozen at its initial values (declared approximation; the carrier
    equation's relaxation is not re-solved each step);
  * braid current J = beta_tr rho_b (Theta_c - Theta_b)(u_b - u_c) u_c, Theta = div(x^2 u)/x^2,
    u_c = d_x theta; rho_b from the baryon shells; Q_deliv = -int 4 pi R3^2 J(R3) dtau (inward +);
  * N1 carrier wave: delta C_tt = c_c^2 lap(delta C) + S, S normalised so int 4 pi x^2 S dx =
    dE/dt with dE = (DeltaE_record/Q_req) dQ_deliv; radiated fraction = outgoing flux / E_in.

Writes collapse.out / collapse.json.  Reads the record's committed numbers read-only.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import os
import numpy as np

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
W11 = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_G11A_WITNESS')
WGN = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_FORMATION_NORM')
LINES = []
OUT = {"lane": "QW6_G3_PHANTOM_BRAID", "wave": "2026-12-12", "terminal_line": TERM}
G_SI, MSUN, KPC, MPC = 6.67430e-11, 1.98892e30, 3.0856775814913673e19, 3.0856775814913673e22
R3_KPC, SHARE, M_TOT, NS = 86.53, 5.41, 59.5, 480
MU = 198.0 / MPC


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s); print(s)


def load(p):
    with open(p) as fh:
        return json.load(fh)


def run(foot, beta_tr, cc=1.0, dtau=0.05, taumax=600.0):
    j11 = load(os.path.join(W11, 'QW5_G11A_WITNESS_results.json'))
    jnorm = load(os.path.join(WGN, 'QW5_FORMATION_NORM_results.json'))
    a0 = j11['constants']['a0'][foot]
    Mb = j11['constants']['M_b_Msun']
    rm = jnorm['sections']['benchmark']['checks'][0]['measured'][foot]['r_M_computed']
    C3 = j11['pairs']['K2'][foot]['C_law_R3']
    Qreq = j11['pairs']['K2'][foot]['Q_req_R3_Msun'] / Mb
    R3 = R3_KPC * KPC / rm
    x_ta = (1.026156 if foot == 'canonical' else 1.026252) * MPC / rm
    alpha = math.log(M_TOT / C3) / math.log(x_ta / R3)
    Mencl = C3 * Mb * MSUN
    dE = G_SI * Mencl * Qreq * Mb * MSUN * (1.0 / (R3_KPC * KPC) - 1.0 / (x_ta * rm))

    f = (np.arange(NS) + 0.5) / NS
    # initial profile: the record's power-law slope alpha outside a finite core y_c = 0.1 x_ta
    # (a cored profile; the pure cusp collapses from the centre at tau ~ 0.05 and stops the run)
    yc = 0.1
    fc = yc ** alpha
    x0 = np.where(f < fc, x_ta * yc * (f / fc) ** (1.0 / 3.0), x_ta * f ** (1.0 / alpha))
    mb = np.full(NS, SHARE / NS)
    q0 = np.where(x0 > R3, M_TOT / NS, 0.0)
    mtot_i = M_TOT * f                      # enclosed total mass at x0
    g_i = mtot_i / np.maximum(x0, 1e-9) ** 2
    p0 = g_i / (1.0 + g_i)
    C0 = q0 - p0 * x0 ** 2
    # carriers frozen
    xb, ub = x0.copy(), np.zeros(NS)
    xc, uc = x0.copy(), np.zeros(NS)
    qc = q0.copy()
    tau = 0.0
    Qdel = 0.0
    tau_cross = None
    # wave grid
    NX = 800
    xw = np.linspace(0.02, 1.5 * x_ta, NX)
    dx = xw[1] - xw[0]
    dC = np.zeros(NX); dCt = np.zeros(NX)
    E_in = 0.0; E_out = 0.0
    vals = []
    while tau < taumax:
        ob = np.argsort(xb); oc = np.argsort(xc)
        mb_s = mb[ob]; qc_s = qc[oc]
        xs = xb[ob]; xq = xc[oc]
        cmb = np.concatenate(([0.0], np.cumsum(mb_s)))
        cqc = np.concatenate(([0.0], np.cumsum(qc_s)))
        # total enclosed at baryon/charge radii
        Mb_b = cmb[np.searchsorted(xs, xb, side='right')]
        Q_b = cqc[np.searchsorted(xq, xb, side='right')]
        Mb_c = cmb[np.searchsorted(xs, xc, side='right')]
        Q_c = cqc[np.searchsorted(xq, xc, side='right')]
        g_b = (Mb_b + Q_b) / np.maximum(xb, 1e-9) ** 2
        g_c = (Mb_c + Q_c) / np.maximum(xc, 1e-9) ** 2
        # p from the frozen carriers
        p = (qc - C0) / np.maximum(xc, 1e-9) ** 2
        Wp = p / (1.0 - np.minimum(np.abs(p), 0.9999))
        ab = -g_b
        ac = -g_c + Wp
        # fields on the wave grid
        ub_f = np.interp(xw, xs, ub[ob], left=ub[ob][0], right=ub[ob][-1])
        uc_f = np.interp(xw, xq, uc[oc], left=uc[oc][0], right=uc[oc][-1])
        # baryon density
        dm = np.concatenate(([0.0], np.cumsum(mb_s)))
        rho_b = np.interp(xw, xs, np.gradient(dm, np.concatenate(([1e-9], xs)))[1:] / (4 * math.pi * xs ** 2))
        def divu(xg, u):
            return np.gradient(xg ** 2 * u, xg) / xg ** 2
        Th_b = divu(xw, ub_f); Th_c = divu(xw, uc_f)
        Jc = beta_tr * rho_b * (Th_c - Th_b) * (ub_f - uc_f) * uc_f
        jR = np.interp(R3, xw, Jc)
        dQ = -4.0 * math.pi * R3 ** 2 * jR * dtau
        Qdel += dQ
        # braid exchange between charge shells (flux at face midpoints)
        jf = np.interp(0.5 * (xq[1:] + xq[:-1]), xw, Jc)
        xf = 0.5 * (xq[1:] + xq[:-1])
        dqs = np.zeros(NS)
        dqs[1:] += 4 * math.pi * xf ** 2 * jf * dtau
        dqs[:-1] -= 4 * math.pi * xf ** 2 * jf * dtau
        qc[oc] += dqs
        qc = np.maximum(qc, 0.0)
        # N1 wave: source from the released power at R3
        dEdt = (dE / Qreq) * (-4.0 * math.pi * R3 ** 2 * jR)
        shape = np.exp(-0.5 * ((xw - R3) / (R3 / 6.0)) ** 2)
        src = dEdt * shape / (np.sum(shape) * 4 * math.pi * xw ** 2 * dx)
        lap = (np.roll(dC, -1) - 2 * dC + np.roll(dC, 1)) / dx ** 2 + (2.0 / xw) * (np.roll(dC, -1) - np.roll(dC, 1)) / (2 * dx)
        dCt[1:-1] += dtau * (cc * cc * lap[1:-1] + src[1:-1])
        dC += dtau * dCt
        dC[0] = 0.0
        # Mur-style absorbing outer boundary
        cfl = cc * dtau / dx
        if cfl > 0:
            dC[-1] = dC[-2] + (cfl - 1.0) / (cfl + 1.0) * (dC[-2] - dC[-1])
            dCt[-1] = -(dC[-1] - dC[-2]) / dx * cc
        E_out += 4 * math.pi * xw[-1] ** 2 * (-cc * cc * dCt[-1] * (dC[-1] - dC[-2]) / dx) * dtau
        # work done by the source on the field (same units as E_out; the ratio is scale-free)
        E_in += float(np.sum(src * dCt * 4 * math.pi * xw ** 2) * dx) * dtau
        # advance shells
        ub += dtau * ab; xb += dtau * ub
        uc += dtau * ac; xc += dtau * uc
        tau += dtau
        if int(tau / dtau) % 200 == 0:
            vals.append((tau, float(np.sum(qc[xc < R3])), Qdel, xb[ob][0]))
        if np.any(np.diff(xb[ob]) <= 0) or np.any(xb < 0.003) or np.any(xc < 0.003):
            tau_cross = tau
            break
    # settle: the shells are frozen; the wave keeps running for 2 x_out / c_c so the escaping
    # front is counted (FROZEN_CRITERIA section 6.5)
    tsettle = 6.0 * xw[-1] / cc
    nset = int(tsettle / dtau)
    for _ in range(nset):
        lap = (np.roll(dC, -1) - 2 * dC + np.roll(dC, 1)) / dx ** 2 + (2.0 / xw) * (np.roll(dC, -1) - np.roll(dC, 1)) / (2 * dx)
        dCt[1:-1] += dtau * cc * cc * lap[1:-1]
        dC += dtau * dCt
        dC[0] = 0.0
        cfl = cc * dtau / dx
        if cfl > 0:
            dC[-1] = dC[-2] + (cfl - 1.0) / (cfl + 1.0) * (dC[-2] - dC[-1])
            dCt[-1] = -(dC[-1] - dC[-2]) / dx * cc
        E_out += 4 * math.pi * xw[-1] ** 2 * (-cc * cc * dCt[-1] * (dC[-1] - dC[-2]) / dx) * dtau
    rad = (E_out / E_in) if E_in > 0 else float('nan')
    return dict(foot=foot, beta=beta_tr, tau_end=tau, tau_cross=tau_cross, Q_deliv=Qdel,
                Q_req=Qreq, R3=R3, x_ta=x_ta, alpha=alpha, rm=rm, a0=a0, Mb=Mb, dE=dE,
                rad_frac=rad, E_in=E_in, E_out=E_out,
                q_inside=float(np.sum(qc[xc < R3])), trace=vals)


def main():
    say("QW6_G3_PHANTOM_BRAID collapse device: %d shells, M_tot=%.1f M_b, share=%.2f, R3=%.2f kpc"
        % (NS, M_TOT, SHARE, R3_KPC))
    say("")
    for foot in ("canonical", "alt"):
        r1 = run(foot, 1.0)
        say("%-9s beta_tr=1       tau_end=%7.2f cross=%s Q_deliv=%+.6e M_b (Q_req=%.6f) ratio=%+.3e q_inside=%.6f"
            % (foot, r1['tau_end'], ("%.2f" % r1['tau_cross']) if r1['tau_cross'] else "none",
               r1['Q_deliv'], r1['Q_req'], r1['Q_deliv'] / r1['Q_req'], r1['q_inside']))
        OUT.setdefault('runs', []).append({k: v for k, v in r1.items() if k != 'trace'})
        breq = None
        if abs(r1['Q_deliv']) > 0:
            breq = r1['Q_req'] / r1['Q_deliv']
        # three fixed-point rounds: the crossing time moves with beta
        r2 = r1
        for _ in range(3):
            if breq is None or abs(r2['Q_deliv']) == 0:
                break
            breq = breq * r2['Q_req'] / r2['Q_deliv']
            r2 = run(foot, breq)
        OUT.setdefault('beta_req', {})[foot] = breq
        say("%-9s beta_req=%.6e tau_end=%7.2f cross=%s Q_deliv=%+.6e ratio=%.4f rad=%.4f q_inside=%.6f"
            % (foot, breq if breq else float('nan'), r2['tau_end'],
               ("%.2f" % r2['tau_cross']) if r2['tau_cross'] else "none",
               r2['Q_deliv'], r2['Q_deliv'] / r2['Q_req'], r2['rad_frac'], r2['q_inside']))
        OUT.setdefault('runs', []).append({k: v for k, v in r2.items() if k != 'trace'})
    OUT["terminal_line"] = TERM
    LINES.append(TERM)
    with open(os.path.join(LANE, 'collapse.out'), 'w') as fh:
        fh.write("\n".join(LINES) + "\n")
    with open(os.path.join(LANE, 'collapse.json'), 'w') as fh:
        json.dump(OUT, fh, indent=1, sort_keys=True)
    say("")
    say(TERM)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
