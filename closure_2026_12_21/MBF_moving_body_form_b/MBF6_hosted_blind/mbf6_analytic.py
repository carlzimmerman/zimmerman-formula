"""MBF6: analytic parts (both footings, never pooled).

1. Linear response of a uniform held background (derived in RESULT.md section 1):
   d_t^2 drho_k + Omega_k^2 drho_k = 4 pi G rho_0 rho_b,k,  Omega_k^2 = 4 pi G rho_0 (M_k - 1),
   M_k = k^2 / (k.K.k), K = (1 - mu_e) I - mu_e L_e e e; checked against V3 line 61 (M from 1 + x to (1 + x)^2).
2. The host's own charge as a medium for the body: response time 1/Omega_G against the crossing time r/w.
3. MS with the host stream: focusing and the stream's share of the charge within r, against Q_EFE(<r).
4. SS (Hamilton-Jacobi) with the host stream: the body's clock is swept in about 4 r / w (mbf6_ss_hj.py).
5. SS momentum-sticky bracket: ram acceleration rho_G w^2 pi r^2 / Q_EFE(<r) against g_ext; mass loading.
6. mu_K = 0.1 per Mpc: size of the mu_K^2 Xi term on the body scale.
7. Test-shell estimate for MS free fall (point mass): shells starting inside r_e/2 stay bound, r_e = sqrt(G M / g_ext).
"""
import json
import numpy as np
import mbf6_core as C
from mbf6_mw_rho import rho_G as mw_rho_G

MU_K = 0.1 / (1e3 * C.KPC)


def mu(x):
    return x / (1 + x)


def Mfac(x, cosang):
    """k^2 / (k.K.k) for k at angle with cos = cosang to the field direction."""
    mue = mu(x); L = 1.0 / (1 + x)
    kKk = (1 - mue) - mue * L * cosang ** 2
    return 1.0 / kKk


out = {}
lines = []
for x in (0.1, 1.0, 1.9):
    lines.append(f"dispersion check x={x}: M(parallel)={Mfac(x, 1.0):.6f} vs (1+x)^2={(1 + x) ** 2:.6f}; "
                 f"M(perp)={Mfac(x, 0.0):.6f} vs 1+x={1 + x:.6f}")
for body in ('WB', 'PAL4'):
    for ft in ('canonical', 'alt'):
        cfg = C.setup_body(body, ft)
        a0 = cfg['a0']; rM = cfg['rM']; GM = cfg['GM']
        g_ext = cfg['x_e'] * a0
        w = cfg['w'] * np.sqrt(a0 * rM)
        rhoG = mw_rho_G(ft, body)
        st = C.static_efe(cfg, verbose=False)
        radii = np.array(cfg['radii'])
        qE = st['grid'].enclosed(st['sV_ph'], st['q_in'], radii)          # units M_b
        QE = qE * GM / C.G_SI                                              # kg
        rp = radii * rM
        x_e = cfg['x_e']
        OmG_par = np.sqrt(4 * np.pi * C.G_SI * rhoG * ((1 + x_e) ** 2 - 1))
        OmG_perp = np.sqrt(4 * np.pi * C.G_SI * rhoG * x_e)
        t_cross = rp / w
        d = dict(x_e=x_e, rM_m=rM, T_s=cfg['T'], w_ms=w, g_ext=g_ext, rho_G_kg_m3=rhoG,
                 radii_names=cfg['radii_names'], radii_m=rp.tolist(), Q_EFE_Msb=qE.tolist(),
                 host_response_time_yr=[1 / OmG_par / C.YR, 1 / OmG_perp / C.YR],
                 crossing_time_yr=(t_cross / C.YR).tolist(),
                 host_medium_suppression=((rp * OmG_perp / w) ** 2).tolist(),
                 focusing_drho_over_rhoG=(GM / (rp * w ** 2)).tolist(),
                 stream_share_of_Q=((4 * np.pi / 3) * rhoG * rp ** 3 / QE).tolist(),
                 rhoG_over_cloud_mean=(rhoG / (QE / (4 * np.pi / 3 * rp ** 3))).tolist(),
                 SS_HJ_sweep_time_yr=(4 * rp / w / C.YR).tolist(),
                 ram_over_gext=(rhoG * w ** 2 * np.pi * rp ** 2 / QE / g_ext).tolist(),
                 loading_per_Myr_over_Q=(rhoG * w * np.pi * rp ** 2 * 1e6 * C.YR / QE).tolist(),
                 muK2_r2=((MU_K * rp) ** 2).tolist())
        if cfg['kind'] == 'point':
            r_e = np.sqrt(GM / g_ext)
            d['r_e_m'] = r_e; d['r_e_kAU'] = r_e / (1e3 * C.AU)
            d['test_shell_r_s_kAU'] = 0.5 * r_e / (1e3 * C.AU)
            d['test_shell_r_s_code'] = 0.5 * r_e / rM
        else:
            rr = np.linspace(0.01, 20, 20000) * rM
            gN = GM * C.plummer_m(rr / rM, cfg['a_pl']) / rr ** 2
            d['max_gN_over_gext'] = float(gN.max() / g_ext)
            d['r_at_max_gN_pc'] = float(rr[np.argmax(gN)] / C.PC)
        out[f'{body}_{ft}'] = d
        lines.append(f"{body} {ft}: x_e={x_e:.4f} rho_G={rhoG:.3e} kg/m^3, w={w / 1e3:.1f} km/s")
        lines.append(f"   radii {cfg['radii_names']} = {np.round(radii, 4).tolist()} r_M; Q_EFE(<r)/M_b = {np.round(qE, 4).tolist()}")
        lines.append(f"   host medium response time 1/Omega_G = {d['host_response_time_yr'][0]:.3e} (par) / "
                     f"{d['host_response_time_yr'][1]:.3e} (perp) yr; crossing r/w = {np.round(d['crossing_time_yr'], 1).tolist()} yr; "
                     f"suppression (r Omega/w)^2 = {np.array(d['host_medium_suppression'])}")
        lines.append(f"   MS stream: focusing drho/rho_G = {np.array(d['focusing_drho_over_rhoG'])}; stream share of Q(<r) = "
                     f"{np.array(d['stream_share_of_Q'])}; rho_G / mean cloud density = {np.array(d['rhoG_over_cloud_mean'])}")
        lines.append(f"   SS-HJ sweep time 4r/w = {np.round(d['SS_HJ_sweep_time_yr'], 1).tolist()} yr")
        lines.append(f"   SS-sticky ram / g_ext = {np.round(d['ram_over_gext'], 4).tolist()}; mass loading per Myr / Q = "
                     f"{np.round(d['loading_per_Myr_over_Q'], 5).tolist()}")
        lines.append(f"   mu_K^2 r^2 = {np.array(d['muK2_r2'])}")
        if 'r_e_m' in d:
            lines.append(f"   r_e = sqrt(GM/g_ext) = {d['r_e_kAU']:.3f} kAU; test-shell MS r_s ~ r_e/2 = {d['test_shell_r_s_kAU']:.3f} kAU "
                         f"({d['test_shell_r_s_code']:.3f} r_M)")
        else:
            lines.append(f"   max over r of g_N(r) / g_ext = {d['max_gN_over_gext']:.3f} (at {d['r_at_max_gN_pc']:.1f} pc): "
                         f"the baryons' pull never reaches the push")
txt = "\n".join(lines)
print(txt)
json.dump(out, open('mbf6_analytic.json', 'w'), indent=1)
open('mbf6_analytic.out', 'w').write(txt + "\n")
