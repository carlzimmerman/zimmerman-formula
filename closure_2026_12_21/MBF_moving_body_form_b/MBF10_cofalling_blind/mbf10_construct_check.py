"""MBF10: can the frozen S-COF state be built inside the hold operator's range? (CANDIDATES 3, 8)

For each system, footing and R: the S-COF charge (isolated inside R, layer at R, static EFE outside) is put on MBF6's
grid and the hold equation div[k(|grad Xi|) grad Xi] = s_tau is solved with MBF6's full Newton for three values of the
regularisation eps (k_hold = (1 + eps x)/(1 + x)). The exact law (eps -> 0) bounds the hold flux |k x| below a0, so the
radial flux can jump across the layer by less than 2 a0; the frozen layer asks for a jump of 3 mu_e a0 cos(theta).
If the largest x in the solution grows as eps falls, the regularisation carries the flux: no state of the exact law.
Analytic side: inner flux at R from the isolated field, F_in = g_iso(R)/(a0 + g_iso(R)); outer flux needed at the
poles F_in -/+ 3 mu_e; the bound is |F| < 1.
"""
import json
import numpy as np
import mbf10_core as C

out = {}
lines = []
for system in ('WB', 'PAL4'):
    for footing in ('canonical', 'alt'):
        cfg = C.setup_body(system, footing)
        st = C.static_efe(cfg, verbose=False)
        g = st['grid']
        x_e = cfg['x_e']
        mu_e = x_e / (1 + x_e)
        for Rc in ('law', 'rt'):
            R = C.r_t_law(cfg) if Rc == 'law' else C.r_t_newton(cfg)
            g_iso = float(C.law_g(C.m_enc(cfg, R) / R ** 2))
            F_in = g_iso / (1 + g_iso)
            jump = 3 * mu_e
            need_front, need_back = F_in - jump, F_in + jump
            sV, iR = C.cof_charge(cfg, st, R)
            iL, w1, w2, sVring, sigma0 = C.layer_rings(cfg, g, R)
            sV[iL] += w1 * sVring; sV[iL + 1] += w2 * sVring
            gN_in = C.m_enc(cfg, g.re[0]) / g.re[0] ** 2
            fh_in = (C.law_g(gN_in) - gN_in) * g.Ar[0]
            row = dict(R=R, g_iso_R=g_iso, F_in=F_in, jump=jump, F_out_front=need_front, F_out_back=need_back,
                       analytic_within_bound=bool(abs(need_front) < 1 and abs(need_back) < 1), eps={})
            # the same charge without the layer, for comparison
            sV_nl, _ = C.cof_charge(cfg, st, R)
            for eps in (1e-3, 1e-4, 1e-5):
                C.EPS = eps
                for lab, src in (('with_layer', sV), ('no_layer', sV_nl)):
                    Xi, res, it = g.newton(st['psi'].copy(), st['uout'], C.k_hold, src, fh_in, maxit=200)
                    Gr, Gt = g.grads(Xi, st['uout'])[:2]
                    x = np.hypot(Gr, Gt)
                    k, _ = C.k_hold(x)
                    F = k * x
                    near = np.abs(np.log(g.rc / R)) < 3 * g.dln
                    row['eps'].setdefault(lab, {})[f'{eps:.0e}'] = dict(
                        residual=float(res), newton_it=int(it), max_x=float(x.max()),
                        max_x_near_R=float(x[near].max()), max_exact_flux_near_R=float((x / (1 + x))[near].max()),
                        max_reg_flux_near_R=float(F[near].max()))
            C.EPS = 1e-4
            key = f'{system}_{footing}_R{Rc}'
            out[key] = row
            lines.append(f"{key}: R={R:.4f} r_M, g_iso(R)={g_iso:.4f} a0, inner flux {F_in:.4f}, layer jump 3 mu_e = "
                         f"{jump:.4f}; outer flux needed at the poles {need_front:+.4f} (host side) / {need_back:+.4f} "
                         f"(far side); within |F| < 1: {row['analytic_within_bound']}")
            for lab in ('with_layer', 'no_layer'):
                lines.append(f"   {lab:10s} " + ' | '.join(
                    f"eps {e}: max x near R {v['max_x_near_R']:.1f} (all {v['max_x']:.1f}), regularised flux "
                    f"{v['max_reg_flux_near_R']:.3f}, residual {v['residual']:.1e} ({v['newton_it']} it)"
                    for e, v in row['eps'][lab].items()))
txt = "\n".join(lines)
print(txt)
json.dump(out, open('mbf10_construct_check.json', 'w'), indent=1)
open('mbf10_construct_check.out', 'w').write(txt + "\n")
