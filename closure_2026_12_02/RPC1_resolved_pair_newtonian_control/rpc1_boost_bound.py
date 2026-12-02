#!/usr/bin/env python3
"""RPC1 step 0: form B's boost in the control window, from the law's own numbers,
on both footings (canonical a0 = 9.36e-11, alt a0 = 1.13e-10 m/s^2). Pre-data.

Law (form B): g^2/(a0 + g) = gN. Velocity boost at fixed orbit sqrt(g/gN).
(1) Analytic worst pair: smallest total mass (0.464 Msun) at the largest projected
    separation (400 AU); y_proj is an upper bound on nothing, so (2) is the real bound.
(2) Population: the registered Newtonian MC in the lane's window; each pair's boost is
    evaluated at its TRUE 3-D separation (y_true <= y_proj), with the worst-case
    external-field reduction y_eff = y_true - y_extN (anti-aligned field; the law's
    boost is larger at smaller argument, so this over-states the boost). The shift of
    the capped median v-tilde is the quantity the control statistic measures.
"""
import json, os
import numpy as np
import rpc1_common as C

out = {}
for name, a0 in (('canonical', C.A0_CAN), ('alt', C.A0_ALT)):
    gN_worst = C.G * C.M_LO * C.MSUN / (C.S_MAX_AU * C.AU) ** 2
    yw = gN_worst / a0
    bw = float(C.formB_velocity_boost(yw) - 1)
    pop = C.model_population(seed=11, n=1_200_000, chunks=4)
    yt = pop['g_true'] / a0
    yE = float(C.y_extN(a0))
    yeff = np.maximum(yt - yE, 1e-3)
    vN = C.model_vt(pop)
    gam = C.formB_velocity_boost(yeff)
    vX = (gam * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (gam * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vB = np.hypot(vX, vY) / pop['vc_obs']
    mN, _ = C.capped_median(vN); mB, _ = C.capped_median(vB)
    out[name] = dict(a0=a0, y_extN=yE, y_proj_worst_pair=yw, boost_worst_pair=bw,
                     n_model=int(len(yt)), y_true_p01=float(np.percentile(yt, 1)),
                     y_true_median=float(np.median(yt)),
                     frac_y_true_below_10=float(np.mean(yt < 10)),
                     boost_median_pair=float(np.median(gam) - 1),
                     boost_p99_pair=float(np.percentile(gam, 99) - 1),
                     median_vt_shift=float(mB / mN - 1))
    print(f"{name:9s} a0={a0:.3e}  worst pair y_proj={yw:.0f} boost={bw:.2e} | "
          f"pop: y_true 1%={out[name]['y_true_p01']:.0f} median={out[name]['y_true_median']:.0f} "
          f"boost median-pair={out[name]['boost_median_pair']:.2e} 99%-pair={out[name]['boost_p99_pair']:.2e} "
          f"| median-vt shift={out[name]['median_vt_shift']:.2e}")
bound = max(max(v['median_vt_shift'], v['boost_median_pair']) for v in out.values())
out['stated_bound'] = ("form B moves the control statistic by less than "
                       f"{max(1e-3, np.ceil(bound * 1e4) / 1e4):.4f} on either footing (worst-case EFE)")
print(out['stated_bound'])
json.dump(out, open(os.path.join(C.HERE, 'rpc1_boost_bound.json'), 'w'), indent=1)
