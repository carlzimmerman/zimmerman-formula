#!/usr/bin/env python3
"""GCR1 S4-1 (H4): QSG2's seed channels with gated dust at mu = mu_B1b (exact), sharp-k Sheth-Tormen on the cut spectra.

The gate is invisible at linear order (F3C: S'(0) = 0; PIK1's theorem), so the gated dust's linear cut ratio is QSG2's
POLY / TPA1 ratio at mu_B1b, computed here with QSG2's library (imported read only; sys.dont_write_bytecode set, so no
__pycache__ is written into QSG2's folder; nothing is saved there). The functions ctx, n_curve, zfirst, timing and
label are COPIED from ../../closure_2026_11_19/QSG2_form_b_seed_timing/qsg2_stageBC.py.
Reported: the seed halos' coarse gate at z_first and the CP02 test at their virial dust density (S2's mechanism).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_seeds.py -> gcr1_seeds.out / gcr1_seeds.json
"""
import json
import math
import sys
import time

sys.dont_write_bytecode = True
import gcr1_lib as GL  # noqa: E402

QDIR = GL.REPO / 'closure_2026_11_19' / 'QSG2_form_b_seed_timing'
sys.path.insert(0, str(QDIR))
import qsg2_lib as L  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
log = GL.Log(GL.HERE / 'gcr1_seeds.out')
log(f'GCR1 S4-1 (H4): QSG2 channels with gated dust at mu_B1b. {GL.NOTE}')
CH = {"LIGHT": (1e2, 2e3), "HEAVY-4": (1e4, 1e4), "HEAVY-5": (1e5, 1e4)}


# ---------------- copied from qsg2_stageBC.py
def ctx(name):
    s = L.camb_spectra(name); c = L.cosmo(name)
    return dict(name=name, spec=s, Pg=L.P_on_grid(s), z=list(s["z"]), h=c["h"], Om=float(s["omega_m_tot"]),
                OL=float(s["OL"]), rho=L.RHO_CRIT_H2 * float(s["omega_cb"]))


def n_curve(ncum, T, cx):
    Mmin = np.array([L.M_of_T(T, z, cx["h"], cx["Om"], cx["OL"]) for z in L.Z_FINE])
    lnc = np.log(np.maximum(ncum, 1e-300))
    return np.exp(np.array([np.interp(math.log(m), L.LNM, row) for m, row in zip(Mmin, lnc)])), Mmin


def zfirst(ncurve, nlrd):
    idx = np.where(ncurve >= nlrd)[0]
    return float(L.Z_FINE[idx[0]]) if len(idx) else None


def timing(cx, Pg, filt):
    sig = L.sigma_tophat(Pg, cx["rho"]) if filt == "tophat" else L.sigma_sharpk(Pg, cx["rho"])
    ncum = L.n_cum_fine(sig, cx["z"], cx["rho"])
    curves = {T: n_curve(ncum, T, cx) for T in (2e3, 1e4)}
    out = {}
    for ch, (Ms, T) in CH.items():
        for nl in L.NLRD:
            zf = zfirst(curves[T][0], nl)
            cell = dict(z_first=zf, M_halo=(float(curves[T][1][list(L.Z_FINE).index(zf)]) if zf is not None else None))
            for D in L.DUTIES:
                lm = L.log_M_reached(Ms, zf, cx["spec"], D); cell[f"logM_D{D}"] = lm
                cell[f"met_D{D}"] = {str(t): (lm is not None and lm >= t) for t in L.TARGETS}
            out[f"{ch}|{nl:g}"] = cell
    host = {f"{nl:g}": L.n_above(ncum, L.Z_OBS, 1e10) / nl for nl in L.NLRD}
    return out, host


def label(t, ch, D=1.0, target=L.HEADLINE):
    m = [t[f"{ch}|{nl:g}"][f"met_D{D}"][str(target)] for nl in L.NLRD]
    return "MET" if all(m) else ("NOT MET" if not any(m) else ("SPLIT" if m[0] else "SPLIT (reversed)"))
# ---------------- end of copy


res = {'note': GL.NOTE, 'footings': {}}
ZN_ODE = [z for z in L.Z_NODES if z >= 6]
qres = json.load(open(QDIR / 'qsg2_results.json'))
for foot in ('canonical', 'alt'):
    mu = GL.setting(foot)['muB1b']
    cx = ctx(foot)
    t0 = time.time()
    ref, tab = L.ratio_table(foot, ('poly', 'tpa1'), [mu], ZN_ODE)
    tref, _ = timing(cx, cx['Pg'], 'sharpk')
    R = dict(mu=mu, ratio_seconds=time.time() - t0, brackets={})
    allmet = True
    for br in ('poly', 'tpa1'):
        Pc = L.apply_ratio(cx['Pg'], tab[(br, mu)], ZN_ODE, cx['z'])
        tm, host = timing(cx, Pc, 'sharpk')
        labs = {ch: label(tm, ch) for ch in CH}
        allmet &= all(v == 'MET' for v in labs.values())
        # cross-check against QSG2's own grid cell at 1e7 per Mpc
        cell = qres['scan'][foot]['cells'].get(f'{br}|{1e7:.6e}', {})
        cmp = {k: (tm[k]['z_first'], cell.get(k, {}).get('z_first')) for k in tm}
        R['brackets'][br] = dict(labels=labs, timing={k: dict(z_first=v['z_first'], M_halo=v['M_halo'],
                                                            logM_D1=v['logM_D1.0']) for k, v in tm.items()},
                                 qsg2_grid_1e7_zfirst=cmp, R2_min=float(np.min(tab[(br, mu)])))
        log(f'{foot} {br} at mu_B1b {mu:.4e}: ' + '; '.join(f'{ch} {labs[ch]}' for ch in CH)
            + ' | z_first (this, QSG2 grid 1e7): ' + '; '.join(f'{k} {a} / {b}' for k, (a, b) in cmp.items()))
    R['H4_MET'] = bool(allmet)
    # reported: the seed halos' coarse gate and the CP02 test at their virial dust density (S2 mechanism)
    th = GL.thresholds(foot)
    rep = {}
    for k, v in R['brackets']['tpa1']['timing'].items():
        if v['z_first'] is None:
            continue
        z, M = v['z_first'], v['M_halo']
        rv = L.r_vir_phys_kpc(M, z, cx['h'], cx['Om'], cx['OL'])
        murv = th['mu'] * rv
        Rxi = 18 * math.pi ** 2 * (1 + z) ** 3
        cells = {}
        for br in ('raw', 'blend'):
            for lx in GL.LOGXI[(foot, br)]:
                xi = 10 ** lx
                ok, nbad, ub = GL.band_test(foot, Rxi / xi, xi, br)
                cells[f'{br}|{lx}'] = dict(u_coarse=Rxi / xi / murv ** 2, R=Rxi / xi, healthy_across_band=ok, n_unhealthy=nbad)
        rep[k] = dict(z_first=z, M_halo=M, r_vir_pc=rv * 1e3, mu_r_vir=murv, R_times_xi=Rxi, cells=cells)
        log(f'   reported {foot} {k}: z {z}, M {M:.2e}, r_vir {rv * 1e3:.1f} pc, mu r_vir {murv:.0f}; R xi = {Rxi:.3e}; '
            + '; '.join(f'{c}: u~{d["u_coarse"]:.2e}, band {"healthy" if d["healthy_across_band"] else "UNHEALTHY"}'
                        for c, d in cells.items()))
    R['seed_halo_gate_reported'] = rep
    res['footings'][foot] = R
    log(f'S4-1 {foot}: H4 {"MET (every channel, both brackets)" if allmet else "NOT MET in some channel"}')
res['runtime_s'] = time.time() - T0
log(f'runtime {res["runtime_s"]:.1f} s')
(GL.HERE / 'gcr1_seeds.json').write_text(json.dumps(res, indent=1, default=float))
