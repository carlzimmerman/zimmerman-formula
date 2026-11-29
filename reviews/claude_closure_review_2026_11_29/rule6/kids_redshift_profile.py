"""Ec3 literal group profile at three native redshifts and its KiDS-1000 shear.

Run with /opt/homebrew/Caskroom/miniconda/base/bin/python3 -B kids_redshift_profile.py
from this file's directory. Only the adjacent result JSON is written.
"""
import os
for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'
import json
import math
from pathlib import Path
import platform

import astropy
import numpy as np
import scipy
from scipy.stats import chi2

import kids1000_replay as replay

HERE = Path(__file__).resolve().parent
WL = replay.WL
Z_NODES = {0.0: 'z0', 0.5: 'z0.5', 1.0: 'z1'}
FOOTINGS = ('canonical', 'alt')
STAT_TOL = 0.002


def literal_profile(ns, foot, z, changed):
    default = ns['lay_case'](foot, z, 'Ec3', {})
    inner_cut = ns['VST'][foot]
    outer_cut = ns['C'].vstar_kms(foot, z)
    assert ns['POP']['z'] == z

    def profile(halo):
        speed = ns['F']['v_vir'](halo)
        if not inner_cut < speed <= outer_cut:
            return default(halo)
        radius = ns['XL'].rsurf_com(halo, foot, z, ns['CK3'])
        ns['CUR'][0] = radius
        try:
            r, reference, meta = ns['layout'](halo, foot, mode='Rb')
        finally:
            ns['CUR'][0] = 0.0
        assert meta['regime'] == 'cluster' and radius > 0
        baryons = ns['Bar'](halo, foot, r)
        ref_cold = reference - baryons
        law = ns['F']['phantom'](baryons, r, ns['F']['a0c'](foot))
        join = int(np.argmin(abs(r-radius)))
        assert 0 < join < len(r)-1 and abs(r[join]/radius-1) < 1e-12
        budget = ref_cold[-1]
        assert np.all(law[:join+1] <= budget) and budget > ref_cold[join]
        outer_multiplier = (budget - law[join]) / (budget - ref_cold[join])
        cold = law.copy()
        cold[join+1:] = law[join] + outer_multiplier * (ref_cold[join+1:] - ref_cold[join])
        full = baryons + cold
        assert outer_multiplier >= 0 and abs(full[-1]/reference[-1]-1) < 1e-11
        assert np.min(np.diff(cold)) >= -1e-12*budget
        assert np.min(np.diff(full)) >= -1e-12*full[-1]
        changed.append(dict(mass_Msun_h=float(halo['M']), velocity_km_s=float(speed),
                            R3_comoving_Mpc_h=float(radius), budget_used=float(law[join]/budget),
                            outer_multiplier=float(outer_multiplier)))
        return r, full, meta
    return profile


def halo_rows():
    source = WL / 'wlj2_hm.py'
    ns = {'__name__': '_redshift_halo', '__file__': str(source)}
    prefix, marker, _ = source.read_text().partition('\nRES = dict(lane="WLJ2"')
    assert marker
    exec(compile(prefix, str(source), 'exec'), ns)
    archived = replay.read(WL / 'wlj2_hm.json')
    held = replay.read(replay.SOURCE)
    assert np.array_equal(ns['KK'], archived['k']) and np.array_equal(ns['KK'], held['native_k_h_per_Mpc'])
    powers = {}
    for foot in FOOTINGS:
        powers[foot] = {}
        for z in Z_NODES:
            ns['setz'](z)
            selected = []
            fn = literal_profile(ns, foot, z, selected)
            baseline = ns['ratios_case'](foot, z, 'Ec3')
            base = ns['base'](foot, {})
            transforms, _ = ns['L']['U_set'](fn)
            spectrum, _, _ = ns['L']['spectra_ta'](transforms)
            rtot = 1 + (spectrum - base['PLta']) / base['Pstd']
            rbar = baseline['R_bar']
            old = archived['cases'][f'Ec3|{foot}|{z}']
            residual = max(np.max(abs(baseline[key] - old[key])) for key in ('R_tot', 'R_bar'))
            assert residual < 1e-11
            inner_cut = ns['VST'][foot]
            outer_cut = ns['C'].vstar_kms(foot, z)
            speeds = [ns['F']['v_vir'](hb) for hb in ns['L']['HB']]
            assert len(selected) == sum(inner_cut < v <= outer_cut for v in speeds)
            row = dict(baseline={'R_tot': baseline['R_tot'].tolist(), 'R_bar': rbar.tolist()},
                       literal={'R_tot': rtot.tolist(), 'R_bar': rbar.tolist()},
                       v_inner_cut_km_s=inner_cut, v_outer_cut_km_s=outer_cut,
                       n_bins=len(speeds), changed_bins=selected, archive_max_abs=float(residual))
            if z == 0:
                legacy = held['footings'][foot]['native']['fixed_baryon']
                row['held_profile_max_abs'] = max(float(np.max(abs(np.asarray(v) - legacy[key])))
                                                  for key,v in row['literal'].items())
                assert row['held_profile_max_abs'] < 1e-11
            powers[foot][z] = row
    return ns['KK'], powers


def run():
    kh, halos = halo_rows()
    ns = replay.native()
    survey = ns['SURV']['KiDS']
    k, powers, epochs, checks = replay.restore()
    alphas, checks['alpha_edges'] = replay.response(k, powers, epochs)
    actual = replay.read(WL / 'wlj2_shear.json')
    pins = replay.read(replay.CO2/'co2_rows.json')['P2']
    def project(ratios, sigma8):
        amplitude = (sigma8/.811)**2
        nodes = {}
        for z, key in Z_NODES.items():
            boost = np.interp(np.log(k), np.log(kh), ratios[z])
            p = powers[key] * amplitude**alphas[z] * boost
            nodes[z] = (p,p)
        run = dict(nodes=nodes, k=k, k_lo=k[0], k_hi=math.pi*1024/400, B=np.ones_like(k))
        return run, ns['Pmat'](run, 'F')
    eval_run, unity = project({z: np.ones_like(kh) for z in Z_NODES}, .811)
    keep = survey['pubkeep'] & (ns['support_mask'](survey, eval_run, unity) >= .9)
    subset = ns['subset'](survey, keep)
    assert subset['N'] == 104
    def fit(ratios, sigma8=.811):
        _, pm = project(ratios, sigma8)
        assert np.isfinite(pm).all()
        fitted = ns['fit'](survey, subset, pm)
        return dict(chi2=fitted['chi2'], chi2_data=fitted['chi2_data'], A_IA=fitted['A_IA'],
                    p=float(chi2.sf(fitted['chi2_data'], subset['N'])), redshift_shifts=fitted['dz'])
    fits = {}
    for foot, rows in halos.items():
        pin = pins[foot]['sigma8']
        baryons = {z: rows[z]['baseline']['R_bar'] for z in Z_NODES}
        reference = fit(baryons)
        pinned_reference = fit(baryons, pin)
        cases = {}
        for variant in ('baseline', 'literal'):
            ratios = {z: rows[z][variant]['R_tot'] for z in Z_NODES}
            unpinned = fit(ratios)
            cases[variant] = dict(unpinned=unpinned, cold_delta_chi2=unpinned['chi2'] - reference['chi2'],
                                  pinned=fit(ratios, pin))
        old_c5 = actual['C5_zb'][f'Ec3|{foot}']
        old_p4 = actual['P4_zb'][f'Ec3|{foot}']
        e = dict(reference=reference['chi2']-old_c5['chi2_bar'],
                 C5=cases['baseline']['cold_delta_chi2']-old_c5['d_cold'],
                 P4=cases['baseline']['pinned']['chi2']-old_p4['chi2'],
                 P4_data=cases['baseline']['pinned']['chi2_data']-old_p4['chi2_data'])
        assert max(abs(e[key]) for key in ('reference', 'C5')) < STAT_TOL, e
        # A one-ULP perturbation of each halo ratio probes nuisance optimizer
        # reproducibility at effectively unchanged spectra. Keep the nominal fit.
        variants = {}
        baseline_ratios = {z: rows[z]['baseline']['R_tot'] for z in Z_NODES}
        for label, direction in [('round_down', 0.), ('round_up', np.inf)]:
            perturbed = {z: np.nextafter(r, direction) for z, r in baseline_ratios.items()}
            variants[label] = fit(perturbed, pin)
        controls = {key: abs(v) < STAT_TOL for key, v in e.items()}
        fits[foot] = dict(pinned_sigma8=pin, unpinned_sigma8=.811, reference=reference,
                          pinned_reference=pinned_reference, variants=cases, archived_baseline_errors=e,
                          archive_tolerance=STAT_TOL, meets_archive_tolerance=controls,
                          pinned_baseline_single_ulp_check=variants,
                          profile_shift_C5=cases['literal']['cold_delta_chi2']-cases['baseline']['cold_delta_chi2'],
                          profile_shift_P4=cases['literal']['pinned']['chi2']-cases['baseline']['pinned']['chi2'])
    tracked = [Path(__file__), Path(replay.__file__), replay.SOURCE, replay.NATIVE, replay.SNAPSHOT,
               replay.RATIOS, replay.RATIOS.parent/'cfg917_T1x.json', replay.FITS, replay.COV, replay.CO2/'co2_shear.json',
               replay.CO2/'co2_rows.json', WL/'wlj2_shear.py', WL/'wlj2_shear.json', WL/'wlj2_hm.json', WL/'wlj2_hm.py']
    shell_dir = replay.ROOT/'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells'
    tracked.extend(sorted(shell_dir.glob('xj1_shells_*.json')))
    bx = replay.ROOT/'closure_2026_11_10/BX1_fixed_amplitude_reference'
    tracked.extend((bx/'bx1_compare.json', bx/'bx1_splice_pairA_N512.json'))
    priors = replay.read(replay.SOURCE)['input_sha256']
    assert all(replay.sha(replay.ROOT/key) == value for key,value in priors.items())
    return dict(assertion_tested='Sensitivity to replacing the enclosed cold profile of V_stiff < v_vir <= v*(z) group bins at fixed baryons, FLD1-derived R3, reference and budget. Original native KiDS redshift bracket, reconstructed supported P0, PM distances, nominal nuisances only.',
                limits='Post-hoc sensitivity; z nodes 0,0.5,1 with native power interpolation/tails and inherited radial and halo mass grids. No DES survey, DESI distances, other nuisance brackets, amplitude scan or combined regrade.',
                software=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, astropy=astropy.__version__),
                source_sha256={**priors, **{str(p.relative_to(replay.ROOT)):replay.sha(p) for p in tracked}},
                numerical_controls=checks, selected_zero_based=np.flatnonzero(keep).tolist(),
                k_h_Mpc=kh.tolist(), halo_ratios=halos, nominal_KiDS_fits=fits)


if __name__ == '__main__':
    out = run()
    (HERE / 'kids_redshift_profile.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for foot, row in out['nominal_KiDS_fits'].items():
        print(foot, 'C5 profile shift', row['profile_shift_C5'], 'P4 profile shift', row['profile_shift_P4'])
