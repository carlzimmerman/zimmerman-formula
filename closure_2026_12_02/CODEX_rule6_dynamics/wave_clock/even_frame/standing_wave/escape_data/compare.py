"""Compare isolated-potential escape thresholds. R in kpc, speeds in km/s, masses in Msun."""
import configparser
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import trapezoid
from scipy.special import ellipkm1

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'dr4_push_2026_11_05').is_dir())
CURVE = ROOT / 'dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json'
MODEL = HERE / 'McMillan17.ini'
G = 4.30091e-6


def work(curve, lower, upper, stretch=1.):
    r = np.array(curve['R']) * stretch
    v = np.array(curve['V'])
    x = np.log(np.r_[lower, r[(r > lower) & (r < upper)], upper])
    # Piecewise-linear interpolation of v^2 in ln r is linear in each knot value.
    weights = np.array([trapezoid(np.interp(x, np.log(r), col), x) for col in np.eye(len(r))])
    assert r[0] <= lower < upper <= r[-1]
    assert abs(sum(weights)-np.log(upper/lower)) < 1e-12
    W = weights @ (v*v)
    err = np.hypot(np.linalg.norm(2*weights*v*curve['sigma_stat']), 2 * W * curve['norm_frac'])
    return W, err


def gauss(breaks, n):
    x, w = leggauss(n)
    edges = np.unique(breaks)
    widths = np.diff(edges)[:, None] / 2
    return ((edges[1:]+edges[:-1])[:, None]/2 + widths*x).ravel(), (widths*w).ravel()


def ring(R, a, z):
    denom = (R+a)**2 + z*z
    return 4*ellipkm1(((R-a)**2 + z*z)/denom)/np.sqrt(denom)


def mcmillan(R, cfg, n):
    """Depth -Phi, integrating the azimuthal Green function at z=0."""
    radii = [0, .1, .3, 1, 2, 4, 8, 12, 20, 30, 50, 80, 160, 320]
    if R < radii[-1]:
        radii.append(R)
    a, wa = gauss(radii, n)
    u, wu = gauss([0, .25, 1, 3, 8, 18, 44], n)
    components = {}
    for key in cfg.sections():
        c = cfg[key]
        scale = c.getfloat('scaleRadius')
        if c.get('type') == 'Disk':
            h = c.getfloat('scaleHeight')
            sz = np.exp(-u) if h > 0 else .5/np.cosh(u/2)**2
            surface = c.getfloat('surfaceDensity') * np.exp(-a/scale-c.getfloat('innerCutoffRadius',0)/a)
            components[key] = G*(wa*a*surface) @ (ring(R, a[:,None], abs(h)*u) @ (wu*sz))
        elif key.endswith('bulge'):
            z, wz = gauss([0,.05,.2,.5,1,3,7,14], n)
            s = np.hypot(a[:,None], z/c.getfloat('axisRatioZ'))
            rho = c.getfloat('densityNorm') * (1+s/scale)**(-c.getfloat('beta')) * np.exp(-(s/c.getfloat('outerCutoffRadius'))**2)
            components[key] = 2*G*(wa*a) @ ((rho*ring(R, a[:,None], z)) @ wz)
        else:
            components[key] = 4*np.pi*G*c.getfloat('densityNorm')*scale**3/R*np.log1p(R/scale)
    return sum(components.values())


def wu_depth(R):
    # Wu et al. 2025 section 5, equations (9)--(12); marginal central c and r200.
    r200, c = 192.29, 13.47
    m200 = 100*(.070)**2 * r200**3/G
    nfw = G*m200*np.log1p(R*c/r200)/(R*(np.log1p(c)-c/(1+c)))
    baryon = G*(1.067e10/np.hypot(R,.3) + 3.944e10/np.hypot(R,5.3+.25) + 3.944e10/np.hypot(R,2.6+.8))
    return nfw+baryon


def main():
    curve = json.loads(CURVE.read_text())['curve']
    floors = json.loads((HERE.parent/'constitutive/results.json').read_text())
    floor = floors['canonical']['convex_floor_escape_cos_km_s']
    cfg = configparser.ConfigParser()
    assert cfg.read(MODEL) and len(cfg.sections()) == 6
    main_work, sigma = work(curve, 8.2, 20.)
    local = np.sqrt(floor**2+2*main_work)
    result = {'canonical_floor_kms':floor,'native_8.2_to_20_work_kms2':main_work,'native_work_linear_sigma_kms2':sigma,
              'required_local_infinity_kms':local, 'required_local_linear_sigma_kms':sigma/local,
              'native_work_at_plus_minus_stretch': [work(curve,8.2,20,1+t*curve['R_stretch_frac'])[0] for t in (-1,1)]}
    wm = work(curve,8.34,20)[0]
    v20cut = np.sqrt(580**2-2*wm)
    result['monari_finite_reference'] = {'work_8.34_to_20':wm,'20kpc_from_published_lower_central_upper': [np.sqrt(v*v-2*wm) for v in [517,580,643]],'required_exterior_tail_at_median': np.sqrt(floor**2-v20cut**2)}
    wu_work = work(curve, 8.122, 20.)[0]
    wu_local_to_20 = np.sqrt(523.74**2-2*wu_work)
    result['wu_finite_local_interpolant'] = {'work_8.122_to_20':wu_work,'20kpc_from_local_lower_central_upper':[np.sqrt(v*v-2*wu_work) for v in [523.74-12.83,523.74,523.74+13.47]],'required_exterior_tail_at_median':np.sqrt(floor**2-wu_local_to_20**2)}
    apertures = [0.95*53,53,0.95*74.55,74.55]
    mvals = {}
    for n in (28,56):
        depth = {r:mcmillan(r,cfg,n) for r in [8.198,8.2,8.202,20.,400.,*apertures]}
        mvals[str(n)] = {'v_esc_8.2':np.sqrt(2*depth[8.2]),'v_c_8.2':np.sqrt(8.2*(depth[8.198]-depth[8.202])/.004),'v_esc_20':np.sqrt(2*depth[20]),'W_8.2_20':depth[8.2]-depth[20],'v_esc_400':np.sqrt(2*depth[400])}
        mvals[str(n)]['v_esc_infty_apertures'] = {f'{r:.4f}':np.sqrt(2*depth[r]) for r in apertures}
    assert abs(mvals['56']['v_esc_20']-mvals['28']['v_esc_20'])<.01
    assert 232 < mvals['56']['v_c_8.2'] < 234
    result['mcmillan2017_midplane_infinite_2_orders'] = mvals
    halo = cfg['Potential halo']
    rs = halo.getfloat('scaleRadius')
    exterior_coeff = 4*np.pi*G*halo.getfloat('densityNorm')*rs**2
    speed20 = mvals['56']['v_esc_20']
    result['mcmillan_hard_halo_truncation_only'] = {'v_esc_infty_20_by_cut_kpc':{str(cut):np.sqrt(speed20**2-2*exterior_coeff/(1+cut/rs)) for cut in (200,400,800)}, 'critical_cut_kpc_at_20':rs*(2*exterior_coeff/(speed20**2-floor**2)-1)}
    rout=2*192.29
    result['wu2025_midplane_model'] = {'v_esc_infty_20':np.sqrt(2*wu_depth(20.)),'v_esc_infty_2r200': np.sqrt(2*wu_depth(rout)), 'v_esc_2r200_from20':np.sqrt(2*(wu_depth(20.)-wu_depth(rout))),'W_8.2_20':wu_depth(8.2)-wu_depth(20.)}
    result['wu2025_midplane_model']['v_esc_infty_apertures'] = {f'{r:.4f}':np.sqrt(2*wu_depth(r)) for r in apertures}
    result['wu17.59_upper_bound_required_exterior_tail_at_20'] = {str(v):np.sqrt(floor**2-v*v) for v in [433.96,445.4]}
    result['wu_outermost_bin_to_larger_apertures'] = {}
    for radius, center, upper in [(42.06,337.59,360.05),(42.27,342.88,391.79)]:
        tails = [np.sqrt(floor**2-v*v) for v in (center, upper)]
        result['wu_outermost_bin_to_larger_apertures'][str(radius)] = {'needed_exterior_tail_central_and_upper_kms': tails, 'spherical_min_total_Msun_at_central_2r200_and_upper_speed':rout*tails[1]**2/(2*G)}
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
