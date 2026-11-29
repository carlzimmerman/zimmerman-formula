"""Minimum diffuse baryons moved across R3 in the TFD1 algebraic control.

From the repository root run python3 -B reviews/claude_closure_review_2026_11_29/rule6/diffuse_budget.py
"""
import hashlib
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TFD = ROOT / 'closure_2026_11_29/TFD1_third_caustic_dynamics'
XJ = ROOT / 'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface'
sys.path.insert(0, str(XJ))
import xj1_lib2 as xj


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def algebraic_cold(baryons, gravity_mass):
    # Positive root of C(C+B)=B*A, rationalized to avoid subtraction.
    return 2*gravity_mass / (np.sqrt(1+4*gravity_mass/baryons)+1)


def compact_potential_work(rec, halo, foot, z, radius, compact, removal):
    """Sharp infimum from moving the cheapest diffuse shell in a point potential."""
    f = rec['F']
    kpc_per_native = 1000 / (f['h']*(1+z))
    edge_kpc = radius*kpc_per_native
    rs_kpc = halo['rs']*kpc_per_native
    g_compact = (1000*f['G'])*compact  # kpc (km/s)^2

    def diffuse(r_kpc):
        return rec['Bar'](halo,foot,r_kpc/kpc_per_native)/f['h']-compact
    target = diffuse(edge_kpc)-removal
    r_low = brentq(lambda r: diffuse(r)-target, 0, edge_kpc, xtol=1e-14)
    assert 0 < r_low < edge_kpc
    # Integrate by parts directly using the native enclosed baryon profile.
    integral, _ = quad(lambda r: (diffuse(r)-diffuse(r_low))/r**2, r_low, edge_kpc,
                       epsabs=0,epsrel=2e-12)
    native_work = g_compact * integral
    # Independently use the analytic NFW distribution, invert in units of rs
    # and evaluate the antiderivative of (1/r - 1/R) dD.
    def m(x):
        return math.log1p(x)-x/(1+x)
    xt = halo['rta']/halo['rs']
    xr = edge_kpc/rs_kpc
    norm = (f['FB']*halo['Mta']/f['h']-compact)/m(xt)
    xlow = brentq(lambda x: norm*(m(xr)-m(x))-removal, 0, xr, xtol=1e-14)
    analytical_work = g_compact*norm/rs_kpc * (
        (xr-xlow)/((1+xlow)*(1+xr)) - (m(xr)-m(xlow))/xr)
    relative_error = abs(analytical_work/native_work-1.)
    assert abs(xlow*rs_kpc/r_low-1.) < 2e-12 and relative_error < 2e-10
    assert 0 < native_work < g_compact*removal*(1/r_low-1/edge_kpc)
    return dict(source_inner_radius_over_R3=r_low/edge_kpc,
                compact_work_erg=native_work*1.98847e43,
                compact_specific_work_km2_s2=native_work/removal,
                compact_work_integration_relative_error=relative_error)


def measure(rec, halo, foot, z, radius):
    f = rec['F']
    h = f['h']
    compact = rec['Mb_fold'](halo, foot) / h
    supply = (1-f['FB']) * halo['Mta'] / h
    total_baryons = f['FB'] * halo['Mta'] / h
    outer = halo['rta']
    def enclosed(r):
        return rec['Bar'](halo, foot, r)/h
    def gravity_mass(r):
        # Native radius in comoving Mpc/h. Return A in physical solar masses.
        return f['a0c'](foot) * r**2 / (f['G']*h**2)
    b, a = enclosed(radius), gravity_mass(radius)
    assert np.isclose(enclosed(outer), total_baryons, rtol=5e-13)
    diffuse = b-compact
    assert 0 < diffuse <= total_baryons - compact
    native_full = f['phantom'](b*h, radius, f['a0c'](foot)) / h
    np.testing.assert_allclose(native_full, algebraic_cold(b,a), rtol=2e-13)
    cap = supply**2/(a-supply) if a > supply else None
    removal = max(0.,b-cap) if cap is not None else 0.
    compact_cold = algebraic_cold(compact,a)
    assert (removal>0) == (native_full>supply)
    fits = removal <= diffuse
    assert fits == (compact_cold <= supply)
    physical_radius = radius * 1000 / (h*(1+z))
    row = dict(log10_compact_Msun=math.log10(compact), R3_kpc=physical_radius,
               Rta_kpc=outer*1000/(h*(1+z)), compact_Msun=compact,
               total_baryons_at_Rta_Msun=total_baryons, native_diffuse_at_R3_Msun=diffuse,
               available_cold_Msun=supply, compact_cold_over_supply=compact_cold/supply,
               all_baryon_cold_over_supply=native_full/supply,
               max_enclosed_baryons_Msun=cap, minimum_move_Msun=removal if fits else None,
               can_hold_compact=bool(fits))
    if not fits:
        return row
    fraction = removal/diffuse
    def native_residual(x):
        revised = compact+(1-x)*diffuse
        return f['phantom'](revised*h, radius, f['a0c'](foot))/(h*supply)-1.
    independent_fraction = brentq(native_residual,0.,1.,xtol=2e-14) if removal>0 else 0.
    assert abs(fraction-independent_fraction) < 5e-13
    # Construct a conserved cumulative profile, including all mass displaced,
    # with the removed material uniform in volume in R3<r<=Rta.
    inside = np.linspace(0,radius,129)
    outside = np.linspace(radius,outer,129)[1:]
    revised_b = compact + (1-fraction)*(enclosed(inside)-compact)
    replace = ((outside**3-radius**3)/(outer**3-radius**3))
    outer_b = enclosed(outside) - removal*(1-replace)
    assert np.all(np.diff(np.r_[revised_b,outer_b]) >= -1e-12*total_baryons)
    assert abs(outer_b[-1]/total_baryons-1.) < 2e-12
    inner_c = algebraic_cold(revised_b,gravity_mass(inside))/supply
    assert inner_c.max() <= 1 + 2e-13
    if removal > 0:
        assert abs(inner_c[-1]-1) < 2e-13
        row.update(compact_potential_work(rec,halo,foot,z,radius,compact,removal))
    row.update(share_enclosed_diffuse=fraction, share_all_enclosed=removal/b,
               share_turnaround_baryons=removal/total_baryons,
               fraction_error_vs_native_inversion=abs(fraction-independent_fraction),
               example_max_inner_cold_over_supply=float(inner_c.max()))
    return row


def summary(rows):
    positive = [r for r in rows if r['minimum_move_Msun'] is not None and r['minimum_move_Msun']>0]
    qs = {}
    for field in ('minimum_move_Msun','share_enclosed_diffuse','share_all_enclosed',
                  'share_turnaround_baryons','log10_compact_Msun','R3_kpc',
                  'compact_work_erg','compact_specific_work_km2_s2','source_inner_radius_over_R3'):
        if positive:
            qs[field] = dict(zip(('min','median','max'), np.quantile([r[field] for r in positive],[0,.5,1.])))
    return dict(eligible=len(rows), over_budget=sum(bool(r['all_baryon_cold_over_supply']>1) for r in rows),
                compact_over_budget=sum(not r['can_hold_compact'] for r in rows),
                compact_max_over_supply=max(r['compact_cold_over_supply'] for r in rows),
                affected_only=qs)


def run():
    mf = TFD/'orbit_run/manifest.json'
    ctrl = TFD/'orbit_run/results.json'
    recorded = json.loads(mf.read_text())
    hashes = {row['path']: row['sha256'] for row in recorded['input_artifacts']}
    for p in (mf,ctrl,Path(__file__)):
        hashes[str(p.relative_to(ROOT))] = digest(p)
    assert all(digest(ROOT/k)==v for k,v in hashes.items())
    rec = xj.X.rec()
    xj.install()
    groups = []
    for old in json.loads(ctrl.read_text()):
        z,foot = old['z'],old['footing']
        rec['set_z'](z)
        f=rec['F']
        speed_cut = xj.X.vstar(foot,z)
        eligible, outside_domain = [], []
        slow_galaxy_count, no_inner_radius = 0, 0
        for halo in rec['L']['HB']:
            if f['v_vir'](halo) > speed_cut or rec['regime'](halo,foot) != 'galaxy':
                continue
            slow_galaxy_count += 1
            radius = xj.rsurf_com(halo,foot,z,xj.COL_K[3])
            if not 0 < radius < halo['rta']:
                no_inner_radius += 1
                continue
            row = measure(rec,halo,foot,z,radius)
            compact = rec['Mb_fold'](halo,foot)
            cold_at_ta = f['phantom'](compact,halo['rta'],f['a0c'](foot))/f['h']
            is_original = row['compact_cold_over_supply']<1 and row['available_cold_Msun']<=cold_at_ta
            (eligible if is_original else outside_domain).append(row)
        stats = summary(eligible)
        assert stats['eligible']==old['raw_galaxies']
        assert stats['over_budget']==old['all_baryon_control']['negative_exterior_weights']
        max_c = max(r['all_baryon_cold_over_supply'] for r in eligible)
        assert abs(max_c-old['all_baryon_control']['maximum_share_used'])<2e-12
        groups.append(dict(z=z,footing=foot,summary=stats,rows=eligible,
                           slow_galaxies_before_original_compact_cap_cut=slow_galaxy_count,
                           no_strict_interior_radius=no_inner_radius,
                           additional_interior_galaxies_outside_original_cut=outside_domain))
    assert all(digest(ROOT/k)==v for k,v in hashes.items())
    return dict(assertion_tested='Minimum mass formerly inside R3 transferred to R3<r<=Rta in the fully polarized, algebraic spherical mass-budget control at fixed compact baryons, R3, Rta, total baryons and cold supply.',
                coverage='All raw uncapped galaxies selected by the archived TFD1 orbit calculation at its four epochs. Counts are halo-grid cells, unweighted. Other slow galaxy cells with a strict interior R3 are reported separately.',
                controls='Positive-root inversion tested against scalar native phantom-law root solve. Example revised cumulative sampled at 129 inner and 128 outer radii per cell; continuity and algebraic monotonicity give the continuum budget argument. For the separate least-cost redistribution, a native cumulative integration by parts is checked against an independent NFW antiderivative and independent shell-radius inversion.',
                energy_scope='Change in Newtonian interaction potential energy with the fixed compact point mass only, moving the minimum diffuse mass from the outermost available shell inside R3 to R3 from above, holding all other baryons still. Here 1 solar mass = 1.98847e33 g. Cells requiring zero transfer have zero compact energy change.',
                TFD1_archive_revision=recorded['repository']['commit'], sha256_verified_before_and_after=hashes,
                versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),groups=groups)


if __name__=='__main__':
    results=run()
    (HERE/'diffuse_budget.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for group in results['groups']:
        print(group['z'],group['footing'],json.dumps(group['summary']), 'extra',len(group['additional_interior_galaxies_outside_original_cut']))
