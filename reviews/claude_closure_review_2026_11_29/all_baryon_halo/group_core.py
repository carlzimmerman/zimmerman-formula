"""Regular, finite-stiffness standing interiors for native intermediate groups at z=0.

Run with Python, NumPy and SciPy. Pass the output JSON path as the sole argument.
The physical outer mass is fixed at the literal-law value at the third caustic.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NATIVE = ROOT / 'closure_2026_11_14/FWN1R_blind_split_f_ceiling'
sys.path.insert(0, str(NATIVE))
import fwn1r_lib as native

LENGTH = {'canonical': .0217, 'alt': .0229}  # physical kpc


def gas_shape(y):
    y = np.asarray(y)
    return np.where(y < .005, y**3 * (1/3 - y**2/5 + y**4/7), y - np.arctan(y))


def solve_cell(rec, halo, foot, frozen):
    F, L = rec['F'], rec['L']
    G = 1000 * F['G']
    a0 = F['A0MPC'][foot]/1000
    length = LENGTH[foot]
    convert = 1000 / F['h']
    edge = frozen['R3_comoving_Mpc_h'] * convert
    virial = halo['r200c'] * convert
    star = min(L['mstar'](halo), F['FB']*halo['M200c']) / F['h']
    gas = F['FB']*halo['M200c']/F['h'] - star
    star_r = .015*virial/(1 + math.sqrt(2))
    gas_r = .1*virial
    x_end = edge / length
    assert star > 0 and gas >= 0 and 0 < edge < virial
    star_amplitude = G*star/a0 * (1+star_r/virial)**2
    gas_amplitude = G*gas/a0 / gas_shape(virial/gas_r)

    def baryon_force(x):
        radius = np.asarray(x) * length
        diffuse = np.divide(gas_shape(radius/gas_r), radius**2,
                            out=np.zeros_like(radius, dtype=float), where=radius > 0)
        return star_amplitude/(radius+star_r)**2 + gas_amplitude*diffuse

    def cold_law(x):
        beta = baryon_force(x)
        return 2/(1+np.sqrt(1+4/beta))

    # Newton iterates may cross the constitutive pole. Continue the force
    # by its tangent above a value strictly above the expected solution.
    # Verify afterwards that the final solution never uses this extension.
    upper = (1+max(cold_law(np.geomspace(1e-8,x_end,2000))))/2
    upper_slope = upper*(2-upper)/(1-upper)**2

    # Dimensionless p=KP/a0, d=KL*div(P)/a0, x=r/L. Scale the density
    # by (1+x) so that its decline does not erase relative precision.
    def ode(x, y):
        p, scaled_density = y
        u = np.clip(p,0,upper)
        force = u**2/(1-u) + upper_slope*np.maximum(p-upper,0.)
        density = scaled_density/(1+x)
        return np.vstack((density, density + 2*(1+x)*(force-baryon_force(x))))

    def jac(x, y):
        p = np.clip(y[0],0,upper)
        out = np.zeros((2,2,len(x)))
        out[0,1] = 1/(1+x)
        out[1,1] = 1/(1+x)
        out[1,0] = 2*(1+x)*p*(2-p)/(1-p)**2
        return out

    target = cold_law(x_end)
    def bc(a,b):
        return np.array([a[0], b[0]-target])

    def solve(n,tol):
        x = np.r_[0., np.geomspace(.0005,x_end,n)]
        p = cold_law(x)*x/np.hypot(1,x)
        d = np.gradient(p,x) + 2*np.divide(p,x,out=np.array([p[1]/x[1]]*len(x)),where=x>0)
        solution=solve_bvp(ode,bc,x,np.vstack((p,d*(1+x))),S=np.diag([-2.,0.]),fun_jac=jac,
                           tol=tol,max_nodes=15000)
        assert solution.success, (foot, halo['M'], solution.message)
        return solution

    coarse, fine = solve(160,2e-6), solve(260,2e-8)
    x = np.unique(np.r_[fine.x,np.geomspace(.0001,x_end,8001)])
    p,j = fine.sol(x)
    pc,jc = coarse.sol(x)
    d,dc = j/(1+x),jc/(1+x)
    beta, p0 = baryon_force(x), cold_law(x)
    source = rec['Bar'](halo,foot,x[1:]*length/convert)/F['h']
    source_error = np.max(abs(source*G/(a0*(x[1:]*length)**2)/beta[1:]-1))
    assert source_error < 1e-9
    assert 0 <= min(p) and max(p)<upper and min(d)>0
    blend = (a0/(.5*299792.458))**2 / G
    min_rho = min(d)*a0/(4*math.pi*G*length)
    assert min_rho > blend
    convergence = max(np.max(abs(pc-p)),np.max(abs(dc-d)))
    assert convergence < 5e-5
    # Integral Gauss relation avoids differentiating a collocation solution.
    mass = x**2*p
    widths = np.diff(fine.x)
    points, weights = np.polynomial.legendre.leggauss(4)
    nodes = fine.x[:-1,None] + .5*widths[:,None]*(1+points)
    segment_mass = .5*widths*((nodes**2 * fine.sol(nodes)[1]/(1+nodes))@weights)
    gauss_error = max(abs(np.cumsum(segment_mass)-fine.x[1:]**2*fine.y[0,1:]))/mass[-1]
    assert gauss_error < 2e-7, (halo['M'],gauss_error)
    _,dj = fine.sol(x[1:],1)
    dd = (dj-d[1:])/(1+x[1:])
    force_residual = max(abs(.5*dd + beta[1:] + p[1:] - p[1:]/(1-p[1:])))
    assert force_residual < 5e-6, (halo['M'],force_residual)
    # Difference in the mass-normalized Fourier shell transform bounded using
    # |d j0(kr)/dr|=k|j1(kr)| <= k²r/3 and the equal endpoint cold masses.
    cold_delta = (mass - x*x*p0) * a0*length**2/G
    budget = mass[-1]*a0*length**2/G / frozen['budget_used']
    kr = 8.042477193189871 * F['h']/1000
    bound = kr**2/(3*budget)*np.trapz(x*length*abs(cold_delta),x*length)
    c = virial/(halo['rs']*convert)
    rs = halo['rs']*convert
    ref_share = (1-F['FB'])*halo['M200c']/F['h']
    ref_slope = ref_share*edge/(rs+edge)**2/(np.log1p(c)-c/(1+c))
    outer_density = frozen['outer_multiplier']*ref_slope/(4*math.pi*edge**2)
    inner_density = d[-1]*a0/(4*math.pi*G*length)
    def departure(t):
        b=baryon_force(t)
        return math.log10((b+fine.sol(t)[0])/(b+cold_law(t)))
    departures = np.log10((beta+p)/(beta+p0))
    def last_crossing(delta):
        out = np.flatnonzero(abs(departures)>delta)
        if not len(out):
            return None
        i=out[-1]
        return length*brentq(lambda t: abs(departure(t))-delta,x[i],x[i+1])
    return dict(virial_speed_kms=frozen['velocity_km_s'], halo_mass_Msun_h=halo['M'],
                inner_radius_kpc=edge, virial_radius_kpc=virial, central_gravity_ratio=(beta[0]/(beta[0]+p0[0])),
                departure_0p1_dex_radius_kpc=last_crossing(.1), departure_0p01_dex_radius_kpc=last_crossing(.01),
                signed_dex_at_1kpc=departure(1/length), max_abs_delta_cold_over_budget=max(abs(cold_delta))/budget,
                edge_density_inner_over_outer=inner_density/outer_density,
                fourier_bound_per_cold_budget_at_kmax=float(bound), min_rho_over_blend=min_rho/blend,
                gauss_integral_error=gauss_error, native_baryon_check=source_error, max_force_residual_over_a0=force_residual,
                max_resolution_delta=convergence, solver_nodes=[len(coarse.x),len(fine.x)], min_p=min(p),max_p=max(p))


def main():
    archive=json.loads((HERE.parent/'rule6/kids_redshift_profile.json').read_text())
    rec=native.rec()
    rec['set_z'](0.)
    output={}
    for foot in LENGTH:
        tag=archive['halo_ratios'][foot]['0.0']
        groups=[hb for hb in rec['L']['HB'] if tag['v_inner_cut_km_s']<rec['F']['v_vir'](hb)<=tag['v_outer_cut_km_s']]
        assert len(groups)==len(tag['changed_bins'])
        rows=[]
        for halo,frozen in zip(groups,tag['changed_bins']):
            assert halo['M']==frozen['mass_Msun_h']
            rows.append(solve_cell(rec,halo,foot,frozen))
        output[foot]=rows
    Path(sys.argv[1]).write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
