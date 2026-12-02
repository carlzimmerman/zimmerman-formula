"""Continuous DBI-family envelope on the archived galaxy charge targets."""
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from annulus import BASE, C_LIGHT, SOURCE
from enthalpy_window import F1A, KR1, dbi_window

GROWTH = 630.957
ANCHOR = 64.
RECOMB = 1101.**3
QMAX_AT_ANCHOR = 1 + 0.001/(1-ANCHOR/RECOMB)


def endpoints(lower, upper):
    return upper-lower, (ANCHOR**3/2)*(1/lower**2-1/upper**2)


def response(t, lower, upper):
    """Rationalized integral of [1-t+t*(j/64)^2]^(-3/2)."""
    lo = np.hypot(np.sqrt(1-t), np.sqrt(t)*lower/ANCHOR)
    hi = np.hypot(np.sqrt(1-t), np.sqrt(t)*upper/ANCHOR)
    return (upper-lower)*(upper+lower)/(hi*lo*(upper*lo+lower*hi))


def lower_density(cost, lower):
    """Each endpoint gives one minimum inner density; take their lesser."""
    cap = ANCHOR**3/(2*lower**2)
    sat = np.full_like(cost, np.inf)
    below = cost < cap
    sat[below] = lower/np.sqrt(1-cost[below]/cap)
    return np.minimum(sat, lower+cost)


def measure(row, z, omega, clock):
    r3, rm, mb = row["R3_kpc"], row["rM_kpc"], row["M_solar"]
    acc = row["a0_km2_s2_kpc"]
    g = acc*rm**2/mb
    density0 = 3*.1**2*omega/(8*math.pi*g)
    i0 = 3*(100/C_LIGHT)**2 * omega
    factor = C_LIGHT**2*i0*QMAX_AT_ANCHOR**2/(2*GROWTH**2)
    j = (1+z)**3
    l, u = .65*r3, .9*r3
    cap_mass = mb*(math.hypot(.5,l/rm)-.5)
    xmax = cap_mass/(density0*4*math.pi/3*(l**3-(.5*r3)**3))

    def potential(r):
        x = r/rm
        return acc*rm*(np.arcsinh(2*x)-(.5+np.hypot(.5,x))/x)

    work = potential(u)-potential(l)+row["potential_needed_km2_s2"]
    assert work>0 and xmax>j
    flat, steep = endpoints(j, xmax)
    limit = factor*max(flat,steep)
    actual_d0 = dbi_window(i0,clock["mu"],clock["lam"],z,xmax/j)
    assert actual_d0 <= limit*(1+1e-9)
    t = np.linspace(0,1,33)
    actual = response(t,j,xmax)
    chord = (1-t)*flat+t*steep
    assert np.all(actual <= chord*(1+5e-13))
    assert np.allclose(actual[[0,-1]], [flat,steep],rtol=3e-14)

    def shell_geometry(n):
        radii = np.linspace(.05*r3,l,n+1)
        cost = (work + potential(l)-potential(radii))/factor
        return cost, (4*np.pi/3)*np.diff(radii**3)

    def mass_range(mesh, outer_ratio):
        cost, volumes = mesh
        charge = lower_density(cost,outer_ratio*j)
        assert np.all(np.diff(charge)<=0)
        return [density0*np.dot(d,volumes)/cap_mass for d in [charge[1:],charge[:-1]]]

    fine_mesh = shell_geometry(1024)
    coarse, fine = mass_range(shell_geometry(128),1.), mass_range(fine_mesh,1.)
    assert coarse[0]<=fine[0]*(1+1e-13) and fine[1]<=coarse[1]*(1+1e-13)
    max_match = None
    if fine[0] > 1:
        max_match = brentq(lambda f: mass_range(fine_mesh,f)[0]-1,1.e-8,1.,
                           xtol=3e-15)
    return dict(logMb=row["logMb"], work=work, D0=actual_d0, family_ceiling=limit,
                constant_derivative=factor*flat, saturated_derivative=factor*steep,
                mass_lower=fine[0], mass_upper_for_lower_bound=fine[1],
                necessary_outer_fraction_ceiling=max_match,
                coarse_mass_lower=coarse[0], density_limit=xmax)


def main(output):
    groups = json.loads(SOURCE.read_bytes())["static"]
    fit, kr1 = json.loads(F1A.read_bytes()), json.loads(KR1.read_bytes())
    controls = []
    for start, end in [(1.,24000.), (64.,1.e6), (157.464,23000.)]:
        for t in (0.,.001,.5,.98,1.):
            by_quad = quad(lambda x: math.exp(x)*(1-t+t*(math.exp(x)/ANCHOR)**2)**-1.5,
                           math.log(start), math.log(end),epsabs=1e-11,epsrel=2e-13)[0]
            exact = response(t,start,end)
            assert math.isclose(exact,by_quad,rel_tol=2e-13)
            controls.append(float(abs(exact/by_quad-1)))
    result = {}
    for key, group in groups.items():
        foot, zs = key.split("_z")
        rows = [measure(d,float(zs),fit[foot]["best_B2"]["oc"],kr1["footings"][foot]["D0"])
                for d in group["uncapped_cells"]]
        result[key] = rows
        print(key,len(rows),"single-shell",sum(v["work"]>v["family_ceiling"] for v in rows),
              "integrated",sum(v["mass_lower"]>1 for v in rows),
              "unresolved by sum",sum(v["mass_lower"]<=1<v["mass_upper_for_lower_bound"] for v in rows),
              "near logMb 10",min(rows,key=lambda v: abs(v["logMb"]-10)))
    assert sum(map(len,result.values()))==1173
    Path(output).write_text(json.dumps(dict(groups=result,max_control_error=max(controls)),
                                      indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main(sys.argv[1])
