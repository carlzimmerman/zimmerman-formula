"""Construct a positive, monoenergetic boundary influx with distributed pericentres."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"occupancy"))
from check import GYR, target, xj


def model(rec, mass, z, foot, resolution, quadrature):
    psi, cold, _, R, _, S, accel=target(rec,mass,z,foot)
    f=rec['F']
    mb=S/f['Xsh'](foot)
    rm=np.sqrt(f['G']*1000*mb/(f['A0MPC'][foot]/1000))
    # Positive enclosed mass everywhere gives psi>=r*g. The native effective
    # enclosed mass increases, so r^3*g reaches its interior maximum at R.
    sufficient_energy=2*R**3*(-accel(R))/rm**2
    r=R*np.linspace(0.,1.,resolution)**2
    ps=psi(np.maximum(r,R*1e-16))
    rg=np.r_[0.,[-a*accel(a) for a in r[1:]]]
    assert np.all(ps>=rg) and np.all(np.diff(r*r*rg)>=0)
    qnodes, qw=leggauss(quadrature)
    znode, zw=(qnodes+1)/2,qw/2
    theta, tw=znode*np.pi/2,zw*np.pi/2
    out=[]
    for name,energy in [('parabolic',0.),('quarter_binding',ps[-1]/4),('edge_binding',ps[-1]),
                        ('four_edge_bindings',4*ps[-1]),('sufficient',sufficient_energy)]:
        v2=2*(energy+ps)
        umax=R**2*v2[-1]
        t=r*np.sqrt(v2/umax)
        assert np.all(np.diff(t)>0) and abs(t[-1]-1)<1e-14
        # t=sqrt(u/u_edge) is regular at the origin. The finite interpolants
        # are checked by refining both this mesh and the Abel quadrature.
        shape=mb/(rm**2*np.sqrt(1+4*(r/rm)**2))
        p=4*(r/rm)**2/(1+4*(r/rm)**2)
        kernel=shape*(1-p/(1-rg/v2))  # F+2u dF/du
        fk=PchipInterpolator(t,kernel)
        ft=PchipInterpolator(t,shape)
        # H=pi*sqrt(q)*dJ/dq, q=j², the bounded part of the incoming measure.
        hvals=fk(t[:,None]*np.sin(theta)).dot(np.sin(theta)*tw)
        if name=='sufficient':
            assert min(kernel)>0 and min(hvals)>0
        # Reconstruct the differential shell mass with an independent forward transform.
        h=PchipInterpolator(t,hvals)
        at=np.r_[np.geomspace(1e-6,.1,19),np.linspace(.11,1,65)]
        reconstructed=(2/np.pi)*h(at[:,None]*np.sin(theta)).dot(tw)
        residual=np.max(abs(reconstructed/ft(at)-1))
        current=2*np.sqrt(umax)/np.pi*float(ft(np.sin(theta)).dot(np.sin(theta)*tw))
        independent=2*np.sqrt(umax)/np.pi*float(h(znode).dot(zw))
        assert residual<2e-5 and abs(current/independent-1)<2e-5, (residual,current/independent-1)
        converted=current/(GYR*1e9)
        out.append(dict(energy_choice=name,energy_kms2=energy,edge_speed_kms=np.sqrt(v2[-1]),
                        v_infinity_kms=np.sqrt(2*energy),minimum_regularized_weight_over_central=min(hvals)/hvals[0],
                        reconstructed_max_relative=residual,current_closure_relative=abs(current/independent-1),
                        inward_Msun_per_year=converted,current_over_turnaround_stock_per_Gyr=converted*1e9/S,
                        mean_residence_Gyr=cold(R)/(1e9*converted),
                        distinct_mass_inside_or_admitted_over_8Gyr_in_turnaround_stocks=(cold(R)+8e9*converted)/S))
    hmin=2*ps[-1]-rg[-1]
    assert hmin>0
    # Half the second time derivative of r² at any energy E>=0 is at least hmin.
    dwell_cap=2*R/np.sqrt(hmin)*GYR
    return out, dwell_cap, float(cold(R))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('out',type=Path)
    parser.add_argument('--mesh',type=int,default=1025)
    parser.add_argument('--quadrature',type=int,default=64)
    args=parser.parse_args()
    prior=json.loads((HERE.parent/'occupancy/result.json').read_bytes())
    rec=xj.X.rec()
    xj.install()
    rows=[]
    for cell in prior['cells']:
        z,foot=cell['z'],cell['footing']
        rec['set_z'](z)
        f=rec['F']
        mta=cell['cold_inside_turnaround_msun']/(1-f['FB'])
        results,dwell_cap,cmass=model(rec,mta,z,foot,args.mesh,args.quadrature)
        edge=cell['apertures'][-1]
        assert np.isclose(cmass,edge['target_msun'],rtol=1e-10)
        min_rate=cmass/(dwell_cap*1e9)
        rows.append(dict(unbound_dwell_upper_Gyr=dwell_cap,unbound_only_steady_min_inward_Msun_per_year=min_rate,
                         additional_steady_min_rate_after_archived_bound_mean=min_rate*(1-edge['mixed']['total']),
                         additional_distinct_unbound_mass_min_for_8Gyr=(1-edge['Gyr']['8']['upper']['total'])*min_rate*8e9,
                         group=cell['group'],seed=cell['seed'],z=z,footing=foot,
                         patch_cold_stock_in_turnaround_units=1+cell['cold_outside_turnaround_msun']/cell['cold_inside_turnaround_msun'],
                         results=results))
    args.out.write_text(json.dumps(dict(mesh=args.mesh,quadrature=args.quadrature,cells=rows),indent=1,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
