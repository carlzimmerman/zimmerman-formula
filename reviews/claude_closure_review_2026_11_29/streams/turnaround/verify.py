"""Directly time radial legs on bound, marginal and unbound orbits of one matched halo."""
import json
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'occupancy'))
from check import xj, target, GYR

cells=json.loads((HERE/'results.json').read_bytes())['seven_patch_cells']
c=next(r for r in cells if (r['group'],r['seed'],r['z'],r['footing'])==('10.45',13,.3,'canonical'))
rec=xj.X.rec()
xj.install()
rec['set_z'](.3)
psi,_,_,R,T,_,_=target(rec,c['cold_stock_T']/(1-rec['F']['FB']),.3,'canonical')
def potential(r):
    return -psi(np.asarray(r,float))
rows=[]
for fp in (.02,.4,.9):
    p=fp*R
    for kind,limit in [('bound_at_T',T),('bound_beyond_T',2*T),('parabolic',0.),('unbound',-potential(R))]:
        if kind.startswith('bound'):
            j2=2*(potential(limit)-potential(p))/(1/p**2-1/limit**2)
            energy=potential(p)+j2/(2*p**2)
        else:
            energy=limit
            j2=2*p*p*(energy-potential(p))
        def times(order,l,u):
            x,w=leggauss(order)
            theta=(1+x)*np.pi/4
            r=l+(u-l)*np.sin(theta)**2
            speed2=2*(energy-potential(r))-j2/r**2
            assert np.all(speed2>0)
            return GYR*(u-l)*np.pi/4*np.dot(w,np.sin(2*theta)/np.sqrt(speed2))
        inside,ann=[2*times(64,lo,hi) for lo,hi in ((p,R),(R,T))]
        ratio=ann/inside
        consistency=abs(ratio/(times(40,R,T)/times(40,p,R))-1)
        assert ratio>=c['min_two_leg_annular_over_interior'] and consistency<2e-7
        rows.append(dict(orbit=kind,peri_over_R=fp,annular_over_inside=ratio,order_change_relative=consistency))
print(json.dumps(dict(native_case=['10.45',13,.3,'canonical'],universal_lower_ratio=c['min_two_leg_annular_over_interior'],
    timed_orbits=rows),indent=2,allow_nan=False))
