"""Positive rectangular force and charge sums independent of family.py's primitives."""
import json
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

getcontext().prec = 45
D = Decimal
ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT/'closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json'
FIT = ROOT/'closure_2026_11_07/F1A_primary_cmb_audit/f1a.json'
PI = D('3.141592653589793238462643383279502884197169399')
groups = json.loads(SOURCE.read_text(),parse_float=D)['static']
fit = json.loads(FIT.read_text(),parse_float=D)


def brackets(row, omega, redshift, n):
    R, rm, mb, a0 = (row[k] for k in ('R3_kpc','rM_kpc','M_solar','a0_km2_s2_kpc'))
    j = (1+redshift)**3
    g = a0*rm**2/mb
    rho = 3*D('0.01')*omega/(8*PI*g)
    alpha = 3*100**2*omega/(2*D('630.957')**2)*(1+D('.001')/(1-D(64)/1101**3))**2
    r0, r1, r2 = [f*R for f in map(D,('.05','.65','.90'))]
    cap = mb*((D('.25')+(r1/rm)**2).sqrt()-D('.5'))

    def gravity(r):
        x = r/rm
        return a0*(D('.5')+(D('.25')+x*x).sqrt())/(x*x)

    def density(W):
        cost = W/alpha
        inv_sq = 1/j**2-2*cost/D(64)**3
        constant = j+cost
        return constant if inv_sq<=0 else min(constant,1/inv_sq.sqrt())

    # Both force and required envelope density decrease outward.
    # This brackets both integrations without a gravitational antiderivative.
    wlo = whi = row['potential_needed_km2_s2']
    ml = mh = D(0)
    for low,high,include in [(r1,r2,False),(r0,r1,True)]:
        step = (high-low)/n
        for k in range(n):
            b = high-k*step
            a = b-step
            w_next_lo = wlo + step*gravity(b)
            w_next_hi = whi + step*gravity(a)
            if include:
                volume = (4*PI/3)*(b-a)*(a*a+a*b+b*b)
                ml += volume*density(wlo)
                mh += volume*density(w_next_hi)
            wlo,whi = w_next_lo,w_next_hi
    return rho*ml/cap,rho*mh/cap


def census(row, omega, z, n=8192):
    R,rm,mb,a0=(float(row[k]) for k in ('R3_kpc','rM_kpc','M_solar','a0_km2_s2_kpc'))
    j=(1+z)**3
    rho=3*.01*omega/(8*np.pi*a0*rm**2/mb)
    alpha=3*100**2*omega/(2*630.957**2)*(1+.001/(1-64/1101**3))**2
    cap=mb*(np.hypot(.5,.65*R/rm)-.5)
    wlo=whi=float(row['potential_needed_km2_s2'])
    for low,high,include in [(.65,.9,False),(.05,.65,True)]:
        radii=np.linspace(high*R,low*R,n+1)
        dx=-np.diff(radii)
        x=radii/rm
        gravity=a0*(.5+np.hypot(.5,x))/x**2
        wright=wlo+np.r_[0,np.cumsum(gravity[:-1]*dx)]
        wleft=whi+np.r_[0,np.cumsum(gravity[1:]*dx)]
        wlo,whi=wright[-1],wleft[-1]
        if include:
            def integrate(work):
                cost=work/alpha
                inverse=1/j**2-2*cost/64**3
                steep=np.full_like(work,np.inf)
                np.divide(1,np.sqrt(np.abs(inverse)),out=steep,where=inverse>0)
                return float(np.dot(np.minimum(j+cost,steep),-np.diff(radii**3))*(4*np.pi/3)*rho/cap)
            return integrate(wright[:-1]),integrate(wleft[1:])


if __name__ == '__main__':
    for key in ('canonical_z0','canonical_z3','alt_z4.4'):
        foot,zs=key.split('_z')
        row=min(groups[key]['uncapped_cells'],key=lambda r:abs(r['logMb']-10))
        lo,hi=brackets(row,fit[foot]['best_B2']['oc'],D(zs),8192)
        print(key,'logMb',row['logMb'],'required/cap',round(lo,9),round(hi,9))
    frozen=json.loads((Path(__file__).parent/'family_run/rows.json').read_text())['groups']
    total=0
    for key,data in groups.items():
        foot,zs=key.split('_z')
        omega=float(fit[foot]['best_B2']['oc'])
        limits=[census(row,omega,float(zs)) for row in data['uncapped_cells']]
        assert len(limits)==len(frozen[key])
        assert all((lo>1)==(hi>1)==(r['mass_lower']>1) for (lo,hi),r in zip(limits,frozen[key]))
        count=sum(lo>1 for lo,_ in limits)
        print(key,'independent exclusions',count,'/',len(limits))
        total+=count
    print('Total',total)
