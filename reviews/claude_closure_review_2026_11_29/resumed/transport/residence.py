"""Residence of one single-rank trajectory per archived halo; no inter-rank weights."""
import math
import json
import sys
from pathlib import Path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from check import G, HERE

INITIAL=HERE/'run_001/result.json'
ENERGY=HERE/'retention_run/result.json'


def stationary_travel(m, end, w, b):
    # Integrate from the physical inner turning point. Factor the difference of
    # the atanh potentials to resolve a small kinetic energy at that endpoint.
    assert end>m>w
    def integrand(t):
        x=m+(end-m)*math.sin(t)**2
        d=x-m
        kin=math.atanh(w*d/(x*m-w*w))/w-(1+b)*d/(x*m)
        return (end-m)*math.sin(2*t)/math.sqrt(2*kin)
    return quad(integrand,0,math.pi/2,epsrel=2e-9,epsabs=2e-10,limit=160)[0]


def case(row, ref, width, verify):
    w=row['wall_over_R'];b=row['initial_baryon_over_Q'];cap=row['baryon_cap_over_Q']
    K=row['initial_kinetic'];m=row['first_pericentre_over_R'];xs=1-width
    R=row['R_kpc']; tunit=math.sqrt(R**3/(G*ref['target_Q_Msun']))*.977792
    def lamb(x):
        if not width or x<=xs:return 1.
        t=(1-x)/width
        return t*t*(3-2*t)
    def inward(x):
        kin=K+(1+b)*(1/x-1)-quad(lambda u:lamb(u)/(u*u-w*w),x,1,epsabs=1e-13)[0]
        return 1/math.sqrt(2*kin)
    partial=quad(inward,xs,1,epsabs=1e-12)[0] if width else 0.
    t_in=partial+stationary_travel(m,xs,w,b)
    out={}
    for kind,after in [('no_assembly',b),('pericentre_assembly',cap)]:
        h=lambda x:math.atanh(w/x)/w
        V=lambda x:h(x)-(1+after)/x
        energy=V(m)
        assert 1/(m*m-w*w)-(1+after)/(m*m)>0
        t_out=stationary_travel(m,1,w,after)
        residence=tunit*(t_in+t_out)
        assert energy>V(1.)
        if energy<0:
            req=w*math.sqrt((1+after)/after)
            inv=brentq(lambda u:math.atanh(w*u)/w-(1+after)*u-energy,0.,1/req,xtol=1e-15)
            apo=1/inv
            half=stationary_travel(m,apo,w,after)
            fraction=t_out/half
            period=2*half*tunit
            assert 0<fraction<1 and apo>1
        else:
            apo=None; period=None; fraction=0.
        err=None
        if verify:
            def acc(x,bb,ll):return ll/(x*x-w*w)-(1+bb)/x**2
            def peri(t,y):return y[1]
            peri.direction=1;peri.terminal=True
            # Finite width is radius-triggered on first descent; outgoing stage is fully on.
            first=solve_ivp(lambda t,y:(y[1],acc(y[0],b,lamb(y[0]))),(0,4*t_in),
                            [1.,-math.sqrt(2*K)],events=peri,rtol=1e-10,atol=1e-12,method="DOP853",max_step=.025)
            def return_R(t,y):return y[0]-1
            return_R.terminal=True;return_R.direction=1
            second=solve_ivp(lambda t,y:(y[1],acc(y[0],after,1.)),(0,4*t_out),
                             first.y_events[0][0],events=return_R,rtol=1e-10,atol=1e-12,method="DOP853",max_step=.025)
            independent=tunit*(first.t_events[0][0]+second.t_events[0][0])
            err=abs(independent/residence-1)
            assert err<2e-7
        out[kind]=dict(first_excursion_Gyr=residence,first_pass_inverse_Gyr=1/residence,
                       radial_period_Gyr=period,apocentre_over_R=apo,long_time_fraction_inside_R3=fraction,
                       independent_relative_residence_error=err)
    return dict(log10_compact_Msun=row['log10_compact_Msun'],trajectories=out)


def main():
    initial=json.loads(INITIAL.read_text())['footings'];ledger=json.loads(ENERGY.read_text())['results']
    results={}
    for foot,data in ledger.items():
        results[foot]={}
        for ramp,group in data.items():
            rows=[case(row,ref,float(ramp),i%32==0 or i==len(group['rows'])-1)
                  for i,(row,ref) in enumerate(zip(group['rows'],initial[foot]['cells']))]
            assert len(rows)==len(group['rows'])==len(initial[foot]['cells'])
            summary={}
            for kind in ('no_assembly','pericentre_assembly'):
                vals=[v['trajectories'][kind] for v in rows]
                bound=[v for v in vals if v['radial_period_Gyr'] is not None]
                spread=lambda records,key:[fn(v[key] for v in records) for fn in (min,max)] if records else None
                summary[kind]=dict(N=len(vals),bound=len(bound),residence_Gyr=spread(vals,'first_excursion_Gyr'),
                   inverse_residence_per_Gyr=spread(vals,'first_pass_inverse_Gyr'),bound_occupation=spread(bound,'long_time_fraction_inside_R3'),
                   bound_period_Gyr=spread(bound,'radial_period_Gyr'),max_independent_error=max(v['independent_relative_residence_error'] or 0. for v in vals))
            results[foot][ramp]=dict(summary=summary,rows=rows)
    return results

if __name__=='__main__':
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n')
