"""A baryon-conserving prescribed infall, coupled gravitationally to the law-on clock."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

from arrival import AI, HERE, KD, L, MATCHED, SHELLS, contrast
from gas import matched


def prepare(res,early):
    ns=matched.native_functions()
    pd=json.loads(matched.PD.read_text())
    shares={f:[np.median([r["share_over_Mb"] for r in pd[f]["share_tables"][k]]) for k in ("z0.0","z1.0")]
            for f in ("canonical","alt")}
    mb=10**10.45
    s=json.loads(KD.read_text())["footings"]["canonical"]["setting"]
    cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
    stock=min(shares["canonical"])*ns["FB"]/(1-ns["FB"])
    xs=(3*stock*mb/(4*pi*cos.rhob0))**(1/3)
    frac=np.linspace(0,1,4*res+1)
    shape=np.linspace(0,1,8*res+1)
    aa=np.linspace(AI,1,res+1)
    radii=[]
    start,finish=(AI,1/5.4) if early else (1/5.4,.25)
    for a in aa:
        def scales(z):
            base,_,_=matched.halo(ns,shares,"canonical",mb,z)
            return np.array([base["rs"],base["rta"]])*1000/ns["h"]
        if .48<a<.52:
            w=(a-.48)/.04
            rs,ta=(1-w)*scales(1/.48-1)+w*scales(1/.52-1)
        else:
            rs,ta=scales(max(0.,min(4.4,1/a-1)))
        y=shape*ta/rs
        f=np.log1p(y)-y/(1+y)
        target=ta*np.interp(frac,f/f[-1],shape)
        v=np.clip((a-start)/(finish-start),0.,1.)
        w=v*v*(3-2*v)
        row=(1-w)*xs*np.cbrt(frac)+w*target
        assert np.all(np.diff(row)>0) and row[-1]<=xs*(1+1e-12)
        radii.append(row)
    radii=np.array(radii)
    # Baryon mass is nonnegative, and total perturbation vanishes outside the source.
    assert abs(1+(stock-1)-stock)<1e-12
    def extra(a,x):
        f=(a-AI)/(1-AI)*res
        j=min(max(0,int(f)),res-1)
        row=radii[j]+(f-j)*(radii[j+1]-radii[j])
        cloud=np.interp(x,row,frac)
        debit=min(max(x/xs,0.)**3,1.)
        return 1+(stock-1)*cloud-stock*debit
    return cos,mb,stock,xs,extra


def run(prev,n,res,early):
    cos,mb,stock,xs,bary=prepare(res,early)
    a0=L.a0_of("canonical")
    qtarget=prev["exact_target_Msun"]/mb
    table=np.asarray(json.loads((SHELLS/"xj1_shells_canonical_M10.45.json").read_text())["series"])[::-1]
    knots=np.maximum(table[:,1],0.)
    zgate=json.loads(MATCHED.read_text())["canonical_M10.45"]["z_slow_below"]
    grid=np.linspace(AI,1.,721)
    radii=np.full((n,len(grid)),np.nan)
    width=1.4/n
    def track(q,num):
        X=(3*q*mb/(4*pi*cos.nbar0))**(1/3)
        d=contrast(q,"point_tail")/3
        initial=[1-d,-AI**2*cos.H_of_a(AI)*d*(1-d)]
        def field(a,u): return L.G*q*mb/(a*a*X*X)*(1-u**3)/u**2
        def rhs(a,y):
            u,p=y
            x=u*X
            h=cos.H_of_a(a)
            f=field(a,u)
            force=-L.G*mb*bary(a,x)/(a*a*x*x)+f*abs(f)/max(.09*a0,a0-abs(f))
            return [p/(a**3*h),force/(X*h)]
        def entry(a,y): return a*X*y[0]-np.interp(1/a-1,knots,table[:,7])
        def guard(a,y): return .82-abs(field(a,y[0]))/a0
        for ev in (entry,guard):
            ev.direction=-1
            ev.terminal=True
        out=solve_ivp(rhs,(AI,1.),initial,method="DOP853",rtol=2e-8,atol=3e-12,max_step=.008,
                      dense_output=True,events=[entry,guard])
        assert out.success
        a=out.t[-1]
        if num is not None:
            keep=grid<=a
            radii[num,keep]=grid[keep]*X*out.sol(grid[keep])[0]
        u,p=out.y[:,-1]
        r=a*X*u
        v=cos.H_of_a(a)*r+X*p/a
        status="reached" if len(out.t_events[0]) else ("guard" if len(out.t_events[1]) else "outside")
        return dict(status=status,z=1/a-1,r_kpc=r,v_km_s=v,y_over_a0=field(a,u)/a0)
    rows=[track((i+.5)*width*qtarget,i) for i in range(n)]
    hit=[r for r in rows if r["status"]=="reached"]
    slow=[r for r in hit if r["z"]<=zgate]
    speed=[r["v_km_s"] for r in hit]
    return dict(ramp="z10_to_4.4" if early else "z4.4_to_3",n=n,baryon_time_intervals=res,
                gas_shells=4*res,stock_over_Mb=stock,initial_comoving_baryon_stock_radius_kpc=xs,
                first_contact_mass_over_target=width*len(hit),slow_first_contact_mass_over_target=width*len(slow),
                first_contacts=len(hit),guards=sum(r["status"]=="guard" for r in rows),
                outside=sum(r["status"]=="outside" for r in rows),
                sampled_adjacent_exterior_inversions=int(np.sum(np.diff(radii,axis=0)<=0)),
                min_sampled_exterior_spacing_kpc=float(np.nanmin(np.diff(radii,axis=0))),
                entry_physical_velocity_km_s=[min(speed),float(np.median(speed)),max(speed)],
                target_rank=track(qtarget,None),z_range_first_contacts=[min(r["z"] for r in hit),max(r["z"] for r in hit)])


if __name__=="__main__":
    prev=next(r for r in json.loads((HERE/"run/result.json").read_text())
              if r["footing"]=="canonical" and r["log10_Mb"]==10.45)
    rows=[run(prev,n,res,early) for early in (True,False) for n,res in ((128,128),(256,256))]
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
