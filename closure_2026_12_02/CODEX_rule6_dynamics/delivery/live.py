"""Gravity-only cold and baryonic exterior shells with conditional interior retention."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

from arrival import AI, HERE, KD, L, MATCHED, SHELLS


def simulate(n,steps,aperture,floor,control=False,foot="canonical"):
    lm=10.45
    mb=10**lm
    s=json.loads(KD.read_text())["footings"][foot]["setting"]
    cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
    a0=L.a0_of(foot)
    matched=json.loads(MATCHED.read_text())[f"{foot}_M10.45"]
    target=matched["z0"]["q"]/matched["z0"]["ratio_compact"]
    zgate=matched["z_slow_below"]
    pd=HERE.parents[2]/"closure_2026_11_09/PD1_phantom_is_dust/pd1.json"
    table=json.loads(pd.read_text())[foot]["share_tables"]
    cold_stock=mb*min(np.median([r["share_over_Mb"] for r in table[k]]) for k in ("z0.0","z1.0"))
    bstock=cold_stock*0.02237/0.1200
    compact=0. if control else mb
    edges=np.linspace(0,1,n+1)**2
    mid=.5*(edges[1:]+edges[:-1])
    weight=np.vstack([(bstock-compact)*np.diff(edges),cold_stock*np.diff(edges)])
    source=np.array([bstock,cold_stock])
    density=np.array([cos.rhob0,cos.nbar0])
    radii=(3*source/(4*pi*density))**(1/3)
    x=radii[:,None]*np.cbrt(mid)
    p=np.zeros_like(x)
    if not control:
        d=np.minimum(11.3*mb/(cold_stock*mid),.3)/3
        x[1]*=1-d
        p[1]=-AI**2*cos.H_of_a(AI)*d*x[1]
    initial_x=x.copy()
    live=np.ones((2,n),dtype=bool)
    captured=np.zeros(2)
    captured_core=np.zeros(2)
    captured_late=np.zeros(2)
    table=np.array(json.loads((SHELLS/f"xj1_shells_{foot}_M10.45.json").read_text())["series"])[::-1]
    k=np.maximum(table[:,1],0.)
    maxedge=next(r["comoving_aperture_upper_kpc"] for r in json.loads((HERE/"run/result.json").read_text())
                 if r["footing"]==foot and r["log10_Mb"]==lm)
    first_inv=[None,None]
    max_flux=0.
    masserr=0.
    core_only_max=0.
    def boundary(a):
        actual=np.interp(1/a-1,k,table[:,7])
        return (maxedge if aperture=="max-comoving" else max(floor,actual)/a),actual
    def absorb(a):
        b,actual=boundary(a)
        for i in (0,1):
            hits=live[i]&(x[i]<=b)
            mass=weight[i,hits].sum()
            captured[i]+=mass
            if 1/a-1<=zgate: captured_late[i]+=mass
            if b*a>actual*(1+1e-11): captured_core[i]+=mass
            live[i,hits]=False
    def force(a):
        nonlocal max_flux,masserr,core_only_max
        b,_=boundary(a)
        rr=[x[i,live[i]] for i in (0,1)]
        r=np.r_[rr[0],rr[1],b]
        excess=[]
        for i in (0,1):
            ww=weight[i,live[i]]
            # For ordered branches the first step skips a redundant stable sort.
            if np.any(np.diff(rr[i])<=0):
                if first_inv[i] is None:
                    first_inv[i]=dict(z=1/a-1,cold_fraction=captured[1]/target,
                                      gas_fraction=captured[0]/(bstock-compact))
                order=np.argsort(rr[i],kind="stable")
                rs,mass=rr[i][order],ww[order]
            else:
                rs,mass=rr[i],ww
            total=captured[i]+mass.sum()
            err=abs(total-weight[i].sum())/source[i]
            masserr=max(masserr,err)
            # Interpolate enclosed mass in volume between element centres. A
            # virtual terminal boundary retains the last half-element. Empty
            # background outside the displaced stock remains exactly homogeneous.
            v=rs**3
            if len(v):
                end=v[-1]+(.5*(v[-1]-v[-2]) if len(v)>1 else .5*(v[-1]-b**3))
                xp=np.r_[b**3,v,end]
                mp=np.r_[captured[i],captured[i]+np.cumsum(mass)-.5*mass,total]
                enc=np.interp(r**3,xp,mp)
            else:
                enc=np.full_like(r,captured[i])
            debit=np.minimum((4*pi/3)*density[i]*r**3,source[i])
            excess.append(enc+(compact if i==0 else 0.)-debit)
        y=L.G*excess[1]/(a*r)**2
        ratio=float(np.max(np.abs(y))/a0)
        max_flux=max(max_flux,ratio)
        core_only_max=max(core_only_max,abs(y[-1])/a0)
        if ratio>.90: return None
        gbar=-L.G*excess[0]/(a*r)**2
        ng=len(rr[0])
        return [gbar[:ng]-y[:ng],(gbar+y*np.abs(y)/(a0-np.abs(y)))[ng:-1]]
    absorb(AI)
    a=AI
    f=force(a)
    stop="z0"
    for j in range(steps):
        if f is None:
            stop="regularity guard"
            break
        b=AI+(1-AI)*(j+1)/steps
        h=b-a
        mid_a=.5*(a+b)
        for i in (0,1):
            mask=live[i]
            p[i,mask]+=.5*h*f[i]/cos.H_of_a(a)
            x[i,mask]+=h*p[i,mask]/(mid_a**3*cos.H_of_a(mid_a))
        absorb(b)
        new=force(b)
        if new is not None:
            for i in (0,1): p[i,live[i]]+=.5*h*new[i]/cos.H_of_a(b)
        f=new
        a=b
    if f is None: stop="regularity guard"
    assert masserr<2e-12
    result=dict(footing=foot,n=n,scale_factor_steps=steps,aperture=aperture,floor_kpc=floor,
                mode="homogeneous control" if control else "gravity only",end_z=1/a-1,
                status=stop,first_exterior_gas_inversion=first_inv[0],first_exterior_cold_inversion=first_inv[1],
                cold_admitted_Msun=float(captured[1]),cold_admitted_over_target=captured[1]/target,
                cold_admitted_after_gate_over_target=captured_late[1]/target,
                cold_admitted_while_boundary_exceeded_native_over_target=captured_core[1]/target,
                diffuse_baryons_admitted_over_initial_gas=captured[0]/(bstock-compact),
                max_abs_flux_over_a0=max_flux,max_aperture_flux_over_a0=core_only_max,
                max_relative_mass_account_error=masserr)
    if control:
        ix=(mid>.02)&(mid<.9)
        result["middle_rank_max_comoving_radius_change"]=float(np.max(abs(x[:,ix]/initial_x[:,ix]-1)))
    return result


if __name__=="__main__":
    cases=[simulate(512,6000,"native",3.,True)]
    for aperture,floor in (("native",1.),("native",3.),("max-comoving",0.)):
        for n,steps in ((512,6000),(1024,12000)):
            cases.append(simulate(n,steps,aperture,floor))
    Path(sys.argv[1]).write_text(json.dumps(cases,indent=2,allow_nan=False)+"\n")
