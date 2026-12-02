"""Prescribe the native diffuse baryon field, and follow the incoming target rank."""
import json
from pathlib import Path
import sys
from math import log1p, pi

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from arrival import AI, HERE, KD, L, MATCHED, SHELLS, contrast

sys.path.insert(0,str(MATCHED.parents[1]))
import matched


def nfw(x):
    return log1p(x)-x/(1+x)


def tracer(prev,foot,geometry_points):
    ns=matched.native_functions()
    pd=json.loads(matched.PD.read_text())
    shares={f:[np.median([r["share_over_Mb"] for r in pd[f]["share_tables"][k]]) for k in ("z0.0","z1.0")]
            for f in ("canonical","alt")}
    lm=prev["log10_Mb"]
    mb=10**lm
    qgoal=prev["exact_target_Msun"]/mb
    s=json.loads(KD.read_text())["footings"][foot]["setting"]
    cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
    a0=L.a0_of(foot)
    table=np.asarray(json.loads((SHELLS/f"xj1_shells_{foot}_M{lm:g}.json").read_text())["series"])[::-1]
    knots=np.maximum(table[:,1],0.)
    def edge(a):
        return float(np.interp(1/a-1,knots,table[:,7]))/a
    geom=[]
    early_split=1/5.4
    end0=.5
    for low,high in ((early_split,end0),(end0,1.)):
        aa=np.linspace(low,high,geometry_points)
        arr=[]
        for a in aa:
            # Two one-sided values at the share jump.
            z=max(0.,1/a-1)
            if a == end0: z=1. if low<end0 else 1.-1e-10
            hb,_,_=matched.halo(ns,shares,foot,mb,z)
            ta=hb["rta"]*1000/ns["h"]
            rs=hb["rs"]*1000/ns["h"]
            arr.append((rs,ta))
        geom.append((aa,np.array(arr)))
    def stock(i): return (ns["FB"]/(1-ns["FB"]))*shares[foot][i]
    assert abs(stock(0)/prev["native_turnaround_baryons_over_Mb"]-1)<1e-12
    def solve(q,highgas,polarized):
        X=(3*q*mb/(4*pi*cos.nbar0))**(1/3)
        d=contrast(q,"point_tail")/3
        state=[1-d,-AI**2*cos.H_of_a(AI)*d*(1-d)]
        cap=prev["comoving_aperture_upper_kpc"]
        def flux(a,u): return L.G*q*mb/(a*a*X*X)*(1-u**3)/u**2
        def guard(a,s): return .82-abs(flux(a,s[0]))/a0
        def hit(a,s): return s[0]*X-(edge(a) if polarized else cap*.5)
        for event in (guard,hit):
            event.terminal=True
            event.direction=-1
        for i,(left,right) in enumerate(((AI,early_split),(early_split,end0),(end0,1.))):
            def rhs(a,s):
                u,p=s
                # Below half the stop radius only numerical trial stages visit.
                # Extend the RHS regularly there while locating the first event.
                x=max(u*X, min(cap*.24,1.))
                if i==0:
                    B=stock(0) if highgas else 1.
                else:
                    aa,arr=geom[i-1]
                    rs=np.interp(a,aa,arr[:,0])
                    ta=np.interp(a,aa,arr[:,1])
                    frac=nfw(min(x,ta)/rs)/nfw(ta/rs)
                    B=1+(stock(1 if i==1 else 0)-1)*frac
                accel=-L.G*mb*B/(a*a*x*x)
                if polarized:
                    y=flux(a,u)
                    # Smoothness is only used up to the guard. The extension
                    # keeps trial steps finite if the guard is crossed.
                    accel+=y*abs(y)/max(a0-abs(y),.09*a0)
                h=cos.H_of_a(a)
                return [p/(a**3*h),accel/(X*h)]
            out=solve_ivp(rhs,(left,right),state,method="DOP853",rtol=1e-8,atol=3e-12,
                          max_step=.008 if polarized else .04,events=[hit,guard] if polarized else [hit])
            assert out.success
            state=out.y[:,-1]
            if out.t_events[0].size:
                t=out.t[-1]
                return dict(status="reached",a=t,z=1/t-1,r_kpc=t*state[0]*X,
                            local_flux_over_a0=flux(t,state[0])/a0,terminal_gap=-cap/2)
            if polarized and out.t_events[1].size:
                return dict(status="regularity guard",a=out.t[-1],terminal_gap=state[0]*X-cap)
        return dict(status="outside",a=1.,r_kpc=state[0]*X,terminal_gap=state[0]*X-cap,
                    local_flux_over_a0=flux(1.,state[0])/a0)
    return solve


def run_track(prev,foot,geometry_points):
    solve=tracer(prev,foot,geometry_points)
    qgoal=prev["exact_target_Msun"]/10**prev["log10_Mb"]
    rows=[]
    for highgas in (False,True):
        rank=brentq(lambda q:solve(q,highgas,False)["terminal_gap"],1.,100.,xtol=1e-8)
        trace=solve(qgoal,highgas,True)
        trace.pop("terminal_gap")
        rows.append(dict(early_gas="all concentrated" if highgas else "only compact",upper_bound_fraction=rank/qgoal,
                         target_rank=trace))
    return rows


def main():
    result=[]
    for prev in json.loads((HERE/"run/result.json").read_text()):
        two=[run_track(prev,prev["footing"],n) for n in (65,257)]
        for low,high in zip(*two):
            high["geometry_refinement_relative_change"]=abs(low["upper_bound_fraction"]/high["upper_bound_fraction"]-1)
            assert high["geometry_refinement_relative_change"]<2e-4
            assert high["target_rank"]["status"]==low["target_rank"]["status"]
            name="r_kpc" if high["target_rank"]["status"]=="outside" else "a"
            high["trajectory_refinement_relative_change"]=abs(low["target_rank"][name]/high["target_rank"][name]-1)
            assert high["trajectory_refinement_relative_change"]<2e-4
        result.append(dict(footing=prev["footing"],log10_Mb=prev["log10_Mb"],rows=two[-1]))
    return result


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
