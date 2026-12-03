"""Baryon-only finite-mu spherical compression up to the first material-volume guard."""
import json
from math import asin, asinh, pi, sin, sinh, sqrt
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.linalg import solveh_banded
from scipy.optimize import brentq

import evolve as ev


def dust_control(cos,eps):
    ai=ev.AI
    L=cos.OL*cos.H0**2
    A=(4*pi/3)*ev.L.G*(cos.rhob0*(1+eps)+cos.nbar0)
    twice_energy=(cos.H_of_a(ai)*ai)**2-2*A/ai-L*ai*ai
    ta=brentq(lambda s:L*s*s+twice_energy+2*A/s,ai,(A/L)**(1/3))
    def integrand(theta):
        if theta==0:return 0.
        s=ta*sin(theta)**2
        return 2*sqrt(ta)*sin(theta)/sqrt(2*A/(s*ta)-L*(s+ta))
    travel=quad(integrand,asin(sqrt(ai/ta)),pi/2,epsabs=1e-13)[0]+quad(integrand,0.,pi/2,epsabs=1e-13)[0]
    start=2/(3*sqrt(L))*asinh(sqrt(cos.OL/cos.Om)*ai**1.5)
    ac=(sinh(1.5*sqrt(L)*(start+travel))*sqrt(cos.Om/cos.OL))**(2/3)
    def rhs(a,s):
        h=a*cos.H_of_a(a)
        return [s[1]/h,(L*s[0]-A/s[0]**2)/h]
    gs=[]
    for J in (.01,.001,.0001):
        def stop(a,s):return s[0]/a-J**(1/3)
        stop.terminal=True
        stop.direction=-1
        answer=solve_ivp(rhs,(ai,1.),[ai,cos.H_of_a(ai)*ai],events=stop,method="DOP853",rtol=1e-12,atol=1e-14)
        assert answer.success and answer.t_events[0].size
        gs.append(dict(J=J,z=1/answer.t[-1]-1))
    return dict(dust_exact_central_focus_z=1/ac-1,dust_central_guard_redshifts=gs)


def scaled_check(field,a,x,density):
    r=a*x
    volume=(4*pi/3)*np.diff(r**3)
    dr=.5*(r[2:]-r[:-2])
    g=ev.L.G/r[1:-1]**2
    nu=field.mu**2
    inv=1/(nu*volume)
    d0=dr*g/ev.L.K
    mat=np.zeros((2,len(g)))
    mat[0]=d0+inv[:-1]+inv[1:]
    mat[1,:-1]=-inv[1:-1]
    # The unknown in this control is mu² q, so the high-mu coefficients and
    # solution stay finite. It independently linearizes U and drops the
    # high-order blend in the regime monitored by the full nonlinear solver.
    rhs=-np.diff(density)
    s=solveh_banded(mat,rhs,lower=True)
    ref=max(np.max(np.abs(s)),1e-100)
    rowsums=np.r_[inv[1:-1],0.]+np.r_[0.,inv[1:-1]]
    # For precisely the same moving observable used below, compare the
    # reconstructed flux there directly as well as the whole-profile maximum.
    nbg=(4*pi/3)*field.cos.nbar0*x**3
    diff=field.M-2*nbg
    above=np.flatnonzero(diff[1:]>=0)+1
    local=0.
    if len(above) and above[-1]>=8:
        j=above[-1]
        alpha=diff[j]/(diff[j]-diff[j+1])
        ss=np.r_[0.,s,0.]
        sq=(1-alpha)*ss[j]+alpha*ss[j+1]
        fq=(1-alpha)*field.q[j]+alpha*field.q[j+1]
        local=abs(nu*fq/sq-1)
    return (np.max(abs(field.q[1:-1]*nu-s))/ref,
            np.max(abs(s-rhs/d0))/ref,
            float(np.max((mat[0]+rowsums)/mat[0])/np.min((mat[0]-rowsums)/mat[0])),local)


def run(mu,n,nt):
    radius=200.
    eps=4.
    with patch.object(ev,"R",radius):
        field=ev.Flow(mu,n)
    X=field.X
    m=field.cos
    B0=4*pi/3*m.rhob0*X**3
    bpert=4*pi*m.rhob0*eps*X**2*field.j1/field.k
    assert np.min(np.diff(bpert+B0)/np.diff(B0))>0
    b,c=X.copy(),X.copy()
    pb,pc=np.zeros_like(X),np.zeros_like(X)
    Xvol=np.diff(X**3)
    high=mu>1e6
    checks=np.zeros(4)
    def force(a,b,c):
        internal,Pi,delta=field.field(a,c)
        db=np.r_[0.,bpert[1:]+B0[1:]*(1-(b[1:]/X[1:])**3)]
        dc=np.r_[0.,field.M[1:]*(1-(c[1:]/X[1:])**3)]
        ab=-ev.L.G*(db[1:-1]+np.interp(b[1:-1]**3,c**3,dc))/(a*b[1:-1])**2
        ac=internal-ev.L.G*np.interp(c[1:-1]**3,b**3,db)/(a*c[1:-1])**2
        if high and np.max(delta)>1e-9:
            checks[:]=np.maximum(checks,scaled_check(field,a,c,delta))
        return ab,ac,dc
    def threshold(dc,c,a):
        bg=(4*pi/3)*m.nbar0*c**3
        d=dc-bg
        good=np.flatnonzero(d[1:]>=0)+1
        if not len(good) or good[-1]<8:return None
        j=good[-1]
        f=d[j]/(d[j]-d[j+1])
        x3=c[j]**3+f*(c[j+1]**3-c[j]**3)
        pol=field.q[j]+f*(field.q[j+1]-field.q[j])
        mass=(4*pi/3)*m.nbar0*x3
        return dict(z=1/a-1,r_physical_kpc=a*x3**(1/3),excess_cold_Msun=mass,
                    polarization_Msun=pol,polar_fraction=pol/mass,index=int(j))
    def jac(b,c):return (np.diff(b**3)/Xvol,np.diff(c**3)/Xvol)
    def minj(b,c):
        jb,jc=jac(b,c)
        return min(np.min(jb),np.min(jc))
    a=ev.AI
    ab,ac,dc=force(a,b,c)
    guards=[.01,.001,.0001]
    saved=[]
    peak=None
    first=None
    latest=None
    minfrac=None
    steps=0
    H=m.H_of_a
    while a<1 and guards:
        h=(1-ev.AI)/nt
        drift=1/(a**3*H(a))
        for x,p in ((b,pb),(c,pc)):
            dv=np.diff(p)*drift
            neg=dv<0
            if np.any(neg):
                h=min(h,.035*np.min(np.diff(x)[neg]/(-dv[neg])))
        h=min(h,1-a)
        def advance(d):
            bhalf=pb.copy()
            chalf=pc.copy()
            bhalf[1:-1]+=.5*d*ab/H(a)
            chalf[1:-1]+=.5*d*ac/H(a)
            mid=a+.5*d
            integral=d/(mid**3*H(mid))
            return b+integral*bhalf,c+integral*chalf,bhalf,chalf
        bn,cn,bh,ch=advance(h)
        landed=minj(bn,cn)<=guards[0]
        if landed:
            h=brentq(lambda d:minj(*advance(d)[:2])-guards[0],0,h,xtol=1e-15)
            bn,cn,bh,ch=advance(h)
        b,c=bn,cn
        a+=h
        ab,ac,dc=force(a,b,c)
        pb,pc=bh,ch
        pb[1:-1]+=.5*h*ab/H(a)
        pc[1:-1]+=.5*h*ac/H(a)
        steps+=1
        row=threshold(dc,c,a)
        if row:
            latest=row
            if first is None:first=row
            if peak is None or row["polar_fraction"]>peak["polar_fraction"]:peak=row
            if minfrac is None or row["polar_fraction"]<minfrac:minfrac=row["polar_fraction"]
        if landed:
            jb,jc=jac(b,c)
            saved.append(dict(guard=guards.pop(0),z=1/a-1,min_J_baryon=float(jb.min()),min_J_cold=float(jc.min()),
                              baryon_interval=int(np.argmin(jb)),cold_interval=int(np.argmin(jc)),nonlinear=row))
        if steps>15000:raise ArithmeticError("time step failed to advance")
    out=dict(mu_Mpc=mu,cells=n,nominal_steps=nt,accepted_steps=steps,status="final volume guard" if not guards else "today",
             end_z=1/a-1,guards=saved,nonlinear_first_resolved=first,nonlinear_last=latest,
             nonlinear_peak_polar_fraction=peak,minimum_resolved_polar_fraction=minfrac,
             max_abs_flux_over_a0=field.max_y,max_constraint_residual=field.max_constraint,
             max_abs_h_over_c2=field.max_weakness,peak_Pi_over_blend=field.max_active,minimum_dust_over_mean=field.min_local_dust)
    if high:
        out.update(high_mu_max_scaled_linear_disagreement=checks[0],high_mu_local_gradient_disagreement=checks[1],
                   high_mu_jacobi_scaled_condition_bound=checks[2],
                   high_mu_nonlinear_radius_max_relative_flux_disagreement=checks[3],**dust_control(m,eps))
    return out


if __name__=="__main__":
    rows=[]
    for mu in (3.71,ev.KD["footings"]["canonical"]["mu_star"]):
        for n,nt in ((96,384),(192,768),(192,1536),(384,1536)):
            rows.append(run(mu,n,nt))
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
