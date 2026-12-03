"""The ordinary density alone seeds a live, regular two-species and mixed-clock IVP."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp

import evolve as ev


def run(mu,radius,eps,n,steps):
    with patch.object(ev,"R",radius):
        field=ev.Flow(mu,n)
    X=field.X
    m=field.cos
    B0=4*np.pi/3*m.rhob0*X**3
    perturb=4*np.pi*m.rhob0*eps*X**2*field.j1/field.k
    bary_mass=B0+perturb
    cold_mass=field.M
    xb,xc=X.copy(),X.copy()
    pb,pc=np.zeros_like(X),np.zeros_like(X)
    latest={}
    def acceleration(a):
        cold_internal,Pi,delta=field.field(a,xc)
        dB=perturb+B0*(1-(xb/np.where(X==0,1.,X))**3)
        dC=cold_mass*(1-(xc/np.where(X==0,1.,X))**3)
        bc=np.interp(xc**3,xb**3,dB)
        cb=np.interp(xb**3,xc**3,dC)
        ab=-ev.L.G*(dB[1:-1]+cb[1:-1])/(a*xb[1:-1])**2
        ac=cold_internal-ev.L.G*bc[1:-1]/(a*xc[1:-1])**2
        latest.update(Pi=Pi,delta=delta,excess=dC,bforce=float(np.max(abs(ab))))
        return ab,ac
    epochs=np.array([10.,5.,2.,1.,.5,0.])
    aa=np.unique(np.r_[np.linspace(ev.AI,1.,steps+1),1/(1+epochs)])
    ab,ac=acceleration(aa[0])
    H=m.H_of_a
    min_gap=1.
    j=n//2
    history=[]
    norm=np.sum(field.j1**2*X**2)
    for i,a in enumerate(aa):
        if np.min(abs(epochs-(1/a-1)))<1e-9:
            Bmode=eps-field.k*np.sum((xb-X)*field.j1*X**2)/norm
            Cmode=-field.k*np.sum((xc-X)*field.j1*X**2)/norm
            de=latest["excess"][j]
            history.append(dict(z=max(0.,1/a-1),cold_mode=Cmode,baryon_mode=Bmode,
                                mid_rank_total_cold_excess_Msun=de,mid_rank_polarization_Msun=field.q[j],
                                mid_rank_polar_fraction=field.q[j]/de if de else None,
                                cold_center_contrast=latest["delta"][0]/(m.nbar0/a**3),
                                baryon_center_contrast=(bary_mass[1]/B0[1])*(X[1]/xb[1])**3-1))
        if i==len(aa)-1: break
        b=aa[i+1]
        dt=b-a
        mid=(a+b)/2
        pb[1:-1]+=.5*dt*ab/H(a)
        pc[1:-1]+=.5*dt*ac/H(a)
        xb+=dt*pb/(mid**3*H(mid))
        xc+=dt*pc/(mid**3*H(mid))
        min_gap=min(min_gap,np.min(np.diff(xb)/np.diff(X)),np.min(np.diff(xc)/np.diff(X)))
        assert min_gap>0
        ab,ac=acceleration(b)
        pb[1:-1]+=.5*dt*ab/H(b)
        pc[1:-1]+=.5*dt*ac/H(b)
    def linear(a,y):
        B,PB,C,PC=y
        h=H(a)
        grav_b=m.rhob0*B+m.nbar0*C
        grav_c=m.rhob0*B+m.nbar0*C*field.mu**2/(field.mu**2+(field.k/a)**2)
        return [PB/(a**3*h),ev.L.K*grav_b/(a**2*h),PC/(a**3*h),ev.L.K*grav_c/(a**2*h)]
    sol=solve_ivp(linear,(ev.AI,1.),[eps,0.,0.,0.],rtol=3e-12,atol=1e-17,method="DOP853")
    assert sol.success
    linear_errors=[history[-1][k]/sol.y[idx,-1]-1 for k,idx in (("baryon_mode",0),("cold_mode",2))]
    if eps==1e-5: assert max(abs(i) for i in linear_errors)<2e-3
    return dict(mu_per_Mpc=mu,radius_comoving_kpc=radius,baryon_initial_contrast=eps,cells=n,steps=steps,
                minimum_spacing_over_initial=min_gap,peak_abs_y_over_a0=field.max_y,max_Pi_over_blend=field.max_active,
                maximum_constraint_residual=field.max_constraint,total_cold_Msun=cold_mass[-1],total_baryon_Msun=bary_mass[-1],
                initial_clock="exact homogeneous density, zero peculiar velocity, zero polarization",
                baryon_cold_relative_to_independent_linear_modes=linear_errors,history=history)


if __name__=="__main__":
    bbn=ev.KD["footings"]["canonical"]["mu_star"]
    rows=[]
    for mu in (3.71,198.25,bbn):
        for r,amp,n,steps in ((2000.,1e-5,192,512),(2000.,.2,96,256),(2000.,.2,192,512),(200.,.2,192,512)):
            rows.append(run(mu,r,amp,n,steps))
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
