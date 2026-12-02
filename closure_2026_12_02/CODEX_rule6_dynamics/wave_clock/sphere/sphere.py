"""Radial Schrödinger–Poisson collapse with live spherical baryons and passive classical rays."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import dst, idst
from scipy.special import erf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
G = 4.30091727003628e-6  # kpc (km/s)^2 / solar mass
R0_KPC = 234.
X = 5.41
A0 = 9.3603e-11 * 3.0856775814913673e13  # (km/s)^2/kpc
INPUT = ROOT / "closure_2026_12_02/CODEX_rule6_dynamics/mixed_dbi_angular/result.json"
STOCK = ROOT / "closure_2026_12_02/CODEX_rule6_dynamics/curvature_clock/patch/fold_stock.json"


def seed_cold_mass():
    root = json.loads(INPUT.read_text())
    def walk(data):
        if isinstance(data, dict):
            if 1.12e12 < data.get("seed_c_Msun", 0) < 1.13e12:
                yield data["seed_c_Msun"]
            for node in data.values():
                yield from walk(node)
        elif isinstance(data, list):
            for node in data:
                yield from walk(node)
    return next(walk(root))


def mass_fraction(r):
    return erf(r/np.sqrt(2))-np.sqrt(2/np.pi)*r*np.exp(-r*r/2)


def folds(position):
    radius = np.abs(position)
    slopes=np.diff(position)
    before=np.sign(position[1:-1])*slopes[:-1]
    after=np.sign(position[1:-1])*slopes[1:]
    maxima=np.flatnonzero((before>0)&(after<0))+1
    minima=np.flatnonzero((before<0)&(after>0))+1
    maxima=maxima[np.argsort(radius[maxima])[::-1]]
    # Each signed affine label interval can pass through the origin internally.
    # Solve for both +r and -r, which count both preimages at a centre crossing.
    for idx in maxima:
        r=radius[idx]
        others=np.r_[radius[maxima[maxima!=idx]],radius[minima],0.,radius[-1]]
        delta=min(np.min(np.abs(others-r))/3,.01*r)
        if delta<=0:
            continue
        def count(q):
            return (np.count_nonzero((position[:-1]<q)!=(position[1:]<q))+
                    np.count_nonzero((position[:-1]<-q)!=(position[1:]<-q)))
        if count(r+delta)==5 and count(r-delta)==7:
            return float(r), int(idx)
    return None


def run(n=1023, steps=3600, eps=.05, end=7., eta=1., outer=10., grav=1.,
        ray_count=3200, baryon_count=2000, snapshots=None):
    dx=outer/(n+1)
    r=dx*np.arange(1,n+1)
    dt=end/steps
    k=np.pi*np.arange(1,n+1)/outer
    kinetic=np.exp(-.5j*eps*k*k*dt)
    # Integral |u|² dr is the cold mass; regular u=r psi vanishes at the origin.
    u=(r*np.exp(-r*r/4)).astype(complex)
    u/=np.sqrt(dx*np.sum(abs(u)**2))
    cold_mass=seed_cold_mass()
    stock_radius=json.loads(STOCK.read_text())['native_today_r3_kpc']
    target=json.loads(STOCK.read_text())['targets']['compact']['target_Msun']/cold_mass
    vb2=G*cold_mass/R0_KPC
    scale_a=vb2/(R0_KPC*A0)
    # Smooth label mass, random orbital planes, zero mean angular momentum.
    qedges=np.linspace(0,outer,baryon_count+1)
    qb=(qedges[:-1]+qedges[1:])/2
    weights=np.diff(mass_fraction(qedges))/X
    xb=qb.copy()
    yb=np.zeros_like(qb)
    vx=np.zeros_like(qb)
    vy=eta*np.sqrt(grav*(1+1/X)*mass_fraction(qb)/qb)
    q=np.linspace(0,outer*(1-1e-6),ray_count+1)
    ray=q.copy()
    vray=np.zeros_like(q)
    grid=dx*np.arange(n+2)
    sample_step=max(1,steps//140)
    samples=[]
    profiles=[]
    requested={2.25,2.35,2.45,2.50,2.55,2.65,2.75,2.90,3.,3.2,3.5}
    first=None
    energy0=None
    worst_energy=worst_mass=worst_edge=worst_uv=0.
    maximum_speed=0.
    history=[]

    def field(u,rb):
        # Mid-cell mass at each potential node; deposit baryons by linear weights.
        w=dx*np.abs(u)**2
        cold=np.r_[0.,np.cumsum(w)-.5*w,np.sum(w)]
        loc=np.clip(rb/dx,0,n+1-1e-9)
        cell=loc.astype(int)
        frac=loc-cell
        deposit=np.bincount(cell,weights*(1-frac),minlength=n+2)
        deposit+=np.bincount(cell+1,weights*frac,minlength=n+2)
        bary=np.cumsum(deposit)-.5*deposit
        bary[0]=0.
        mass=cold+bary
        force=np.zeros(n+2)
        force[1:]=grav*mass[1:]/grid[1:]**2
        phi=np.zeros(n+2)
        phi[-1]=-grav*mass[-1]/outer
        phi[:-1]=phi[-1]-np.cumsum((dx*(force[1:]+force[:-1])/2)[::-1])[::-1]
        return cold,bary,force,phi

    def forces(rb,force):
        fac=np.interp(rb,grid,force)/np.maximum(rb,1e-30)
        return -xb*fac,-yb*fac,-np.sign(ray)*np.interp(abs(ray),grid,force)

    rb=np.hypot(xb,yb)
    cold,bary,force,phi=field(u,rb)
    ax,ay,ar=forces(rb,force)
    for j in range(steps+1):
        if j%sample_step==0 or j==steps:
            uh=dst(u,type=1,norm='ortho')
            worst_uv=max(worst_uv,float(dx*np.sum(abs(uh[k>.8*k[-1]])**2)))
            maximum_speed=max(maximum_speed,float(np.max(abs(vray))),float(np.max(np.hypot(vx,vy))))
            weight=dx*abs(u)**2
            energy=(dx*eps**2/2)*np.sum(k*k*abs(uh)**2)+.5*np.dot(weights,vx*vx+vy*vy)
            energy+=.5*(np.dot(weight,phi[1:-1])+np.dot(weights,np.interp(rb,grid,phi)))
            if energy0 is None: energy0=float(energy)
            worst_energy=max(worst_energy,abs(energy-energy0)/max(abs(energy0),1e-20))
            worst_mass=max(worst_mass,abs(cold[-1]-1))
            worst_edge=max(worst_edge,float(weight[r>.93*outer].sum()))
            fixed_r=stock_radius/R0_KPC
            cfixed=float(np.interp(fixed_r,grid,cold))
            bfixed=float(np.interp(fixed_r,grid,bary))
            history.append(dict(time=float(j*dt),cold_native_radius=cfixed/target,baryon_native_radius=bfixed,
                                energy_fraction=(energy-energy0)/max(abs(energy0),1e-20),uv_fraction=dx*np.sum(abs(uh[k>.8*k[-1]])**2)))
            if any(abs(j*dt-t) < dt/2 for t in requested):
                radii=np.array([8.,10.,20.,30.,50.,stock_radius,100.,150.])/R0_KPC
                ca=np.interp(radii,grid,cold)
                ba=np.interp(radii,grid,bary)
                need=.5*(np.sqrt(ba*ba+4*ba*radii*radii/scale_a)-ba)
                profiles.append(dict(time=float(j*dt),radii_kpc=list(radii*R0_KPC),
                            cold_mass_Msun=list(ca*cold_mass),baryon_mass_Msun=list(ba*cold_mass),
                            force_over_law=list((ba+ca)/(ba+need))))
                if snapshots is not None:
                    snapshots.mkdir(parents=True,exist_ok=True)
                    np.savez_compressed(snapshots/f"t{j*dt:.3f}.npz",r=r,u=u,q=q,ray=ray,vray=vray,eps=eps)
            f=folds(ray)
            if f:
                rad,idx=f
                def enclosed(profile):
                    if rad<dx:
                        return float(profile[1]*(rad/dx)**3)
                    return float(np.interp(rad,grid,profile))
                c=enclosed(cold)
                b=enclosed(bary)
                # Dimensionless radii and masses, canonical law from actual enclosed baryons.
                need=.5*(np.sqrt(b*b+4*b*rad*rad/scale_a)-b)
                deriv=np.empty_like(u)
                deriv[1:-1]=(u[2:]-u[:-2])/(2*dx)
                deriv[0]=u[1]/(2*dx);deriv[-1]=-u[-2]/(2*dx)
                outward=float(np.interp(rad,r,eps*np.imag(np.conjugate(u)*deriv)))
                actual_g=(b+c)/(b+need)
                if first is None: first=j*dt
                samples.append(dict(time=float(j*dt),r3=rad, label=float(q[idx]),points_across=rad/dx,
                                    cold_fraction=c,baryon_mass=b, cold_over_fixed=c/target,
                                    cold_over_local_law=c/need,force_over_local_law=actual_g,
                                    outward_current=outward,line_density=float(np.interp(rad,r,abs(u)**2))))
        if j==steps: break
        u*=np.exp(-.5j*dt*phi[1:-1]/eps)
        vx+=.5*dt*ax; vy+=.5*dt*ay; vray+=.5*dt*ar
        xb+=dt*vx;yb+=dt*vy;ray+=dt*vray
        u=idst(dst(u,type=1,norm='ortho')*kinetic,type=1,norm='ortho')
        rb=np.hypot(xb,yb)
        cold,bary,force,phi=field(u,rb)
        ax,ay,ar=forces(rb,force)
        u*=np.exp(-.5j*dt*phi[1:-1]/eps)
        vx+=.5*dt*ax;vy+=.5*dt*ay;vray+=.5*dt*ar
    return dict(n=n,steps=steps,eps=eps,end=end,eta=eta,outer=outer,grav=grav,
                ray_count=ray_count,baryon_count=baryon_count, cold_mass_Msun=cold_mass,
                R0_kpc=R0_KPC, time_unit_Gyr=R0_KPC/np.sqrt(vb2)*.9777922217,
                v_unit_kms=np.sqrt(vb2),fixed_target_fraction=target,first_sample_with_R3=first,
                max_fractional_energy_drift=worst_energy,max_norm_error=worst_mass,
                max_outer_7pct_cold_mass=worst_edge,max_spectral_top_fifth=worst_uv,max_ray_or_baryon_speed_over_c=maximum_speed*np.sqrt(vb2)/299792.458,history=history,samples=samples,profiles=profiles)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key,val in dict(n=1023,steps=3600,eps=.05,end=7.,eta=1.,outer=10.,grav=1.,
                        ray_count=3200,baryon_count=2000).items():
        p.add_argument('--'+key,default=val,type=type(val))
    p.add_argument('--snapshots',type=Path,default=None)
    p.add_argument('path',type=Path)
    a=vars(p.parse_args())
    path=a.pop('path')
    data=run(**a)
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(data['first_sample_with_R3'],data['max_fractional_energy_drift'],
          max((s['cold_over_fixed'] for s in data['samples']),default=None))
