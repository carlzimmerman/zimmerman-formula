"""Minimal TFD3 Cartesian reference, frozen for an independent read-only replay."""
import ctypes
import subprocess
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
CLA = ROOT / "closure_2026_11_21/CLA2_clumpy_assembly_clean"
KMS = 1.0227121650537077e-3
DOUBLE = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")

def compile_field(directory):
    library = Path(directory) / "live_field.so"
    subprocess.run(["clang++", "-O3", "-std=c++17", "-fno-math-errno", "-pthread", "-shared", "-fPIC",
                    str(HERE / "field.cpp"), "-o", str(library)], check=True)
    func = ctypes.CDLL(str(library)).field
    func.argtypes = [ctypes.c_int] * 3 + [DOUBLE] * 6
    func.restype = ctypes.c_int
    return func


def fields(func, x, p, order, blind):
    a = np.empty_like(x)
    phi, ext, peak = np.empty(len(x)), np.empty(len(x)), np.zeros(1)
    if func(len(x), order, int(blind), p, x, a, phi, ext, peak):
        raise ArithmeticError(f"polarization singularity reached, s={peak[0]}")
    return a, phi, ext, float(peak[0])


def forces(func,x,p,order,amplitude):
    base,self_potential,ext,smax=fields(func,x,p,order,True)
    G,a0,mb,B,rs,T,R,cj,m,eps=p
    q=np.sqrt(np.einsum('ij,ij->i',x,x)+eps**2)
    rank=np.empty(len(x))
    rank[q.argsort()]=np.arange(len(x))+.5
    d=np.sqrt(G*m*rank/a0)
    s=(d/q)**2
    pol=x*(a0*s/((1-s)*q))[:,None]
    stored=a0*d*np.arctanh(d/q)
    t=np.minimum(q,T)
    diffuse=B*(np.log1p(t/rs)-t/(rs+t))/(np.log1p(T/rs)-T/(rs+T))
    baryon=-x*(G*(mb+diffuse)/q**3)[:,None]
    cold=base-pol-baryon
    return (cold,baryon,amplitude*pol), self_potential*.5+ext-(1-amplitude)*stored, stored.mean(),smax


def evolve(func,row,initial,order,ramp,step):
    x,v,p=(a.copy() for a in initial)
    # One archive lookback interval for the main ramp. The recorded period after t=3.538 is a continuation.
    end=8.
    steps=round(1000*end/step)
    stride=round(50/step)
    h=step*KMS
    R,cj,m=p[6:9]
    scale=lambda t: 1. if ramp==0 else (lambda u: u*u*(3-2*u))(min(1.,t/ramp))
    j0=np.cross(x,v)
    jscale=np.linalg.norm(j0,axis=1).mean()
    initial_in=(x*x).sum(axis=1)<R*R
    k0=.5*(v*v).sum(axis=1)
    f,phi,field_energy,peak=forces(func,x,p,order,scale(0))
    H0=(k0+phi).mean()
    energy_scale=k0.mean()+np.abs(phi).mean()
    external_work=0.
    residual=0.
    work=np.zeros((3,len(x)))
    count=np.zeros(len(x),dtype=int)
    curve=[]
    def kick(f,v):
        a=sum(f)
        mid=v+.25*h*a
        for w,component in zip(work,f):
            w+=.5*h*np.einsum('ij,ij->i',mid,component)
        v+=.5*h*a
    for i in range(steps+1):
        t=i*step/1000
        if i%stride==0:
            r=np.linalg.norm(x,axis=1)
            inside=r<R
            if t>4: count+=inside
            k=.5*(v*v).sum(axis=1)
            H=(k+phi).mean()
            residual=max(residual,abs(H-H0-external_work)/energy_scale)
            curve.append([t,*[np.count_nonzero(r<u*R)*m/
                (p[2]*(np.hypot(.5,u*R/np.sqrt(p[0]*p[2]/p[1]))-.5)) for u in (.25,.5,1.)],
                          scale(t),external_work,H-H0])
        if i==steps: break
        kick(f,v)
        x+=h*v
        next_lambda=scale((i+1)*step/1000)
        f,phi,u_next,s=forces(func,x,p,order,next_lambda)
        peak=max(peak,s)
        external_work+=(next_lambda-scale(t))*(field_energy+u_next)/2
        field_energy=u_next
        kick(f,v)
    dK=.5*(v*v).sum(axis=1)-k0
    np.testing.assert_allclose(dK,work.sum(axis=0),atol=1e-6,rtol=1e-9)
    j=np.cross(x,v)
    drift=np.linalg.norm((j-j0).mean(axis=0))/jscale
    assert drift<1e-11 and residual<.002
    def stats(mask):
        if not mask.any(): return None
        return dict(labels=int(mask.sum()),mass_over_target=float(mask.sum()*m/cj),
                    cold_gravity_work_kms2=float(work[0,mask].mean()),
                    baryon_gravity_work_kms2=float(work[1,mask].mean()),
                    polarization_work_kms2=float(work[2,mask].mean()),
                    delta_K_kms2=float(dK[mask].mean()),
                    mean_delta_scalar_j=float((np.linalg.norm(j,axis=1)-np.linalg.norm(j0,axis=1))[mask].mean()))
    n=sum(q[0]>4 for q in curve)
    return dict(source=row["source"],foot=row["foot"],order=order,ramp_Gyr=ramp,step_Myr=step,
                R_kpc=R,T_kpc=p[5],softening_kpc=p[-1],tracers=len(x),assigned_mass=m*len(x),
                initial_mass_over_target=float(initial_in.sum()*m/cj),peak_s=peak,
                max_work_adjusted_relative_energy_error=residual,vector_J_error=drift,
                final_work_supplied_kms2=external_work, late_half_mean_R3=float(m*count.sum()/n/cj),
                first_out_late_inside_residence=float(count[~initial_in].sum()*m/n/cj),
                always_inside_sampled_late=float((count==n).sum()*m/cj),
                late_arrivals=stats((~initial_in)&(count>n/2)),
                late_departures=stats(initial_in&(count<n/2)),curve=curve)


def load(row, setup):
    """Recheck launch aperture against the seed, then hydrate the native numerical parameters."""
    with np.load(CLA/"runs"/row["source"],allow_pickle=True) as f:
        snap=f["snaps"].item()["z0.3"]
        meta=f["meta"].item()
    dx=np.asarray(snap["x"],float)-snap["c"]
    all_v=np.asarray(snap["v"],float)/KMS
    mass=meta["mass"]
    r=np.linalg.norm(dx,axis=1)
    order=r.argsort()
    total=mass[order].cumsum()+snap["Mbt"]
    last=np.flatnonzero(total/(4*np.pi/3*r[order]**3)>=setup["rho_ta"]["0.3"])[-1]
    ids=order[:last+1]
    p=np.array(row["native_params"])
    assert len(ids)==row["n_inside"] and total[last]==row["mta_Msun"]
    np.testing.assert_allclose(mass[ids]*row["cold_weight"],p[8],rtol=1e-12)
    centre=r<.1*snap["r200"]
    bulk=np.average(all_v[centre],axis=0,weights=mass[centre])
    return dx[ids],all_v[ids]-bulk,p
