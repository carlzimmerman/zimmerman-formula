"""Physical FLRW cold-sheet infall. Run python3 -B run.py; see contract.md."""
import argparse
import concurrent.futures
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate import quad

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
COL=ROOT/"fable52_push/COL1_clock_collapse"
sys.path.insert(0,str(COL))
import col1_lib as L

KD=ROOT/"closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"
CSD=ROOT/"closure_2026_11_14/CSD1_charge_delivery_at_the_caustic"
XJ=ROOT/"closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells"
MB=10**10.45
# tuple n_intervals, gravity spacing kpc, self-force softening kpc, dt Gyr
BASE=(3200,1.,2.,.001)
FINE=(6400,.50,2.,.0005)
G=L.G/L.TU**2   # kpc^3 / Msun / Gyr^2


def case(name,grid=BASE,foot="canonical",seed=11.3,zi=10,cut=8,core=True,bmode="same",**extra):
    return dict(name=name,grid=grid,foot=foot,seed=seed,zi=zi,cut=cut,core=core,bmode=bmode,**extra)


CASES=[case("homogeneous",grid=(800,2.,2.,.003),seed=0,core=False),
       case("seed_only",seed=0),case("seed_only_fine",grid=FINE,seed=0),
       case("seed_only_smallcore",grid=(6400,.5,1.,.0005),seed=0),
       case("scos"),case("scos_labels",grid=(6400,1.,2.,.001)),
       case("scos_step",grid=(3200,1.,2.,.0005)),case("scos_fine",grid=FINE),
       case("scos_smallcore",grid=(6400,.5,1.,.0005)),
       case("scos_wide",grid=(4800,1.,2.,.001),cut=12),
       case("scos_baryon_hubble",bmode="hubble"),case("scos_no_compact",core=False),
       case("scos_z20",zi=20),case("alt_scos",foot="alt")]


def cosmology(foot):
    val=json.loads(KD.read_text())["footings"][foot]["setting"]
    cos=L.Cosmo(val["h"],val["omega_d"],val["omega_b"])
    H0=cos.H0/L.TU
    def time(a):
        return 2/(3*H0*math.sqrt(cos.OL))*np.arcsinh(np.sqrt(cos.OL/cos.Om)*np.asarray(a)**1.5)
    def scale(t):
        return (cos.Om/cos.OL)**(1/3)*np.sinh(1.5*H0*math.sqrt(cos.OL)*np.asarray(t))**(2/3)
    def growth(a):
        e=lambda x: math.sqrt(cos.Om/x**3+cos.OL)
        return e(a)*quad(lambda x:1/(x*e(x))**3,0,a,epsabs=1e-14)[0]
    return cos,time,scale,growth


def crossings(x,r):
    return int(np.count_nonzero((x[1:]<r)!=(x[:-1]<r))+
               np.count_nonzero((x[1:]< -r)!=(x[:-1]< -r)))


def edge(x):
    # Scan extrema from outside, and independently count intersections on both sides.
    sign=np.sign(x[1:-1])
    v1,v2=np.diff(x)[:-1]*sign,np.diff(x)[1:]*sign
    ids=np.flatnonzero(((v1>0)&(v2<0))|((v1<0)&(v2>0)))
    if not len(ids): return None
    radii=np.abs(x[ids+1])
    order=np.argsort(-radii); ids,radii=ids[order],radii[order]
    assert radii[0]<x[-1], "outer domain fails to contain a folded sheet"
    change=np.where(v1[ids]>0,2,-2)
    counts=1+np.cumsum(change)
    hits=np.flatnonzero((counts==7)&(change==2))
    if not len(hits): return None
    i=int(hits[0]); rr=radii[i]
    hi=(rr+radii[i-1])/2
    lo=(rr+(radii[i+1] if i+1<len(radii) else 0))/2
    assert (crossings(x,hi),crossings(x,lo))==(5,7)
    return float(rr),int(ids[i]+1)


def enclosed(q,x,r,factor):
    # Pull [-r,+r] back on every signed element; integrate 3q^2 dq exactly.
    v=np.diff(x); y=x[:-1]
    k1=np.divide(-r-y,v,out=np.zeros_like(v),where=v!=0)
    k2=np.divide(r-y,v,out=np.zeros_like(v),where=v!=0)
    k1,k2=np.clip(np.minimum(k1,k2),0.,1.),np.clip(np.maximum(k1,k2),0.,1.)
    k2=np.where((v==0)&(np.abs(y)<r),1.,k2)
    lo=q[:-1]+k1*np.diff(q); hi=q[:-1]+k2*np.diff(q)
    return float(factor*np.dot(hi-lo,lo*lo+lo*hi+hi*hi))


def benchmark(z,foot):
    path=XJ/f"xj1_shells_{foot}_M10.45.json"
    traj=np.asarray(json.loads(path.read_text())["series"])
    return np.interp(z,traj[::-1,1],traj[::-1,7]),float(traj[-1,7])


def calculate(config,solver,scratch):
    name=config["name"]; foot=config["foot"]
    cos,time,scale,growth=cosmology(foot)
    rho=4*np.pi/3*cos.nbar0
    ratio=cos.rhob0/cos.nbar0
    xm=(MB/rho)**(1/3)
    n,dr,eps,dt=config["grid"]
    q=np.linspace(0.,xm*config["cut"],n+1)
    # Keep resolving the inner label mesh as specified, and surround it with an
    # untuned homogeneous-density reservoir out to 32 XM (largest supplied q 18.7 Mpc).
    tail_step=8*(q[1]-q[0])
    q=np.r_[q,np.arange(q[-1]+tail_step,xm*config.get("outer",32.)+tail_step*.1,tail_step)]
    n=len(q)-1
    zi=config["zi"]; ai=1/(1+zi)
    H=cos.H_of_a(ai)/L.TU
    if config.get("table"):
        data=np.genfromtxt(ROOT/config["table"],delimiter=",",names=True)
        def col(k):
            return np.interp(q,data["q_kpc"],data[k])
        db,dc=col("delta_b"),col("delta_J")
        cb,cc=col("vb_kms")/L.TU,col("vJ_kms")/L.TU
        cb[0]=cc[0]=0.
        if config.get("nonlinear_displacement"):
            xb,xc=q/np.cbrt(1+db),q/np.cbrt(1+dc)
        else:
            xb,xc=q*(1-db/3),q*(1-dc/3)
    else:
        d=np.minimum(config["seed"]/np.maximum(q/xm,1e-14)**3,.3)
        d*=growth(ai)/growth(1/11)
        db=d.copy() if config["bmode"]=="same" else np.zeros_like(d)
        dc=d
        xc=q*(1-dc/3);xb=q*(1-db/3)
        cc=-H*ai*xc*dc/3;cb=-H*ai*xb*db/3
    assert np.all(np.diff(xb)>0) and np.all(np.diff(xc)>0)
    identical=np.array_equal(xb,xc) and np.array_equal(cb,cc)
    ti,tf=map(float,(time(ai),time(1.)))
    epochs=[z for z in (4.4,3.,2.2,1.,.5,0.) if z<zi]
    times=np.unique(np.r_[ti,np.arange(ti+.1,tf-.0000001,.1),
                          [time(1/(1+z)) for z in epochs],tf])
    if "birth_zoom" in config:
        lower,upper,spacing=config["birth_zoom"]
        times=np.unique(np.r_[times,np.arange(lower,upper+.01*spacing,spacing)])
    ar=scale(times); zz=1/ar-1
    fixed_hist,fixed_today=benchmark(zz,foot)
    core=MB if config["core"] else 0.
    folder=scratch/name;folder.mkdir()
    with (folder/"init").open("w") as f:
        print(len(q),dt,dr,eps,G,rho,ratio,core,ti,cos.H0/L.TU,cos.Om,int(identical),file=f)
        np.savetxt(f,np.c_[q,xc,ai*cc,xb,ai*cb],fmt="%.17g")
    np.savetxt(folder/"times",times,fmt="%.17g")
    subprocess.run([solver,folder/"init",folder/"times",folder/"states"],check=True)
    data=np.memmap(folder/"states",dtype="float64",mode="r",shape=(len(times),3,n+1))
    a0=L.a0_of(foot)
    def target(b,r):
        return 0. if r==0 else math.hypot(.5*b,r*math.sqrt(a0*b/L.G))-.5*b
    summary=[]
    for j,(a,t,z) in enumerate(zip(ar,times,zz)):
        x=a*data[j,0]; b=a*data[j,1]
        ed=edge(b)
        if identical: assert np.array_equal(x,b)
        def measure(r):
            if not r: return None
            cm=enclosed(q,x,r,rho)
            bary=enclosed(q,b,r,rho*ratio)
            compact=core*L.smoothstep(t-ti)*r**3/(r*r+1.)**1.5
            bb=compact+bary
            # The standard reference stock always means the final compact benchmark mass.
            bound=target(MB,r); local=target(bb,r)
            return dict(radius_kpc=r,cold_Msun=cm,diffuse_baryon_Msun=bary,
                        compact_baryon_Msun=float(compact),ratio_compact=cm/bound,
                        ratio_local_cold=cm/local if local>0 else None,
                        ratio_local_force=(bb+cm)/(bb+local) if bb+local>0 else None,
                        ratio_excess_compact=(cm-rho*(r/a)**3)/bound,
                        baryon_streams=crossings(b,r))
        fold=measure(ed[0]) if ed else None
        if fold:
            fold["label_comoving_kpc"]=float(q[ed[1]])
            fold["center_passages_of_fold_label"]=int(data[j,2,ed[1]])
            hit=data[j,2]>=3
            fold["three_passage_envelope_kpc"]=float(np.max(np.abs(b[hit]))) if np.any(hit) else 0.
            pass_r=fold["three_passage_envelope_kpc"]
            fold["cold_over_compact_at_three_passage_envelope"]=(enclosed(q,x,pass_r,rho)/target(MB,pass_r)
                                                                 if pass_r>0 else None)
            fold["radius_after_2x_thinning_kpc"]=(edge(b[::2]) or (0,))[0]
        summary.append(dict(z=float(z),age_Gyr=float(t),third=fold,
                            archived_epoch=measure(fixed_hist[j]),archived_today=measure(fixed_today)))
    if name=="homogeneous":
        err=float(np.max(np.abs(data[-1,0]-q)))
        assert err<2e-6 and not any(v["third"] for v in summary)
    else: err=None
    def first(test):
        i=next((i for i,v in enumerate(summary) if v["third"] and test(v)),None)
        if i is None:return None
        return dict(previous_z=summary[i-1]["z"] if i else None,first_sample=summary[i])
    return dict(config=config,z0=summary[-1],fixed_today_kpc=fixed_today,
                reference_stock_Msun=target(MB,fixed_today),initial_peculiar_range_kms=[
                float(np.min(cc)*L.TU),float(np.max(cc)*L.TU)],mean_cold_Msun_kpc3=cos.nbar0,
                mean_baryon_Msun_kpc3=cos.rhob0,box_kpc=float(q[-1]),
                cosmic_age_initial_Gyr=ti,cosmic_age_today_Gyr=tf,
                homogeneous_max_label_drift_kpc=err,identical_sheets=identical,
                first_third=first(lambda v:True),
                first_third_two_force_lengths=first(lambda v:v["third"]["radius_kpc"]>2*max(eps,dr)),
                first_stock_at_moving=first(lambda v:v["third"]["ratio_compact"]>=1),
                first_moving_reaches_archived_today=first(lambda v:v["third"]["radius_kpc"]>=fixed_today),
                epochs={f"{z:g}":summary[np.argmin(abs(zz-z))] for z in epochs},
                history=summary)


def run(cases,path,jobs):
    code=HERE/"evolve.cpp"
    with tempfile.TemporaryDirectory(prefix="cosmic-fold-") as tmp:
        temp=Path(tmp);solver=temp/"evolve"
        subprocess.run(["clang++","-std=c++17","-O3",str(code),"-o",str(solver)],check=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            work={pool.submit(calculate,conf,solver,temp):conf["name"] for conf in cases}
            output={}
            for fut in concurrent.futures.as_completed(work):
                label=work[fut]; o=fut.result();output[label]=o
                z=o["z0"];f=z["third"] or {"radius_kpc":0,"ratio_compact":0}
                print(label,round(f["radius_kpc"],3),round(f["ratio_compact"],4),
                      round(z["archived_today"]["ratio_compact"],4),flush=True)
    sources=[Path(__file__),code,HERE/"contract.md",KD,COL/"col1_lib.py",CSD/"csd1_shells.py",CSD/"csd1_tune.json"]
    sources += [XJ/f"xj1_shells_{f}_M10.45.json" for f in set(c["foot"] for c in cases)]
    sources += [(ROOT/c["table"]).resolve() for c in cases if c.get("table")]
    value=dict(input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in sorted(set(sources))},cases={name:output[name] for name in sorted(output)})
    path.write_text(json.dumps(value,indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--cases",nargs="+")
    parser.add_argument("--configs",type=Path,help="additional cases in local JSON")
    parser.add_argument("--output",type=Path,default=HERE/"results.json")
    parser.add_argument("--jobs",type=int,default=2)
    args=parser.parse_args(); csets=CASES if args.configs is None else json.loads(args.configs.read_text())
    chosen=[c for c in csets if not args.cases or c["name"] in args.cases]
    assert chosen
    run(chosen,args.output,args.jobs)
