"""Propagate a compact-capturing gas fraction and an independent residual baryon sheet."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from hashlib import sha256
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import check as full
from check import G,L,MB,ROOT,native

GRID={'base':full.BASE,'fine':full.FINE,'smaller_softening':full.SOFT}
CASES=[(name,f,g) for name in full.NAMES for f in (.50,.90) for g in GRID]
CASES.extend((name,f,'base') for name in full.NAMES for f in (0.,1.))


def simulate(task,binary,temp):
    name,frac,gn=task
    label=f"{name}_gas{frac:g}_{gn}";wdir=temp/label;wdir.mkdir()
    cos,time,scale,_=native.cosmology('canonical')
    ai=1/11;ti=float(time(ai));tf=float(time(1.));rho=4*np.pi/3*cos.nbar0;rb=4*np.pi/3*cos.rhob0
    xm=(MB/rho)**(1/3); n,h,soft,dt=GRID[gn]
    q=np.linspace(0,8*xm,n+1);dq=8*np.diff(q)[0];q=np.r_[q,np.arange(q[-1]+dq,32*xm+.1*dq,dq)]
    n=len(q);table=np.genfromtxt(full.TABLE/(name+'.csv'),delimiter=',',names=True)
    def col(k):return np.interp(q,table['q_kpc'],table[k])
    xb=q*(1-col('delta_b')/3);xc=q*(1-col('delta_J')/3)
    pb=ai*col('vb_kms')/L.TU;pc=ai*col('vJ_kms')/L.TU;pb[0]=pc[0]=0.
    epochs=np.array([time(1/(1+z)) for z in full.EPOCHS])
    times=np.unique(np.r_[ti,np.arange(ti+.1,tf-.0000001,.1),epochs,tf])
    with (wdir/'initial').open('w') as file:
        print(n,dt,h,soft,G,rho,rb/rho,2.,ti,cos.H0/L.TU,cos.Om,frac,file=file)
        np.savetxt(file,np.c_[q,xc,pc,xb,pb],fmt='%.17g')
    np.savetxt(wdir/'times',times,fmt='%.17g')
    subprocess.run([binary,wdir/'initial',wdir/'times',wdir/'state'],check=True)
    data=np.memmap(wdir/'state',dtype=float,mode='r',shape=(len(times),3*n+2));a0=L.a0_of('canonical')
    masses=data[:,-2]; en=data[:,-1]; assert np.all(np.diff(masses)>=0) and np.all(np.diff(en)>=0)
    assert masses[0]==en[0]==0
    edges=np.r_[q[0],(q[:-1]+q[1:])/2,q[-1]]
    def snap(j):
        age=times[j]; a=scale(age);z=1/a-1
        c,a_b=data[j,:n]*a,data[j,n:2*n]*a; cap=data[j,2*n:3*n]>0
        qf,xf,free=full.free_elements(q,a_b,cap)
        m=float(masses[j]); host=full.archive(m,z)
        assert math.isclose(m,float(np.sum(rb*np.diff(edges**3)[cap]))*frac,rel_tol=2e-11,abs_tol=1e-5)
        gas=frac*rb*sum(np.diff(qf**3)[free])
        assert math.isclose(m+gas+(1-frac)*rb*q[-1]**3,rb*q[-1]**3,rel_tol=2e-14)
        if frac<1:
            be=native.edge(a_b);r_b=be[0] if be else None
            if gn=='base':assert r_b==full.geometric_edge(xf,np.ones_like(free))
        else:r_b=full.geometric_edge(xf,free)
        ce=native.edge(c);r_c=ce[0] if ce else None
        def law(b,r):return math.hypot(b/2,r*math.sqrt(a0*b/L.G))-b/2
        def read(r):
            if not r:return None
            cold=native.enclosed(q,c,r,rho)
            retained=(1-frac)*native.enclosed(q,a_b,r,rb)
            still_gas=frac*rb*full.free_charge(qf,xf,free,r)
            bc=m if r>=2. else 0.;b=retained+still_gas+bc
            target=law(m,r) if m else None
            return dict(r_kpc=r,cold_Msun=cold,residual_baryon_Msun=retained,free_gas_Msun=still_gas,
                compact_baryon_Msun=bc,all_baryons_Msun=b,cold_over_compact=cold/target if target else None,
                force_ratio=(cold+b)/(b+law(b,r)) if b>0 else None,cold_over_baryons=cold/b if b else None,
                unique_free_baryon_streams=native.crossings(a_b,r) if frac<1 else full.count(xf,free,r),
                gas_streams=full.count(xf,free,r) if frac>0 else 0,cold_streams=native.crossings(c,r))
        at=read(r_b)
        triple=None
        if at and host:
            triple=[r_b/host,at['cold_over_compact'],at['force_ratio']]
        return dict(z=z,assembled_Msun=m,radiated_kinetic_erg=en[j]*L.TU**2*full.MSUN_KMS2_ERG,
            at_host=read(host),baryon_fold=at,baryon_fold_half=read(r_b/2 if r_b else None),
            baryon_fold_quarter=read(r_b/4 if r_b else None),cold_fold=read(r_c),
            edge_radius_stock_force=triple,edge_within_10pct=all(abs(x-1)<=.1 for x in triple) if triple else None,
            edge_within_15pct=all(abs(x-1)<=.15 for x in triple) if triple else None)
    answer=[snap(int(np.argmin(abs(times-t)))) for t in epochs]
    if frac==0.:
        original=json.loads((HERE.parent/'results.json').read_text())['cases'][name+'_rc0_baseline']['epochs']
        for out,ref in zip(answer,original):
            assert out['assembled_Msun']==0
            for target,control in [('baryon_fold','baryon_third'),('cold_fold','cold_third')]:
                if not ref[control]: assert out[target] is None
                else: assert math.isclose(out[target]['r_kpc'],ref[control]['radius_kpc'],rel_tol=1e-13)
    return label,dict(launch=name,eligible=frac,grid=GRID[gn],epochs=answer)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--jobs',type=int,default=4);args=ap.parse_args()
    src=[HERE/'partial.cpp',HERE/'CONTRACT.md',Path(__file__),HERE.parent/'check.py',HERE.parent/'results.json',
         HERE.parents[1]/'evolve.cpp',Path(native.__file__),native.KD,*[full.TABLE/(n+'.csv') for n in full.NAMES],
         *sorted(native.XJ.glob('xj1_shells_canonical_M*.json'))]
    digest=lambda p:sha256(p.read_bytes()).hexdigest()
    seen={str(s.relative_to(ROOT)):digest(s) for s in src}
    with tempfile.TemporaryDirectory(prefix='baryonic-cohorts-') as tmp:
        temp=Path(tmp);binary=temp/'evolve'
        subprocess.run(['clang++','-std=c++17','-O3',str(HERE/'partial.cpp'),'-o',str(binary)],check=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures={pool.submit(simulate,t,binary,temp):t for t in CASES}
            out={}
            for f in as_completed(futures):
                key,ans=f.result();out[key]=ans
                print(key,[s['edge_radius_stock_force'] for s in ans['epochs']],flush=True)
    assert seen=={str(s.relative_to(ROOT)):digest(s) for s in src}
    (HERE/'results.json').write_text(json.dumps(dict(input_sha256=seen,cases=dict(sorted(out.items()))),indent=2,allow_nan=False)+'\n')


if __name__=='__main__': main()
