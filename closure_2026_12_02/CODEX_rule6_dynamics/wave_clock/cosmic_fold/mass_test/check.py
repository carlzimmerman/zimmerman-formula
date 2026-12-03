"""Predeclared cross-mass fixed-epoch experiment. Read-only upstream modules and inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator

HERE=Path(__file__).resolve().parent
SPECTRUM=HERE.parent.parent/'initial_spectrum'
sys.path.insert(0,str(SPECTRUM))
import condition as cond
spec=importlib.util.spec_from_file_location('cosmic_driver_mass',HERE.parent/'run.py')
run=importlib.util.module_from_spec(spec);spec.loader.exec_module(run)
LOGS=(9.4,10.,10.45,10.7,11.2)
GRIDS={'base':run.BASE,'fine':run.FINE,'fine_1kpc':(6400,.5,1.,.0005)}
Z=1.10

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def seed(foot,logm,table):
    inp=json.loads(cond.spectra.GROW.read_text())['footings'][foot]['inputs'];fit=inp['fit']
    tabs={z:table[f'{foot}_wave_z{z}'] for z in (0,1,10)}
    lnk=np.linspace(np.log(max(t[0,0] for t in tabs.values())),np.log(min(t[-1,0] for t in tabs.values())),3900)
    k=np.exp(lnk);pr=np.exp(fit['lnA'])*1e-10*(k/.05)**(fit['ns']-1)
    def fields(z):
        t=tabs[z]; db,dj,tb,tj,_=PchipInterpolator(np.log(t[:,0]),t[:,1:],axis=0)(lnk).T
        gauge=3*cond.background(inp,z,True)*tb/k**2
        return db+gauge,dj+gauge,tb,tj
    mass=10**logm; R=(3*3*mass/(4*np.pi*cond.RHO100*fit['ob']))**(1/3)
    wb=cond.window(R*k); f=fields(1)[0]*wb; var=simpson(pr*f*f,x=lnk)
    # Preserve the original profile knots inside 20 Mpc, extend its conditional field
    # by direct spectral integration beyond them for the largest physical reservoir.
    orig=np.geomspace(.05,20000,321); q=np.r_[orig,np.geomspace(20000,60000,29)[1:]]
    w=cond.window(q[:,None]*.001*k); t=fields(10)
    a=[cond.BARRIER*simpson(w*(pr*tr*f)[None,:],x=lnk,axis=1)/var for tr in t]
    a[2]=cond.C*q*.001*a[2]/3;a[3]=cond.C*q*.001*a[3]/3
    dat=np.column_stack((q,*a)); known=None
    if logm==10.45:
        frozen=np.loadtxt(SPECTRUM/'profiles'/f'{foot}_wave_b3_z1.csv',delimiter=',',skiprows=1)
        known=float(np.max(abs(dat[:len(orig)]-frozen)/np.maximum(abs(frozen),1e-6)))
        assert known<6e-12
    csv=io.StringIO(); np.savetxt(csv,dat,fmt="%.12g",delimiter=",");csv.seek(0);dat=np.loadtxt(csv,delimiter=",")
    if logm==10.45: assert np.array_equal(dat[:len(orig)],frozen)
    return dat,{'Lagrangian_R_Mpc':R,'reservoir_Msun':3*mass,'barrier':cond.BARRIER,'barrier_in_rms':cond.BARRIER/np.sqrt(var),
                'reference_profile_max_relative_error':known,'conditioning_omega_b':fit['ob'],'conditioning_omega_c':fit['oc'],
                'delta_b_center':float(a[0][0]),'delta_charge_center':float(a[1][0])}


def reference(foot,lg):
    p=run.XJ/f'xj1_shells_{foot}_M{lg:g}.json'; j=json.loads(p.read_text());t=np.array(j['series']);ix=j['series_cols'].index('R_3_kpc')
    z=t[::-1,1];r=t[::-1,ix];i=np.searchsorted(z,Z)
    assert j['footing']==foot and j['logMb']==lg and 0<i<len(z) and np.all(np.diff(z)>0)
    return p,{'radius':float(np.interp(Z,z,r)),'z_bracket':list(z[i-1:i+1]),'radius_bracket':list(r[i-1:i+1])}


def calculate(foot,lg,tag,dat,bench,binpath,work):
    cos,timeof,scale,_=run.cosmology(foot);mb=10**lg; rho=4*np.pi*cos.nbar0/3;ratio=cos.rhob0/cos.nbar0
    xm=(mb/rho)**(1/3);n,dr,eps,dt=GRIDS[tag];q=np.linspace(0,8*xm,n+1);tail=8*(q[1]-q[0]);q=np.r_[q,np.arange(q[-1]+tail,32*xm+tail*.1,tail)]
    assert q[-1]<dat[-1,0]
    db,dc,vb,vc=[np.interp(q,dat[:,0],v) for v in dat[:,1:].T];vb[0]=vc[0]=0.
    xb=q*(1-db/3);xc=q*(1-dc/3); assert np.all(np.diff(xb)>0) and np.all(np.diff(xc)>0)
    ai=1/11;ae=1/(1+Z);ti=float(timeof(ai));tf=float(timeof(ae))
    # Match the cadence of the reference calculation through its last shared checkpoint.
    regular=np.arange(ti+.1,tf+.101,.1); post=regular[regular>tf][0]; times=np.unique(np.r_[ti,regular[regular<=post], [timeof(1/(1+z)) for z in (4.4,3.,2.2)],tf]); anchor=int(np.where(times==tf)[0][0])
    sub=work/f'{foot}_{lg}_{tag}';sub.mkdir()
    with (sub/'init').open('w') as out:
        print(len(q),dt,dr,eps,run.G,rho,ratio,0.,ti,cos.H0/run.L.TU,cos.Om,0,file=out)
        np.savetxt(out,np.c_[q,xc,ai*(vc/run.L.TU),xb,ai*(vb/run.L.TU)],fmt='%.17g')
    np.savetxt(sub/'times',times,fmt='%.17g');subprocess.run([binpath,sub/'init',sub/'times',sub/'state'],check=True)
    data=np.memmap(sub/'state',dtype='float64',mode='r',shape=(len(times),3,len(q)))
    x,b,counts=data[anchor];x=x*ae;b=b*ae
    ed=run.edge(b);cold_ed=run.edge(x); a0=run.L.a0_of(foot);rac=bench['radius']
    def target(bm,r):return np.hypot(.5*bm,r*np.sqrt(a0*bm/run.L.G))-.5*bm
    def measured(r):
        c=run.enclosed(q,x,r,rho);bm=run.enclosed(q,b,r,rho*ratio); cref=target(mb,r); local=target(bm,r)
        # Reconstruct the actual two-node force stencil of evolve.cpp; all diagnostic
        # radii lie below its coarser exterior mesh, inside each live material boundary.
        assert r<512 and r+dr<min(x[-1],b[-1])
        j=int(r/dr); nodes=np.array([j*dr,(j+1)*dr]);mean=rho*(1+ratio)/ae**3
        def shell_node(rad):
            if rad==0:return 0.
            total=run.enclosed(q,x,rad,rho)+run.enclosed(q,b,rad,rho*ratio)
            return run.G*rad*(total-mean*rad**3)/(rad*rad+eps**2)**1.5
        gpec=float(np.interp(r,nodes,[shell_node(node) for node in nodes]))
        glaw=run.G*(bm+local)/r**2
        gmat=gpec+run.G*mean*r;glambda=cos.OL*(cos.H0/run.L.TU)**2*r
        return dict(radius_kpc=r,cold_Msun=c,baryon_Msun=bm,baryon_over_intended=bm/mb,compact_required_cold_Msun=cref,
                    numerical_peculiar_gravity_over_law=gpec/glaw,numerical_matter_gravity_over_law=gmat/glaw,
                    numerical_total_inward_acceleration_over_law=(gmat-glambda)/glaw,
                    cold_over_compact=c/cref,local_force_ratio=(c+bm)/(bm+local),local_required_cold_Msun=local,
                    cold_over_local=c/local,baryon_streams=run.crossings(b,r),cold_streams=run.crossings(x,r))
    fold=measured(ed[0]) if ed else None
    if fold:
        fold.update(radius_over_archive=ed[0]/rac,thinned_radius=(run.edge(b[::2]) or (0,))[0],
                    label_center_passages=int(counts[ed[1]]),resolved=bool(ed[0]>2*max(eps,dr)))
    arch=measured(rac)
    profiles={f'{r:g}':measured(r) for r in (1,5,10,30)}
    def near(v):return abs(v-1)<=.10
    three=bool(fold and fold['resolved'] and all(near(fold[k]) for k in ['radius_over_archive','cold_over_compact','local_force_ratio']))
    out=dict(footing=foot,logMb=lg,grid=tag,age_Gyr=tf,z=Z,compact_intended_Msun=mb,external_compact_Msun=0,
             rho_b0_Msun_kpc3=cos.rhob0,rho_charge0_Msun_kpc3=cos.nbar0,outer_label_Mpc=q[-1]/1000,
             third_baryon=fold,third_charge_kpc=cold_ed[0] if cold_ed else None,archive=arch,baryon_profile=profiles,
             three_ratios_within_10pct=three,four_ratios_within_10pct=bool(three and near(arch['cold_over_compact'])))
    if lg==10.45:
        brackets=[]
        for idx in (anchor-1,anchor,anchor+1):
            at=float(scale(times[idx])); rr=run.edge(at*data[idx,1]); bb=at*data[idx,1]; cc=at*data[idx,0]
            r=rr[0] if rr else 0.; brackets.append(dict(z=1/at-1,radius_kpc=r,cold=run.enclosed(q,cc,r,rho),baryon=run.enclosed(q,bb,r,rho*ratio)))
        out['design_control_bracket']=brackets
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--jobs',type=int,default=3);p.add_argument('--grids',nargs='+',choices=GRIDS,default=list(GRIDS));p.add_argument('--out',type=Path,default=HERE/'results.json');args=p.parse_args()
    deps={HERE/'CONTRACT.md',Path(__file__),HERE.parent/'evolve.cpp',HERE.parent/'run.py',SPECTRUM/'condition.py',SPECTRUM/'transfer.py',SPECTRUM/'transfers.npz',cond.spectra.GROW,run.KD,run.COL/'col1_lib.py'}
    dat=np.load(SPECTRUM/'transfers.npz'); seeds={}; benches={}; profiles={};cases=[]
    for foot in ('canonical','alt'):
        deps.add(SPECTRUM/'profiles'/f'{foot}_wave_b3_z1.csv')
        for lg in LOGS:
            path,bench=reference(foot,lg); deps.add(path); k=f'{foot}_{lg:g}';benches[k]=bench
            profile,seeds[k]=seed(foot,lg,dat);profiles[k]=profile;cases.extend([(k,foot,lg,g) for g in args.grids]);
    hashes=lambda:{str(p.relative_to(run.ROOT)):digest(p) for p in sorted(deps)}
    before=hashes();results={}
    with tempfile.TemporaryDirectory(prefix='cosmic-masses-') as temp:
        work=Path(temp);binary=work/'solve';subprocess.run(['clang++','-std=c++17','-O3',str(HERE.parent/'evolve.cpp'),'-o',binary],check=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures={pool.submit(calculate,foot,lg,g,profiles[k],benches[k],binary,work):(k,g) for k,foot,lg,g in cases}
            from concurrent.futures import as_completed
            for f in as_completed(futures):
                k,g=futures[f];v=f.result();results[k+'_'+g]=v; print(k,g,[(round(v['third_baryon'][s],4) if v['third_baryon'] else None) for s in ('radius_over_archive','cold_over_compact','local_force_ratio')],flush=True)
    after=hashes()
    changed=[p for p in before if before[p]!=after[p]]
    assert not changed, f"Inputs changed during run: {changed}"
    assert len(results)==len(cases)
    args.out.write_text(json.dumps(dict(contract_sha256=digest(HERE/'CONTRACT.md'),inputs=before,conditioning=seeds,
                                       archive_history_at_z1p10=benches,cases=dict(sorted(results.items()))),allow_nan=False,indent=1)+'\n')


if __name__=='__main__':main()
