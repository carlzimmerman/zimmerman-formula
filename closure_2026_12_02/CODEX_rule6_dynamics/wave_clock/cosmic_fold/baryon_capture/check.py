"""Physical-radius baryon capture, one common prescription for both CLASS launches."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import run as native
from run import L,MB,ROOT,G

TABLE=HERE.parents[1]/"initial_spectrum/profiles"
NAMES=["canonical_wave_b1_z0","canonical_wave_b3_z1"]
EPOCHS=(1.10,0.)
BASE=(3200,1.,2.,.001);FINE=(6400,.5,2.,.0005);SOFT=(6400,.5,1.,.0005)
CASES=[(name,rc,key,grid) for name in NAMES for rc,key,grid in [
    (0.,"baseline",BASE),(1.,"baseline",BASE),(2.,"baseline",BASE),(4.,"baseline",BASE),
    (2.,"fine",FINE),(2.,"smallsoft",SOFT)]]
CASES+=[("homogeneous",2.,"control",(800,2.,2.,.002))]
MSUN_KMS2_ERG=1.98847e43


def archive(m,z):
    """Use XJ1's interior log-log interpolation on its pre-existing mass anchors."""
    if m<=0:return None
    ms=[];radii=[]
    for p in native.XJ.glob("xj1_shells_canonical_M*.json"):
        ms.append(float(p.stem.split("_M")[-1])); series=np.asarray(json.loads(p.read_text())['series'])
        radii.append(np.interp(z,series[::-1,1],series[::-1,7]))
    order=np.argsort(ms);ms=np.array(ms)[order];radii=np.array(radii)[order]
    lm=math.log10(m)
    if lm<ms[0] or lm>ms[-1]:return None
    if np.any(radii<=0):return float(np.interp(lm,ms,radii))
    return float(10**np.interp(lm,ms,np.log10(radii)))


def free_elements(q,positions,captured):
    """Free owner-half intervals with affine signed positions."""
    qnode=np.empty(2*len(q)-1);xnode=np.empty_like(qnode)
    qnode[::2]=q;qnode[1::2]=(q[:-1]+q[1:])/2.
    xnode[::2]=positions;xnode[1::2]=(positions[:-1]+positions[1:])/2.
    free=np.empty(len(qnode)-1,dtype=bool)
    free[::2]=~captured[:-1];free[1::2]=~captured[1:]
    return qnode,xnode,free


def free_charge(ql,xx,free,r):
    v=np.diff(xx);y=xx[:-1]
    l=np.divide(-r-y,v,out=np.zeros_like(v),where=v!=0)
    h=np.divide(r-y,v,out=np.zeros_like(v),where=v!=0)
    d=np.diff(ql);lo=ql[:-1]+np.clip(np.minimum(l,h),0,1)*d
    hi=ql[:-1]+np.clip(np.maximum(l,h),0,1)*d
    hi=np.where((v==0)&(np.abs(y)<r),ql[1:],hi)
    return float(np.sum(((hi-lo)*(lo**2+lo*hi+hi**2))[free]))


def count(xx,live,r):
    return int(np.sum((((xx[1:]<r)!=(xx[:-1]<r)).astype(int)+
                       ((xx[1:]< -r)!=(xx[:-1]< -r)).astype(int))[live]))


def geometric_edge(x,live):
    # At a free endpoint stream count may change by one. Classify only an
    # interior local maximum with five and seven true signed preimages.
    dx=np.diff(x);s=np.sign(x[1:-1])
    pair=live[1:]&live[:-1]
    high=pair&(dx[:-1]*s>0)&(dx[1:]*s<0)
    low=pair&(dx[:-1]*s<0)&(dx[1:]*s>0)
    ends=np.flatnonzero(np.r_[False,live]!=np.r_[live,False])
    maxima=np.abs(x[1:-1][high])
    events=np.unique(np.r_[0.,maxima,np.abs(x[1:-1][low]),np.abs(x[ends])])
    for r in np.sort(maxima)[::-1]:
        i=np.searchsorted(events,r)
        if i==0 or i==len(events)-1:continue
        hi=(r+events[i+1])/2.;lo=(r+events[i-1])/2.
        if (count(x,live,hi),count(x,live,lo))==(5,7):return float(r)
    return None


def measure_case(task,solver,baseline,folder):
    name,rc,key,grid=task
    runid=f'{name}_rc{rc:g}_{key}';temp=folder/runid;temp.mkdir()
    n,dr,eps,dt=grid
    cos,time,scale,_=native.cosmology('canonical')
    ai=1/11;ti=float(time(ai));tf=float(time(1.))
    rho=4*np.pi/3*cos.nbar0;rb=4*np.pi/3*cos.rhob0;xm=(MB/rho)**(1/3)
    q=np.linspace(0,8*xm,n+1);ext=8*np.diff(q)[0]
    q=np.r_[q,np.arange(q[-1]+ext,32*xm+ext*.1,ext)];n=len(q)
    if name=='homogeneous':
        xc=xb=q.copy();pc=pb=0*q
    else:
        inp=np.genfromtxt(TABLE/(name+'.csv'),delimiter=',',names=True)
        def col(k):return np.interp(q,inp['q_kpc'],inp[k])
        xb=q*(1-col('delta_b')/3);xc=q*(1-col('delta_J')/3)
        pb=ai*col('vb_kms')/L.TU;pc=ai*col('vJ_kms')/L.TU;pb[0]=pc[0]=0.
    tcheck=np.array([time(1/(1+z)) for z in EPOCHS])
    times=np.unique(np.r_[ti,np.arange(ti+.1,tf-.0000001,.1),tcheck,tf])
    with (temp/'input').open('w') as stream:
        print(n,dt,dr,eps,G,rho,rb/rho,rc,ti,cos.H0/L.TU,cos.Om,file=stream)
        np.savetxt(stream,np.c_[q,xc,pc,xb,pb],fmt='%.17g')
    np.savetxt(temp/'times',times,fmt='%.17g')
    subprocess.run([solver,temp/'input',temp/'times',temp/'state'],check=True)
    data=np.memmap(temp/'state',dtype=float,mode='r',shape=(len(times),3*n+2))
    if rc==0.:
        original=(temp/'input').read_text().splitlines();original[0]+=' 0'
        (temp/'legacy').write_text('\n'.join(original)+'\n')
        subprocess.run([baseline,temp/'legacy',temp/'times',temp/'orig'],check=True)
        known=np.memmap(temp/'orig',mode='r',dtype=float,shape=(len(times),3*n))
        # The original C study evolves exactly the same cosmological force and time mesh.
        duplicate=float(np.max(np.abs(known[:,:2*n]-data[:,:2*n])))
        assert duplicate<1e-6
    else: duplicate=None
    masses=data[:,-2];kin=data[:,-1];assert np.all(np.diff(masses)>=0) and np.all(np.diff(kin)>=0)
    assert masses[0]==kin[0]==0
    if name=='homogeneous': assert masses[-1]==0 and np.max(abs(data[-1,:n]-q))<1e-6
    qedge=np.r_[q[0],(q[:-1]+q[1:])/2,q[-1]]
    w=rb*np.diff(qedge**3);a0=L.a0_of('canonical')
    def law(b,r):return math.hypot(.5*b,r*math.sqrt(b*a0/L.G))-.5*b
    def snap(j):
        t=times[j];a=scale(t);z=1/a-1
        cx,bb=data[j,:n]*a,data[j,n:2*n]*a; cap=data[j,2*n:3*n]>0.
        qf,xf,live=free_elements(q,bb,cap)
        m=float(masses[j]);weighted=np.sum(w[cap])
        assert abs(m-weighted)<1e-9*max(m,1)
        remaining=rb*np.sum(np.diff(qf**3)[live])
        assert abs(m+remaining-rb*q[-1]**3)<2e-15*rb*q[-1]**3
        br=geometric_edge(xf,live)
        cr=native.edge(cx);cr=cr[0] if cr else None
        host_r=archive(m,z)
        def sample(r):
            if not r:return None
            c=native.enclosed(q,cx,r,rho);bd=rb*free_charge(qf,xf,live,r)
            bc=m if r>=rc else 0.;bt=bc+bd
            expected=law(m,r) if m>0 else None
            return dict(radius_kpc=r,cold_Msun=c,diffuse_baryon_Msun=bd,compact_enclosed_Msun=bc,
                        baryon_streams=count(xf,live,r),cold_streams=native.crossings(cx,r),
                        compact_target_Msun=expected,cold_over_compact=(c/expected if expected else None),
                        excess_cold_over_compact=((c-rho*(r/a)**3)/expected if expected else None),
                        force_over_measured_law=(c+bt)/(bt+law(bt,r)) if bt>0 else None,
                        cold_over_baryon=c/bt if bt>0 else None)
        measured=sample(host_r)
        return dict(z=float(z),age_Gyr=t,assembled_Msun=m,compared_to_reference_mass=m/MB,
                    radiated_energy_erg=float(kin[j])*L.TU**2*MSUN_KMS2_ERG,
                    incoming_rms_kms=math.sqrt(2*kin[j]/m)*L.TU if m else None,
                    n_captured_labels=int(sum(cap)),first_captured_age_Gyr=float(np.min(data[j,2*n:3*n][cap])) if np.any(cap) else None,
                    baryon_third=sample(br),cold_third=sample(cr),at_host_archive=measured,
                    host_quarter=sample(host_r/4) if host_r else None,host_half=sample(host_r/2) if host_r else None,
                    at_fixed_reference=sample(archive(MB,z)))
    out=[snap(int(np.argmin(abs(times-t)))) for t in tcheck]
    return runid,dict(grid=grid,capture_kpc=rc,launch=name,baseline_max_comoving_position_diff=duplicate,
                      baryon_box_stock=rb*q[-1]**3,epochs=out)


def matched_apertures(results,folder):
    # Use the same launch, mesh, softening, step and output times for the causal comparison.
    cos,time,scale,_=native.cosmology('canonical')
    rho=4*np.pi*cos.nbar0/3; rb=4*np.pi*cos.rhob0/3
    for name in NAMES:
        td=folder/(name+'_rc0_baseline');q=np.loadtxt(td/'input',skiprows=1,usecols=0)
        times=np.loadtxt(td/'times'); n=len(q)
        no=np.memmap(td/'state',mode='r',dtype=float,shape=(len(times),3*n+2))
        for cfg in results.values():
            if cfg['launch']!=name or cfg['grid']!=BASE or not cfg['capture_kpc']: continue
            for epoch in cfg['epochs']:
                actual=epoch['at_host_archive']
                if not actual: continue
                j=int(np.argmin(abs(times-epoch['age_Gyr'])));a=scale(times[j]);r=actual['radius_kpc']
                c=native.enclosed(q,no[j,:n]*a,r,rho);b=native.enclosed(q,no[j,n:2*n]*a,r,rb)
                epoch['no_capture_same_aperture']=dict(cold_Msun=c,baryon_Msun=b,
                    evolved_cold_over_no_capture=actual['cold_Msun']/c,
                    evolved_baryon_over_no_capture=(actual['diffuse_baryon_Msun']+actual['compact_enclosed_Msun'])/b,
                    no_capture_cold_over_baryon=c/b)
    return results


def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--jobs',type=int,default=4);args=ap.parse_args()
    inputs=[Path(__file__),HERE/'capture.cpp',HERE/'CONTRACT.md',HERE.parent/'evolve.cpp',Path(native.__file__),
            native.KD,*[TABLE/(n+'.csv') for n in NAMES],*sorted(native.XJ.glob('xj1_shells_canonical_M*.json'))]
    sha=lambda p:sha256(p.read_bytes()).hexdigest()
    before={str(i.relative_to(ROOT)):sha(i) for i in inputs}
    with tempfile.TemporaryDirectory(prefix='cosmic-baryon-capture-') as d:
        scratch=Path(d);solver=scratch/'sink';base=scratch/'legacy'
        for src,out in [(HERE/'capture.cpp',solver),(HERE.parent/'evolve.cpp',base)]:
            subprocess.run(['clang++','-std=c++17','-O3',str(src),'-o',str(out)],check=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            out=dict(pool.map(lambda t:measure_case(t,solver,base,scratch),CASES))
        matched_apertures(out,scratch)
    for k,r in out.items():
        s=r['epochs'][-1];g=s['at_host_archive'] or {};print(k,s['assembled_Msun'],g.get('cold_over_compact'),flush=True)
    assert before=={str(i.relative_to(ROOT)):sha(i) for i in inputs}
    (HERE/'results.json').write_text(json.dumps(dict(input_sha256=before,cases=out),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
