"""Cold transport and joint observables. Pass a suite name and an output directory."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
from launch import build, launch, native, G, L, free_elements, free_charge

RADII = np.unique(np.r_[np.geomspace(2.,7000.,851), np.arange(10.,31.), 50.,100.,300.])
FOOTS = ('canonical','alt')


def config(foot, mode, amp, sigma, seed=51, grid='base', cell=2., kappa=.5):
    early = mode=='early'
    profile=foot+'_wave_'+('b3_z1' if early else 'b1_z0')
    name=f'{foot}_{mode}_{amp:g}_s{sigma:g}_k{kappa:g}_{grid}_w{cell:g}_n{seed}'
    field={'early':1.,'full':1.,'late':-1.,'off':0.}[mode]
    return name, dict(profile=profile,grid=grid,epochs=[1.10 if early else .30],amp=amp,
                      field=field,sigma=sigma,cell=cell,seed=seed,kappa=kappa)


def suites(group):
    for f in FOOTS:
        if group=='production':
            for mode,amps,sigmas in [
                ('early',[1.],[0.,.1,1.,5.]),
                ('full',[.30 if f=='canonical' else .20],[0.,1.]),
                ('late',[1.20,1.36,1.50],[0.,.1,1.,5.]),
                ('off',[1.36],[0.,1.,5.])]:
                for a in amps:
                    for s in sigmas:
                        yield config(f,mode,a,s)
        elif group=='resolution':
            for mode,amp in [('early',1.),('late',1.36)]:
                for sigma in [0.,1.]:
                    yield config(f,mode,amp,sigma,grid='fine',cell=1.)
                for seed in [127,349]:
                    yield config(f,mode,amp,1.,seed=seed)
                yield config(f,mode,amp,1.,cell=.5)
        elif group=='coefficient':
            for k in [.3,.4,.6,.7]:
                yield config(f,'late',1.36,1.,kappa=k)
        else:
            raise ValueError(group)


def fields(s, config):
    r=RADII
    a=1/(1+s['z'])
    rb,rho=s['rb'],s['rho']
    q,b=s['q'],s['b']
    frac=s['fraction']
    qf,xf,live=free_elements(q,b,s['cap'])
    assert np.isclose(frac*rb*np.diff(qf**3)[live].sum()+s['compact'],frac*rb*q[-1]**3,rtol=1e-11)
    mb=np.array([s['compact']+(1-frac)*native.enclosed(q,b,v,rb)
                 +frac*rb*free_charge(qf,xf,live,v) for v in r])
    particles=s['c']
    x,vr=particles[:,0],particles[:,1]
    angular=particles[:,2:]
    edges=s['edge']
    mass=rho*np.diff(edges**3)
    assert np.isclose(mass.sum(),rho*q[-1]**3,rtol=1e-12)
    lo=(x*edges[:-1]/s['centers'])**3
    hi=(x*edges[1:]/s['centers'])**3
    assert np.all(hi>lo) and abs(b[-1])>r[-1] and hi[-1]>r[-1]**3
    md=np.array([np.sum(mass*np.clip((v**3-lo)/(hi-lo),0,1)) for v in r])
    assert np.min(np.diff(mb))>=-1e-4 and np.min(np.diff(md))>=-1e-4
    mex=mb+md-(rb+rho)*(r/a)**3
    excess=mb-rb*(r/a)**3
    m=np.maximum(abs(excess),1.e-20)
    core=250*(m/5.e10)**(1/6)
    width=core+1430
    scale=s['field']
    if scale<0:
        cos=native.cosmology(config['profile'].split('_')[0])[0]
        scale=float(np.clip(2-cos.Om/(cos.OL*a**3),0.,1.))
    pol=scale*np.sign(excess)*np.sqrt(s['a0']*m/G)*(width*np.arctan(r/width)-core*np.arctan(r/core))
    j=np.linalg.norm(angular,axis=1)
    angular_error=np.linalg.norm((mass[:,None]*angular).sum(0))/max((mass*j).sum(),1.)
    assert angular_error<1e-10 and np.max(s['diag'][1:4])<1e-10
    inside=x<=30
    vt=j/x
    kine=np.sum(mass[inside]*(vr[inside]**2+vt[inside]**2))
    stats=dict(collision_diagnostics=s['diag'].tolist(),global_L_residual=angular_error,
               cold_packets_30kpc=int(inside.sum()),tangential_energy_fraction=(
                   float(np.sum(mass[inside]*vt[inside]**2)/kine) if kine else None),
               capture_loss_Msun_kms2=s['energy']*L.TU**2,field_weight=scale)
    return mb,md,mex,pol,stats


def evolve(work, job):
    name,cfg=job
    s,=launch(work,**cfg)
    mb,md,mex,pol,stats=fields(s,cfg)
    r=RADII
    ix=np.searchsorted(r,[10,20,30])
    ref=s['a0']*.5/cfg['kappa']
    bar=G*mb/r**2
    observed=G*(mb+md+pol)/r**2
    def law(acc):
        return bar/2+np.sqrt(bar**2/4+bar*acc)
    disk=(r>=10)&(r<=30)
    ratio=observed/law(s['a0'])
    arrays=dict(name=name,z=s['z'],compact=s['compact'],mb=mb,md=md,mex=mex,mfield=pol)
    stats.update(name=name,config=cfg,z=s['z'],compact=s['compact'],
                 speed_kms=(np.sqrt(np.maximum(0,observed[ix]*r[ix]))*L.TU).tolist(),
                 force_ratio=ratio[ix].tolist(),reference_ratio=(observed[ix]/law(ref)[ix]).tolist(),
                 effective_kappa=(.5*observed[ix]*(observed[ix]/bar[ix]-1)/ref).tolist(),
                 max_force_error=float(np.max(abs(ratio[disk]-1))),
                 cold_mass=md[ix].tolist(),baryon_mass=mb[ix].tolist())
    print(name,round(s['compact']/1e10,3),int(s['diag'][0]),np.round(ratio[ix],3),flush=True)
    return arrays,stats


def main(group,output):
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as pool:
        tmp=Path(tmp)
        build(tmp)
        jobs=[pool.submit(evolve,tmp,cfg) for cfg in suites(group)]
        data,metrics=zip(*(job.result() for job in jobs))
    np.savez_compressed(output/'snapshots.npz',r=RADII,
                        **{k:np.array([row[k] for row in data]) for k in data[0]})
    (output/'rotation.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main(sys.argv[1],Path(sys.argv[2]))
