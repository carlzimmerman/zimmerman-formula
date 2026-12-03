"""Recompute the main results from derived observations with no external catalog.
Run once with --export OUTPUT_DIR to build the small archive from local data.
"""
from pathlib import Path
import sys
import json
import numpy as np
from rotation import compare as rot
from lensing import compare as shear
ROOT=Path(__file__).resolve().parent
SUITES=('track','trade','bare','replicate')

def export(folder):
    from judge import lens
    d=lens.run(SUITES)
    stacks={s['compact']:d['stacks'][s['cases']['central']['stack']] for s in d['snapshots'].values()}
    ids,obs=rot.load_sparc()
    np.savez_compressed(folder/'endpoints.npz',ids=ids,obs=obs,mass=list(stacks),
        **{key:np.array([st[key] for st in stacks.values()]) for key in ('n','data','cov')})

def check(folder):
    def read(path):return json.loads((ROOT/path).read_text())
    obs=dict(np.load(folder/'endpoints.npz'))
    stacks={mass:(n,d,c) for mass,n,d,c in zip(obs['mass'],obs['n'],obs['data'],obs['cov'])}
    shear.checks()
    rot.controls()
    scores={}
    for x in read('joint/scores.json')+read('seeds/scores.json'):
        f,amp,s,eta,grid,*seed=x['case']
        name=f"{f}_late_{amp}_s{-s}_k0.5_{grid}_w{2 if grid=='base' else 1}_n{seed[0] if seed else 51}_f0.25_imp_t{eta}_env500_z0.3"
        scores[name]=x['own']
    for x in read('remove/scores.json')['off']:
        scores[x['name']]=dict(Q=x['Q_own'],bias=x['bias'],slope=x['slope'],n=x['n'])
    assert len(scores)==84
    seen=set()
    for suite in SUITES:
        a=dict(np.load(ROOT/suite/'snapshots.npz'))
        r=a['r']
        use=(r>=10)&(r<=30)
        curves=shear.table(r,(a['mex']+a['mfield'])[::4])
        for j,curve in enumerate(curves):
            i=j*4
            m,b=a['compact'][[i,i+3]]
            name=str(a['name'][i])
            seen.add(name)
            ref=scores[name]
            n,d,c=stacks[m]
            pred=shear.area_mean(curve,shear.EDGES[3:-1],shear.EDGES[4:])
            Q=shear.quadratic(d-pred,c)
            if 'lenses' in ref: assert n==ref['lenses']
            total=sum(a[k][i+3,use] for k in ('mb','md','mfield'))
            v=rot.compare((obs['ids'],obs['obs']),b,np.log10(r[use]),
                          np.log10(rot.G*b/r[use]**2),np.log10(rot.G*total/r[use]**2))
            assert v['speed']['n']==ref['n']
            V=10**v['speed']['mean_dex']-1
            S=np.median(list(v['slope_error'].values()))
            np.testing.assert_allclose([Q,V,S],[ref[k] for k in ('Q','bias','slope')],
                                       rtol=1e-7,atol=1e-9)
    assert len(seen)==84
    print("Verified shear, rotation amplitude and slope for all 84 distinct histories.")

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--export':
        folder=Path(sys.argv[2])
        export(folder)
    else:
        folder=ROOT/'portable'
    check(folder)
