"""Check the spherical delivery results, fixed-aperture fluxes and source versions."""
import argparse
import hashlib
import json
import platform
from pathlib import Path
import numpy as np
import scipy
from sphere import HERE,INPUT,STOCK,folds
from sweep import CASES


def read(path):
    return json.loads(path.read_text())


def nearest(rows,t):
    return min(rows,key=lambda row:abs(row["time"]-t))


def main(scratch,out):
    paths=sorted((HERE/'run').glob('*.json'))
    cases={p.stem:read(p) for p in paths if p.stem not in ('husimi','comparison')}
    primary=cases['higher']
    target=primary['fixed_target_fraction']
    unit=primary['R0_kpc']
    assert cases['no_g']['samples']==[]
    assert all(j['max_norm_error']<1e-9 for j in cases.values())
    assert set(cases)==set(CASES)
    rows={}
    for k,j in cases.items():
        samples=j['samples']
        resolved=[s for s in samples if s['points_across']>=8]
        crossings=[s for s in resolved if s['cold_over_fixed']>=1]
        rows[k]=dict(nu_kpc_kms=j['eps']*unit*j['v_unit_kms'],
                     mass_eV=6.582119569e-16*299792.458**2/(3.085677581491367e16*j['eps']*unit*j['v_unit_kms']),
                     first_resolved=resolved[0] if resolved else None,
                     first_over_target=crossings[0] if crossings else None,
                     end_fixed=j['history'][-1]['cold_native_radius'],
                     end_ray=samples[-1] if samples else None,
                     energy=j['max_fractional_energy_drift'],uv=j['max_spectral_top_fifth'])
    fixed=[]
    for a,b in [(2.45,2.50),(2.45,2.55),(2.50,2.55),(2.55,2.75)]:
        s1,s2=[nearest(primary['samples'],t) for t in (a,b)]
        rr=[s1['r3'],s2['r3']]
        arrays=[]
        for t,s in [(a,s1),(b,s2)]:
            state=np.load(scratch/f't{t:.3f}.npz')
            assert abs(folds(state['ray'])[0]-s['r3'])<1e-12
            r=state['r']; w=r[0]*abs(state['u'])**2
            arrays.append(np.interp(rr,r,np.cumsum(w)-.5*w))
        aa,bb=arrays
        growth=bb[1]-aa[0]
        swept=((aa[1]-aa[0])+(bb[1]-bb[0]))/2
        flow=((bb[0]-aa[0])+(bb[1]-aa[1]))/2
        assert abs(flow+swept-growth)<1e-14
        fixed.append(dict(start=a,end=b,r_start_kpc=rr[0]*unit,r_end_kpc=rr[1]*unit,
                          increase_in_targets=growth/target,swept_in_targets=swept/target,
                          net_fixed_increase_in_targets=flow/target,swept_fraction=swept/growth,
                          inner_fixed_growth_in_targets=(bb[0]-aa[0])/target,
                          outer_fixed_growth_in_targets=(bb[1]-aa[1])/target))
    for t in [2.45,2.55,2.75,2.90]:
        p=nearest(primary['samples'],t)
        h=nearest(cases['high']['samples'],t)
        assert abs(h['cold_over_fixed']/p['cold_over_fixed']-1)<.01
        assert abs(h['r3']/p['r3']-1)<.015
    def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
    sources=[INPUT,STOCK,Path(__file__).resolve(),HERE/'sphere.py',HERE/'sweep.py',HERE/'husimi.py',*paths]
    result=dict(cases=rows,moving=fixed,sources={str(p.relative_to(HERE.parents[3])):digest(p) for p in sources},
                versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('primary_snapshots',type=Path)
    p.add_argument('--out',type=Path,default=HERE/'comparison.json')
    args=p.parse_args();main(args.primary_snapshots,args.out)
