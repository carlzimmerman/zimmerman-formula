"""Rerun joint scoring on fully evolved material-only controls and audit force shares."""
import json
import sys
from pathlib import Path
import numpy as np
from judge import HERE,lens,rotation

def main():
    survey=lens.run(['trade','bare'])
    s=rotation.load_sparc()
    src=dict(np.load(HERE/'bare/snapshots.npz'))
    assert not np.any(src['mfield'])
    r=src['r']
    ix=(r>=10)&(r<=30)
    r=r[ix]
    rows=[]
    for i in range(0,len(src['compact']),4):
        name=str(src['name'][i])
        snap=survey['snapshots'][name]
        ref=survey['snapshots'][name.replace('_off_z','_z')]
        st=survey['stacks'][ref['cases']['central']['stack']]
        pred=snap['prediction']['full']
        frozen=lens.score(st['data'],st['cov'],pred)['full']
        m=src['compact'][i+3]
        g=rotation.G*(src['mb'][i+3,ix]+src['md'][i+3,ix])/r**2
        v=rotation.compare(s,m,np.log10(r),np.log10(rotation.G*m/r**2),np.log10(g))
        own=snap['cases']['central']['scores']['full']['full']
        bias=10**v['speed']['mean_dex']-1 if v['speed']['n'] else None
        slope=float(np.median(list(v['slope_error'].values()))) if v['slope_error'] else None
        rows.append(dict(name=name,Q_same_lenses=frozen,Q_own=own,
                         masses=[src['compact'][i],m],n=v['speed']['n'],bias=bias,slope=slope))
    out=dict(off=rows,max_late_field_force_fraction={},diagnostics={})
    for k in ('track','trade','bare'):
        a=dict(np.load(HERE/k/'snapshots.npz'))
        select=a['z']==0
        field=a['mfield'][select][:,ix]
        mat=(a['mb']+a['md'])[select][:,ix]
        out['max_late_field_force_fraction'][k]=float((field/(mat+field)).max())
        stats=json.loads((HERE/k/'rotation.json').read_text())
        q=np.array([x['collision_diagnostics'] for x in stats])
        out['diagnostics'][k]=dict(max_scaled_event_residuals=q[:,1:4].max(axis=0).tolist(),
            max_global_L_residual=max(x['global_L_residual'] for x in stats))
    assert len(rows)==16
    return out

if __name__=='__main__':
    (Path(sys.argv[1])/'scores.json').write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n')
