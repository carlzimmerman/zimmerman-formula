"""Continue the candidate to the SPARC epoch on the identical trajectory."""
from pathlib import Path
import sys
import tempfile
import json
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import isolation
from isolation import infall, test

def cases():
    for f in test.FOOTS:
        for sigma in (-100.,0.):
            for grid, cell in [('base',2.),('fine',1.)]:
                name,cfg=infall.case(f,1.8,sigma,.25,2.,grid=grid,cell=cell)
                yield name+'_env500',dict(cfg,envelope=500.,epochs=[.30,.15,.05,0.])

def track(work, job):
    key,cfg=job
    results=[]
    for s in isolation.tapered_launch()(work,**cfg):
        name=key+'_z'+str(s['z'])
        # Bind just this primitive state to the usual diagnostic routine.
        import types
        evaluate=types.FunctionType(test.evolve.__code__,
                       dict(test.evolve.__globals__,launch=lambda *args,**kwargs:[s]))
        arrays,stats=evaluate(work,(name,cfg))
        inside=s['c'][:,0]<=30
        mass=s['rho']*np.diff(s['edge']**3)
        if not results:
            first=inside.copy()
        stats['fraction_initial_inner_packets_inside_now']=float(mass[inside & first].sum()/mass[first].sum())
        results.append((arrays,stats))
    return results

if __name__=='__main__':
    output=Path(sys.argv[2])
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(4) as pool:
        work=Path(tmp)
        infall.build(work)
        tracks=list(pool.map(lambda job:track(work,job),cases()))
    data,metrics=zip(*[row for rows in tracks for row in rows])
    np.savez_compressed(output/'snapshots.npz', r=test.RADII,
                        **{k:np.array([row[k] for row in data]) for k in data[0]})
    (output/'rotation.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
