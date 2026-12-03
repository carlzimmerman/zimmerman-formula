"""Delayed width response, conditional on the same z=10 launch."""
from concurrent.futures import ThreadPoolExecutor
import inspect
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
import collapse
import width
from finite import replace


def load_response(work):
    data = np.fromfile(work/'state.flux')
    rad, mass = data[1:].reshape(-1,2).T
    assert np.all(np.diff(rad)>0) and rad[-1]>6000 and np.isfinite(data).all()
    def extra(r,a0):
        m = np.interp(r,rad,mass) + data[0]*(np.asarray(r)>=2.)
        return width.ns['effective_mass'](r,m,a0)
    return extra


def build(folder):
    (folder/'contrast.hpp').write_bytes((collapse.HERE/'history.hpp').read_bytes())
    ctx = dict(vars(collapse), HERE=folder, load_response=load_response)
    builder = replace(inspect.getsource(collapse.build), "    source = folder/",
        "    after = after.replace('return out.good()?', 'grav.save(argv[3]); return out.good()?')\n"
        "    source = folder/")
    body = inspect.getsource(collapse.case)
    body = replace(body,'slope = factor*X','slope = factor')
    body = replace(body,'    def read(r):','    added = load_response(work)\n    def read(r):')
    body = replace(body,'response(flux,slope,a0)*r**2/G','added(r,a0)')
    body = replace(body,'r*r/G * response(G*(mb-md/X)/(r*r),slope,a0)','added(r,a0)')
    # Delay zero means instantaneous response. Check against width_run below.
    body = body[:body.index('    if factor==0')] + body[body.index('    print(work.name'):]
    exec(compile(builder+body,'history integration','exec'),ctx)
    ctx['build'](folder)
    return ctx['case']


def main():
    ref = json.loads((collapse.HERE/'width_run/collapse.json').read_text())
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        solve = build(folder)
        tasks = [(foot,tau,g) for foot in ('canonical','alt')
                 for tau in (0,1,4,8) for g in ('base','fine')]
        with ThreadPoolExecutor(3) as pool:
            jobs = [pool.submit(solve,folder,*entry) for entry in tasks]
            runs = [j.result() for j in jobs]
    for row in runs:
        row.pop('slope')
        row['tau_Gyr'] = row.pop('factor')
        if row['tau_Gyr']==0:
            control = next(c for c in ref if c['foot']==row['foot']
                           and c['grid']==row['grid'] and c['response']=='finite')
            assert abs(row['compact']/control['compact']-1)<.01
            assert np.allclose(row['lensing'][1]['full'],control['lensing'][1]['full'],rtol=.02)
    Path(sys.argv[1]).write_text(json.dumps(runs,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
