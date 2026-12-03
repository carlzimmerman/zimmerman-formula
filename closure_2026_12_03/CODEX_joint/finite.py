"""Re-run the archived contrast integrator with the curvature-field response.

Only the source, coupling and extra field differ. The replacements are made
in temporary build inputs and asserted unique to protect the controls.
"""
from pathlib import Path
import inspect
import json
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import collapse


def replace(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def effective_mass(r, mb, a0):
    m = np.maximum(np.abs(mb), 1e-30)
    core = 250*(m/5e10)**(1/6)
    x = r/core
    return (np.sign(mb)*np.sqrt(m*a0/collapse.G)*core
            * (6.5*np.arctan(x/6.5)-np.arctan(x)))


def make_solver(tmp):
    s = (collapse.HERE/'contrast.hpp').read_text()
    s = replace(s,'(1.+total_ratio)*G*r*excess','G*r*excess')
    s = replace(s,'for (State *sheet : {&dark, &bary})','for (State *sheet : {&bary})')
    start = s.index('                double p = slope*y;')
    stop = s.index('                double correction =')
    s = s[:start]+"""
                if (y == 0. || r == 0.) continue;
                double m = y*r*r/G;
                double core = 250.*std::sqrt(std::cbrt(m/5.e10));
                double z = r/core;
                double p = std::sqrt(y*a_scale)*(6.5*std::atan(z/6.5)-std::atan(z))/z;
"""+s[stop:]
    (tmp/'contrast.hpp').write_text(s)
    namespace = dict(vars(collapse), HERE=tmp, effective_mass=effective_mass)
    # Keep original mesh, launch, capture, mass and projection checks.
    case = inspect.getsource(collapse.case)
    case = replace(case,'response(flux,slope,a0)*r**2/G',
                   'effective_mass(r,bar-rb*(r/a)**3,a0) if factor else 0.')
    case = replace(case,'r*r/G * response(G*(mb-md/X)/(r*r),slope,a0)',
                   'effective_mass(r,mb-rb*(r/a)**3,a0) if factor else np.zeros_like(r)')
    exec(compile(inspect.getsource(collapse.build)+case, 'finite integration', 'exec'), namespace)
    namespace['build'](tmp)
    return namespace['case']


def main():
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        solve = make_solver(tmp)
        tasks = [(foot, 1, grid) for foot in ('canonical','alt')
                 for grid in ('base','fine','soft')]
        tasks.append(('canonical',0,'base'))
        with ThreadPoolExecutor(3) as pool:
            jobs = [pool.submit(solve,tmp,*task) for task in tasks]
            results = [j.result() for j in jobs]
    for row in results:
        row.pop('slope')
        row['response'] = 'finite' if row.pop('factor') else 'off'
    Path(sys.argv[1]).write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
