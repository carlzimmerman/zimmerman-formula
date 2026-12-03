"""Sensitivity to how far the initial cosmological overdensity extends."""
import inspect
from pathlib import Path
import sys
import infall
import launch
from infall import test


def suites(group):
    assert group=='isolation'
    for foot in test.FOOTS:
        for amp in (1.65,1.8):
            for width in (500.,1000.,2000.,4000.):
                name,cfg=infall.case(foot,amp,-100.,.25,2.)
                yield name+f'_env{width:g}',dict(cfg,envelope=width)
        name,cfg=infall.case(foot,1.8,-100.,.25,2.,grid='fine',cell=1.)
        yield name+'_env1000',dict(cfg,envelope=1000.)


def tapered_launch():
    src=inspect.getsource(launch.launch)
    assert src.count('amp*np.interp')==2
    src=src.replace('work, profile,','work, envelope, profile,')
    src=src.replace('        position=','        taper=1/(1+(np.maximum(labels-2000.,0.)/envelope)**4)\n        position=')
    src=src.replace('amp*np.interp','amp*taper*np.interp')
    env=vars(launch).copy()
    exec(compile(src,'compensated initial displacement','exec'),env)
    return env['launch']


if __name__=='__main__':
    test.suites=suites
    test.build=infall.build
    test.launch=tapered_launch()
    test.main(sys.argv[1],Path(sys.argv[2]))
