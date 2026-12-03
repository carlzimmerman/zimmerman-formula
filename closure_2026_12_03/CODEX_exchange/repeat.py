"""Sensitivity tests selected from the infall rotation results."""
from pathlib import Path
import sys

import infall
from infall import test


def suites(group):
    assert group == 'repeat'
    for foot in test.FOOTS:
        for amp in (1.65,1.8):
            def trial(sigma=-100.,**options):
                return infall.case(foot,amp,sigma,.25,2.,**options)
            for seed in (127,349):
                yield trial(seed=seed)
            yield trial(cell=.5)
            yield trial(grid='fine',cell=1.)
            yield trial(grid='soft',cell=1.)
            yield trial(sigma=0.,grid='fine',cell=1.)
            for k in (.4,.6):
                yield trial(kappa=k)
            for z in (.35,.25):
                name, cfg=trial()
                yield name+f'_z{z}',dict(cfg,epochs=[z])
        yield infall.case(foot,1.725,-100.,.25,2.)


if __name__=='__main__':
    test.suites=suites
    test.build=infall.build
    test.main(sys.argv[1],Path(sys.argv[2]))
