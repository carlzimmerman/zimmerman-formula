"""Sensitivity of the 500 kpc tapered launch. Run after isolation."""
from pathlib import Path
import sys
import isolation
from isolation import infall, test

def suites(group):
    assert group == 'env_check'
    for foot in test.FOOTS:
        for amp in (1.65,1.8):
            def row(sigma=-100., **opts):
                name,cfg=infall.case(foot,amp,sigma,.25,2.,**opts)
                return name+'_env500',dict(cfg,envelope=500.)
            yield row(0.)
            for seed in (127,349):
                yield row(seed=seed)
            yield row(grid='fine',cell=1.)
            yield row(grid='soft',cell=1.)
            yield row(0.,grid='fine',cell=1.)
            for k in (.4,.6):
                yield row(kappa=k)

if __name__=='__main__':
    test.suites=suites
    test.build=infall.build
    test.launch=isolation.tapered_launch()
    test.main(sys.argv[1],Path(sys.argv[2]))
