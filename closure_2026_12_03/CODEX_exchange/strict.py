"""Replace the shell collision with the physical central-impulse operator."""
from pathlib import Path
import subprocess
import sys
import launch
import test_halos as test


def build(work):
    head, _ = (launch.PARENT/'partial/partial.cpp').read_text().split('int main(int argc,char **argv)')
    (work/'capture_helpers.hpp').write_text(head)
    source=(launch.HERE/'evolve.cpp').read_text()
    assert source.count('#include "scatter.hpp"')==1
    (work/'evolve.cpp').write_text(source.replace('#include "scatter.hpp"','#include "impulse.hpp"'))
    subprocess.run(['clang++','-O3','-std=c++17','-I',launch.HERE,'-I',launch.PARENT/'partial',
                    work/'evolve.cpp','-o',work/'evolve'],check=True)


def case(*args,fraction=.9,**kwargs):
    name,cfg=test.config(*args,**kwargs)
    return name+f'_f{fraction:g}_imp',dict(cfg,fraction=fraction)


def suites(group):
    for f in test.FOOTS:
        if group=='strict':
            for amp in (1.20,1.36,1.50):
                for s in (1.,5.,-10.,-100.):
                    yield case(f,'late',amp,s)
            for s in (1.,5.):
                yield case(f,'early',1.,s)
            yield case(f,'late',1.36,0.)
        elif group=='capture':
            for amp in (1.36,1.50,1.65):
                for s in (0.,1.,-10.,-100.):
                    yield case(f,'late',amp,s,fraction=.45)
        elif group=='strict_check':
            for mode,amp in [('early',1.),('late',1.36)]:
                for seed in (127,349):
                    yield case(f,mode,amp,1.,seed=seed)
                yield case(f,mode,amp,1.,grid='fine',cell=1.)
                yield case(f,mode,amp,1.,cell=.5)
        else:
            raise ValueError(group)


if __name__=='__main__':
    test.suites=suites
    test.build=build
    test.main(sys.argv[1],Path(sys.argv[2]))
