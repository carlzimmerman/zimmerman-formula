"""Repeat a fixed four-way challenge to the present-day speed excess."""
from pathlib import Path
import track
from track import test,infall

def cases():
    for f in test.FOOTS:
        for peak in (1.65,1.8):
            for sigma in (-30.,-100.):
                for spin in (2.,4.):
                    for grid,cell in [('base',2.),('fine',1.)]:
                        name,cfg=infall.case(f,peak,sigma,.25,spin,grid=grid,cell=cell)
                        yield name+'_env500',dict(cfg,envelope=500.,epochs=[.30,.15,.05,0.])

if __name__=='__main__':
    script=Path(track.__file__).read_text().split("if __name__=='__main__':")[1]
    import textwrap
    exec(textwrap.dedent(script),dict(vars(track),cases=cases))
