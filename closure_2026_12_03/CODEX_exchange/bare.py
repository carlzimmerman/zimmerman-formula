"""Remove the prescribed extra force for the entire evolution. Keep the launch."""
from pathlib import Path
import textwrap
import track
from track import test,infall,isolation
old_launch=isolation.tapered_launch
old_spin=infall.add_spin

def force_off(source):
    src=old_spin(source)
    line='    Background bg'
    assert src.count(line)==1
    return src.replace(line,'    scale=0.;\n'+line)

def off_launch():
    def run(*args,**kwargs):
        for s in old_launch()(*args,**kwargs):
            s['field']=0.
            yield s
    return run

def cases():
    for f in test.FOOTS:
        for peak in (1.65,1.8):
            for sigma in (-30.,-100.):
                for grid,cell in [('base',2.),('fine',1.)]:
                    name,cfg=infall.case(f,peak,sigma,.25,2.,grid=grid,cell=cell)
                    yield name+'_env500_off',dict(cfg,envelope=500.,epochs=[.30,.15,.05,0.])

if __name__=='__main__':
    isolation.tapered_launch=off_launch
    infall.add_spin=force_off
    script=Path(track.__file__).read_text().split("if __name__=='__main__':")[1]
    exec(textwrap.dedent(script),dict(vars(track),cases=cases))
