"""Target-conditioned turn-on when the full inner source also meets a regularity criterion."""
import json
from pathlib import Path
import sys
import numpy as np
import early
from events import PATCH, evolve, integer_current


def snapshot(foot,N,level):
    from overlap import trace
    original=evolve.Track
    class Capture(original):
        def observe(self,t,r,dt,cos):
            super().observe(t,r,dt,cos)
            if not self.first:return
            z=1/cos.a_of_t(t)-1;R=float(np.interp(z,self.ze,self.edge))
            q=self.core+self.capped[r<R].sum()
            if q>=np.interp(z,self.zg,self.targets[0]) and trace(self,r,cos,z)<float(level):
                active=self.capped>0
                raise early.Found(self,t,r[active].copy(),self.vel[active].copy(),self.capped[active].copy(),cos)
    evolve.Track=Capture
    old=evolve.inspect.getsource
    class Source:
        @staticmethod
        def getsource(fn):
            s=old(fn);key='        turned |= v <= 0';assert s.count(key)==1
            return s.replace(key,'        obs.vel=v\n'+key)
    evolve.inspect=Source
    ref=json.loads((PATCH/('closed_resolution' if foot=='canonical' else 'closed_alt_resolution')/'result.json').read_text())
    try:integer_current.run('closed',foot,ref['amplitude_multiplier'],2,N)
    except early.Found as event:return event.args
    raise RuntimeError('no admissible delivery event')


if __name__=='__main__':
    f,n,cap,eta,loc=sys.argv[1:]
    early.snapshot=snapshot
    out=early.run(f,int(n),cap,1,float(eta),1.)
    Path(loc).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
