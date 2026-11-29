"""Long-accumulator current ledger and an explicit closed-stock gravitating control."""
import json
from pathlib import Path
import sys
import numpy as np
import evolve
import extent


def run(kind,foot,mult,width,N):
    base=evolve.Track
    class Precise(base):
        def __init__(self,*args):
            super().__init__(*args)
            self.flow=np.zeros(3,dtype=np.longdouble)
        def initialize(self,X,r,v,cos,ai,m,core):
            super().initialize(X,r,v,cos,ai,m,core)
            if kind=='closed':
                # All available cold and its associated diffuse baryons are retained.
                # Collapse the original central baryon seed out of the SAME baryons.
                # Omitted exterior labels now carry zero gravitating and counted mass.
                self.gravity_factor=1-1e10/(self.cap/cos.fd)
                before=self.capped.sum()+self.core
                assert abs(before-self.cap)<.001
                m[:]=self.gravity_factor*self.capped/cos.fd
                self.core_gravity=self.gravity_factor*core
                self.weight=self.capped.copy()
                assert abs(m.sum()+self.core_gravity+1e10-self.cap/cos.fd)<.001
        def finish(self,*args):
            self.flow=np.asarray(self.flow,dtype=float)
            out=super().finish(*args)
            if kind=='closed':
                out['closed_stock']=True
                out['matter_mass_scale_after_baryon_transfer']=self.gravity_factor
                out['gravitating_mass_including_point_Msun']=self.cap/self.cold_frac
            return out
    evolve.Track=Precise
    if kind=='extended':return extent.run(foot,mult,width,N)
    if kind=='closed':
        original=evolve.inspect.getsource
        class Source:
            @staticmethod
            def getsource(fn):
                s=original(fn)
                old='    eps2 = eps * eps'
                assert s.count(old)==1
                return s.replace(old,old+'\n    Mcore=obs.core_gravity')
        evolve.inspect=Source
    return evolve.run(foot,mult,width,N)


if __name__=='__main__':
    kind,foot,mult,width,N,loc=sys.argv[1:]
    Path(loc).write_text(json.dumps(run(kind,foot,float(mult),float(width),int(N)),indent=2,allow_nan=False)+'\n')
