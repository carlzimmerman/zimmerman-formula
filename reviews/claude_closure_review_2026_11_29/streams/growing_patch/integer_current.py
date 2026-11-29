"""Recompute the mass ledger with integer per-shell crossing multiplicities."""
from pathlib import Path
import json
import math
import sys
import numpy as np
import evolve
import refined


def run(kind,foot,mult,width,N):
    original=evolve.Track
    class ExactCounts(original):
        def initialize(self,*args):
            super().initialize(*args)
            self.counts=np.zeros((3,self.N),dtype=np.int64)
        def observe(self,t,r,dt,cos):
            started=self.first;old=self.was
            fresh=~self.visited if started else None
            super().observe(t,r,dt,cos)
            if started:
                enter=self.was&~old
                self.counts[0]+=enter&fresh
                self.counts[1]+=enter&~fresh
                self.counts[2]+=old&~self.was
        def finish(self,*args):
            self.flow=np.array([math.fsum(count*self.capped) for count in self.counts])
            return super().finish(*args)
    evolve.Track=ExactCounts
    return refined.run(kind,foot,mult,width,N)


if __name__=='__main__':
    kind,foot,mult,width,N,loc=sys.argv[1:]
    Path(loc).write_text(json.dumps(run(kind,foot,float(mult),float(width),int(N)),indent=2,allow_nan=False)+'\n')
