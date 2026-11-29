"""Extend the outer N2 grid at its original logarithmic spacing; unchanged inner nodes and force."""
import json
import math
from pathlib import Path
import sys
import numpy as np
import evolve


def run(foot,mult,width,N):
    original=evolve.Track
    class Extended(original):
        def initialize(self,X,r,v,cos,ai,m,core):
            self.N=len(X);self.was=np.zeros(self.N,dtype=bool);self.visited=self.was.copy()
            super().initialize(X,r,v,cos,ai,m,core)
    class Source:
        @staticmethod
        def getsource(fn):
            source=base(fn)
            marker='    X = np.geomspace(Xmin, Xmax, N)'
            assert source.count(marker)==1
            return source.replace(marker, marker+'\n    spacing = math.log(Xmax/Xmin)/(N-1)\n'
                  +'    extra = math.ceil(math.log(4.)/spacing)\n'
                  +'    X = np.r_[X, X[-1]*np.exp(spacing*np.arange(1, extra+1))]\n    N=len(X); Xmax=X[-1]')
    base=evolve.inspect.getsource
    evolve.Track=Extended;evolve.inspect=Source
    result=evolve.run(foot,mult,width,N)
    result['original_inner_grid_size']=N
    return result


if __name__=='__main__':
    foot,mult,width,N,loc=sys.argv[1:]
    Path(loc).write_text(json.dumps(run(foot,float(mult),float(width),int(N)),indent=2,allow_nan=False)+'\n')
