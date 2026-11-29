"""Search every native slow-era node for simultaneous delivery and a regular softened Gauss trace."""
import math
import json
import sys
from pathlib import Path
import numpy as np
from events import HERE,PATCH,evolve,integer_current,G


def trace(track,r,cos,z,eps=1.):
    active=track.capped>0
    rr=r[active];mass=track.capped[active];order=np.argsort(rr,kind='stable')
    rr=rr[order];m=mass[order];cum=np.cumsum(m)
    a0=evolve.col.a0_of(track.foot);bg=(4*math.pi/3)*G*cos.rho_d*(1+z)**3
    g=G*rr/np.maximum(rr,eps)**3
    outside=g*(track.core+cum)-bg*rr
    inside=g*(track.core+cum-m)-bg*rr
    idx=np.searchsorted(rr,eps,side='right');central=track.core+(cum[idx-1] if idx else 0.)
    return max(abs(G*central/eps**2-bg*eps),max(outside),-min(inside))/a0


def run(foot,N):
    original=evolve.Track
    class Scan(original):
        def __init__(self,*args):
            super().__init__(*args)
            self.regular=0.; self.both=np.zeros(2);self.mind=np.full(2,np.inf);self.best=np.zeros(2)
            self.first_both=[None,None];self.min_state=[None,None];self.nodes=0;self.overlap_longest=np.zeros(2);self.current_dt=np.zeros(2)
        def observe(self,t,r,dt,cos):
            started=self.first;super().observe(t,r,dt,cos)
            if not self.first:return
            z=1/cos.a_of_t(t)-1;R=float(np.interp(z,self.ze,self.edge));q=self.core+self.capped[r<R].sum()
            ratios=q/np.array([np.interp(z,self.zg,y) for y in self.targets])
            alpha=trace(self,r,cos,z);regular=alpha<1
            time=dt*evolve.gl.TU if started else 0.
            self.nodes+=1
            if regular:self.regular+=time;self.best=np.maximum(self.best,ratios)
            for i in range(2):
                if ratios[i]>=1:
                    if alpha<self.mind[i]:self.mind[i]=alpha;self.min_state[i]=[z,float(ratios[i])]
                    if regular:
                        self.both[i]+=time
                        if self.first_both[i] is None:self.first_both[i]=[z,float(ratios[i]),float(alpha)]
                self.current_dt[i]=self.current_dt[i]+time if regular and ratios[i]>=1 else 0.
            self.overlap_longest=np.maximum(self.overlap_longest,self.current_dt)
        def finish(self,*args):
            baseline=super().finish(*args)
            return dict(foot=foot,N=N,total_slow_nodes=self.nodes,slow_duration_Gyr=baseline['slow_duration_Gyr'],regular_duration_Gyr=self.regular,
                        peak_mass_ratio_while_regular=self.best.tolist(),mass_and_regular_duration_Gyr=self.both.tolist(),
                        longest_both_consecutive_Gyr=self.overlap_longest.tolist(),minimum_flux_ratio_while_mass_met=[None if not np.isfinite(v) else float(v) for v in self.mind],
                        minimum_flux_witness=self.min_state,first_simultaneous=self.first_both,known_dust_duration=baseline['duration_at_or_above_Gyr'])
    evolve.Track=Scan
    source='closed_resolution' if foot=='canonical' else 'closed_alt_resolution'
    d=json.loads((PATCH/source/'result.json').read_text());return integer_current.run('closed',foot,d['amplitude_multiplier'],2,N)


if __name__=='__main__':
    f,n,loc=sys.argv[1:];Path(loc).write_text(json.dumps(run(f,int(n)),indent=2,allow_nan=False)+'\n')
