"""Conservative all-label mass bound over native KDK drifts, knots and reflected overshoots."""
import inspect
import json
import sys
from pathlib import Path
import numpy as np
from measure import Ledger, native


class Guard(Ledger):
    def start(self):
        self.previous_z=10.;self.submax=0.;self.number=0;self.reflected=0;self.knots=0;self.largest_rank=0.
    def bound(self,t,ti,r,old,dM,MX,cos,rw,hit):
        z=1/cos.a_of_t(t)-1
        end=float(np.interp(z,self.z,self.edge))
        if z<=4.4 and self.previous_z<=4.4:
            self.number+=1
            # extrema of the interpolated aperture also include every table knot inside the step.
            low=min(self.Rprev,end);hi=max(self.Rprev,end)
            i0,i1=np.searchsorted(self.z,[z,self.previous_z])
            if i1>i0:
                knots=self.edge[i0:i1];low=min(low,float(knots.min()));hi=max(hi,float(knots.max()));self.knots+=i1-i0
            rmin=np.minimum(r,old)
            if np.any(hit):
                # Unreflected KDK trial endpoint lies on the other side of the native wall.
                # Including it also covers a continuous bounce at the wall itself.
                rmin[hit]=np.minimum(rmin[hit],2*rw[hit]-r[hit]);self.reflected+=1
            eligible=rmin<=hi
            self.largest_rank=max(self.largest_rank,MX[eligible].max(initial=0.))
            upper=float(dM[eligible].sum())/self.target(low)
            self.submax=max(self.submax,upper)
        self.Rprev=end;self.previous_z=z
    def finish_guard(self):
        assert 0<self.submax<1 and self.knots>100 and self.number>10000
        return dict(foot=self.fp,N=len(self.inside),maximum_mass_ratio_ever_possible_in_native_drift=self.submax,
                active_steps=self.number,active_steps_with_wall_reflection=self.reflected,interior_table_knots=int(self.knots),
                largest_possible_entry_rank_Msun=self.largest_rank,cap_floor_Msun=self.cap)


def run(foot,N):
    obs=Guard(foot,N);obs.start()
    s=inspect.getsource(native.n1_run)
    old='        nsteps += 1';assert s.count(old)==1;s=s.replace(old,old+'\n        obs.bound(t,ti,r,r_old,dM,MX,cos,rw,hit)')
    old='    fb = s["omega_b"] / s["omega_d"]';assert s.count(old)==1;s=s.replace(old,'    return obs.finish_guard()\n'+old)
    ns=dict(vars(native),obs=obs);exec(compile(s,native.__file__,'exec'),ns)
    return ns['n1_run'](foot,10.,N=N,zs=[])


if __name__=='__main__':Path(sys.argv[3]).write_text(json.dumps(run(sys.argv[1],int(sys.argv[2])),indent=2,allow_nan=False)+'\n')
