"""Finite spherical self-gravitating dust patch, preserving all existing shell weights and crossing forces."""
import inspect
import json
import math
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(HERE.parent/'trajectories'))
import matched
from measure import native, col, XJ
import gcr1_lib as gl

PRIOR=HERE.parents[1]/'resumed/transport/run_001/result.json'


def eds_growing_velocity(delta):
    # Expanding common-bang spherical orbit in matter domination, nonlinear in the enclosed contrast.
    theta=np.linspace(.025,2.8,12001)
    d=4.5*(theta-np.sin(theta))**2/(1-np.cos(theta))**3-1
    ratio=1.5*np.sin(theta)*(theta-np.sin(theta))/(1-np.cos(theta))**2
    assert d[-1]>max(delta) and np.all(np.diff(d)>0)
    return np.interp(delta,np.r_[0.,d],np.r_[1.,ratio])


class Track:
    def __init__(self,foot,factor,width,N):
        self.foot=foot;self.factor=factor;self.width=width;self.N=N
        prior=json.loads(PRIOR.read_text())['footings'][foot]['cells']
        self.seed=min(prior,key=lambda s:abs(s['log10_compact_Msun']-10))['dust_control']['delta_i']
        ns=matched.native_functions()
        pd=json.loads(matched.PD.read_text());self.shares={f:[float(np.median([r['share_over_Mb'] for r in v['share_tables'][k]]))
                    for k in ('z0.0','z1.0')] for f,v in pd.items() if f in ('canonical','alt')}
        self.cap=min(self.shares[foot])*1e10
        edge=np.array(json.loads((XJ/f'shells/xj1_shells_{foot}_M10.json').read_text())['series'])[::-1]
        self.ze=edge[:,1].copy();self.edge=edge[:,7].copy()
        # Target functions are tabulated on a dense redshift grid in the slow era and include both sides of z=1.
        self.zg=np.unique(np.r_[np.linspace(0.,4.4,1001),self.ze[(self.ze>=0)&(self.ze<=4.4)],1-1e-10,1.])
        self.zcrit=matched.brentq(lambda z:(lambda v:v[1]-v[2])(matched.halo(ns,self.shares,foot,1e10,z)),1.01,4.4)
        def compute(z):
            R=float(np.interp(z,self.ze,self.edge));h,_,_=matched.halo(ns,self.shares,foot,1e10,z)
            t=matched.target(ns,foot,1e10,z,R,h);return [t['compact'],t['all_baryon']]
        self.targets=np.array([compute(z) for z in self.zg]).T.copy()
        self.was=np.zeros(N,dtype=bool);self.visited=self.was.copy()
        self.first=False;self.active_dt=0.;self.time=np.zeros(2);self.peak=np.zeros(2);self.flow=np.zeros(3)
        self.series=[];self.last_record=-1.;self.first_hit=[None,None];self.last_hit=[None,None];self.current=np.zeros(2);self.longest=np.zeros(2)
        self.peak_total=np.zeros(2);self.bgmax=0.;self.max_outside=0.;self.spatial_min=math.inf
        self.snapshot={};self.prev_time=None
    def initialize(self,X,r,v,cos,ai,m,core):
        self.Xstock=(3*self.cap/(4*math.pi*cos.rho_d))**(1/3)
        self.delta=self.seed*self.factor*np.exp(-.5*(X/(self.width*self.Xstock))**2)
        if self.factor!=0:
            r[:]/=(1+self.delta)**(1/3)
            v[:]=cos.H(ai)*r*eds_growing_velocity(self.delta)
        assert np.all(np.diff(r)>0)
        self.weight=cos.fd*m;self.core=cos.fd*core
        cum=self.core+np.cumsum(self.weight);prev=cum-self.weight
        self.capped=np.clip(self.cap-prev,0,self.weight)
        assert abs(self.capped.sum()+self.core-self.cap)<.001
        self.cold_frac=cos.fd;self.initial_delta_at_stock=self.seed*self.factor*math.exp(-.5/self.width**2)
        self.central_velocity_deficit=1.-float(eds_growing_velocity(np.array([self.seed*self.factor]))[0])
        self.outer_contrast=self.delta[-1]
    def observe(self,t,r,dtime,cos):
        z=1/cos.a_of_t(t)-1;R=float(np.interp(z,self.ze,self.edge));inside=r<R
        entered=inside&~self.was;leave=self.was&~inside;fresh=entered&~self.visited
        self.visited|=entered;self.was=inside
        if z>self.zcrit:return
        capped=self.core+self.capped[inside].sum();total=self.core+self.weight[inside].sum()
        C=np.array([np.interp(z,self.zg,s) for s in self.targets])
        ratios=capped/C
        if not self.first:
            self.first=True;self.initial=float(capped);self.start_z=z;self.start_time=t;dt=0.
        else:
            dt=dtime*gl.TU
            self.flow+=np.array([self.capped[fresh].sum(),self.capped[entered&~fresh].sum(),self.capped[leave].sum()])
        self.active_dt+=dt
        self.time+=dt*(ratios>=1)
        self.current=np.where(ratios>=1,self.current+dt,0.);self.longest=np.maximum(self.longest,self.current)
        for i in (0,1):
            if ratios[i]>=1:
                if self.first_hit[i] is None:self.first_hit[i]=float(z)
                self.last_hit[i]=float(z)
        self.peak=np.maximum(self.peak,ratios);self.peak_total=np.maximum(self.peak_total,total/C)
        self.max_outside=max(self.max_outside,(total-capped)/total)
        self.bgmax=max(self.bgmax,4*math.pi/3*cos.rho_d*(R*(1+z))**3/C[0])
        if (t-self.start_time)*gl.TU>=self.last_record+.05 or z<1e-10:
            self.series.append([float(z),(t-self.start_time)*gl.TU,float(R),float(capped),float(total),*map(float,C)])
            self.last_record=(t-self.start_time)*gl.TU
    def finish(self,snaps,steps,cos):
        last=self.series[-1];q=last[3];err=q-self.initial-(self.flow[0]+self.flow[1]-self.flow[2])
        assert abs(err)<.003
        archmax=None
        if self.factor==0 and self.N==2000:
            ref=np.load(native.HERE/f'shells/N2_{self.foot}_M10_zi10.npz')
            errr=[float(abs(s['r']-ref[f'r_{z:g}']).max()) for z,s in snaps.items()]
            archmax=max(errr);assert archmax<2e-6,(archmax,errr)
        return dict(foot=self.foot,N=self.N,steps=steps,amplitude_multiplier=self.factor,width_over_Xstock=self.width,
             center_mean_contrast_at_z10=self.seed*self.factor,mean_contrast_at_Xstock=self.initial_delta_at_stock,
             center_inward_peculiar_over_Hr=self.central_velocity_deficit,outermost_mean_contrast=self.outer_contrast,
             Xstock_kpc=self.Xstock,original_cold_stock=self.cap,fixed_unresolved_cold_core=self.core,first_slow_z=self.start_z,
             slow_duration_Gyr=self.active_dt,entry_initial=self.initial,entry_final=q,duration_at_or_above_Gyr=self.time.tolist(),
             longest_consecutive_sampled_Gyr=self.longest.tolist(),first_z_at_target=self.first_hit,last_z_at_target=self.last_hit,
             time_fraction_at_or_above=(self.time/self.active_dt).tolist(),peak_matched_ratios=self.peak.tolist(),peak_all_domain=self.peak_total.tolist(),
             maximum_fraction_from_beyond_stock=self.max_outside,maximum_background_over_compact=self.bgmax,
             endpoint_ratios=[q/last[5],q/last[6]],initial_orbit_archive_linf_kpc=archmax,
             cumulative_first_repeat_exit_Msun=self.flow.tolist(),continuity_error_Msun=err,
             series_columns=['z','time_since_slow_Gyr','R3_kpc','stock_cold_enclosed_Msun','all_domain_cold_enclosed_Msun','compact_target_Msun','all_baryon_target_Msun'],series=self.series)


def run(foot,mult,width,N):
    obs=Track(foot,mult,width,N)
    s=inspect.getsource(native.n2_run)
    marks=[('    eps2 = eps * eps','    obs.initialize(X,r,v,cos,a_i,m,Mcore)\n    eps2 = eps * eps'),
           ('        turned |= v <= 0','        obs.observe(t,r,dt,cos)\n        turned |= v <= 0'),
           ('    o = np.argsort(r)\n    rg =','    return obs.finish(snaps,steps,cos)\n    o = np.argsort(r)\n    rg =')]
    for old,new in marks:
        assert s.count(old)==1,old;s=s.replace(old,new)
    ns=dict(vars(native),obs=obs);exec(compile(s,str(native.HERE/'ned3_shells.py'),'exec'),ns)
    return ns['n2_run'](foot,10.,zi=10.,N=N)


if __name__=='__main__':
    foot,mult,width,N,location=sys.argv[1:]
    Path(location).write_text(json.dumps(run(foot,float(mult),float(width),int(N)),indent=2,allow_nan=False)+'\n')
