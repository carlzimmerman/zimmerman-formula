"""Mass entering, returning and leaving a moving material aperture on the original N1 sheet."""
import argparse
import inspect
import json
import math
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
NED=ROOT/'closure_2026_11_20/NED3_native_layout_audit'
CSD=ROOT/'closure_2026_11_14/CSD1_charge_delivery_at_the_caustic'
XJ=ROOT/'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface'
BUDGET=HERE.parents[1]/'rule6/diffuse_budget.json'
sys.path.insert(0,str(NED))
import ned3_shells as native
import col1_lib as col


class Ledger:
    def __init__(self, foot, N):
        law=json.loads((CSD/f'runs/csd1_{foot}_M10_N2400.json').read_text())
        arch=np.array(law['series']); cols=law['series_cols']
        def field(k):return arch[:,cols.index(k)]
        xj=np.array(json.loads((XJ/f'shells/xj1_shells_{foot}_M10.json').read_text())['series'])
        np.testing.assert_allclose(xj[:,7],field('R_3_kpc'),atol=2e-9,rtol=1e-10)
        self.z=xj[::-1,1].copy();self.edge=xj[::-1,7].copy()
        self.archive_t=field('t_since_start_gyr');self.archive_Q=field('Claw_k3')*field('D_k3')
        self.archive_D=field('D_k3')
        self.bins=[];self.curr=np.zeros(4);self.sums=np.zeros(4)
        self.ever=np.zeros(N,dtype=bool);self.inside=self.ever.copy()
        self.q=0.;self.bin0=None;self.peak=0.;self.peak_bracket=0.;self.minD=math.inf
        self.peak_exc=0.;self.first_tag=None;self.active_time=0.;self.hit_time=0.;self.tprev=0.;self.Rprev=0.
        self.count=0;self.fp=foot;self.iarch=0;self.control=[];self.max_balance=0.;self.max_jitter=0.;self.peak_sample=None
        self.duration_certified=0.;self.last_bin_time=0.;self.q_init_window=None
        self.grid=1e10; self.a0=col.a0_of(foot)
        groups=json.loads(BUDGET.read_text())['groups']
        self.cap=min(g['rows'][0]['available_cold_Msun']/g['rows'][0]['compact_Msun'] for g in groups if g['footing']==foot)*self.grid
    def target(self,r):
        if r==0:return 0.
        gn=col.G*self.grid*r/(r*r+1)**1.5
        return 2*r*r*self.a0/(col.G*(1+math.sqrt(1+4*self.a0/gn)))
    def update(self,t,ti,r,old,dM,MX,cos):
        a=cos.a_of_t(t);z=1/a-1; elapsed=(t-ti)*col.TU
        R=float(np.interp(z,self.z,self.edge))
        now=r<R; changed=now!=self.inside
        prev=self.q; inflow=0.
        if changed.any():
            ii=np.flatnonzero(changed); inside=now[ii]; enter=ii[inside]; leave=ii[~inside]
            fresh=~self.ever[enter]; additions=dM[enter]; inflow=float(additions.sum())
            vals=np.array([additions[fresh].sum(),additions[~fresh].sum(),dM[leave].sum(),
                           additions[r[enter]>=old[enter]].sum()])
            self.curr+=vals;self.sums+=vals;self.ever[enter]=True
            self.q+=inflow-vals[2];self.inside=now
        if R>0 and self.first_tag is None:self.first_tag=elapsed
        target=self.target(R);D=self.q/target if target else 0.
        dt=elapsed-self.tprev
        first=self.bin0 is None and z<=4.4
        if first:
            self.bin0=elapsed;self.last_bin_time=elapsed;self.start_sums=self.sums.copy();self.q_init_window=self.q
            self.curr[:]=0.;self.qbin=self.q
        if self.bin0 is not None:
            # Within a step, piecewise-linear sampled shell positions plus a linear edge
            # have at most one crossing each. Below we also give temporal subsampling tests.
            bg=4*math.pi/3*cos.nbar0*(R/a)**3
            exc=(self.q-bg)/target
            self.peak_exc=max(self.peak_exc,exc)
            if D>self.peak:
                self.peak=D;self.peak_sample=[elapsed,z,R,self.q,target]
            self.minD=min(self.minD,D)
            if not first:
                self.active_time+=dt
                self.hit_time+=dt*float(D>=1)
                minmass=self.target(min(R,self.Rprev))
                if minmass:
                    upper=(prev+inflow)/minmass
                    self.peak_bracket=max(self.peak_bracket,upper)
                    if upper<1:self.duration_certified+=dt
            if elapsed-self.last_bin_time>=.05 or z<1e-9:
                qdirect=float(dM[now].sum()); dq=qdirect-self.qbin
                err=abs(dq-(self.curr[0]+self.curr[1]-self.curr[2]))
                self.max_balance=max(self.max_balance,err)
                self.bins.append([elapsed,z,R,qdirect,target,bg,*self.curr.tolist(),err])
                self.qbin=qdirect;self.last_bin_time=elapsed;self.curr[:]=0.
        while self.iarch<len(self.archive_t) and elapsed>=self.archive_t[self.iarch]-1e-12:
            if z<4.4:
                self.control.append(abs(self.q-self.archive_Q[self.iarch])/target)
            self.iarch+=1
        self.Rprev=R;self.tprev=elapsed;self.count+=1
    def finish(self,MX,dM):
        final=self.bins[-1]
        vals=self.sums-self.start_sums
        assert self.max_balance<.001 and abs(self.q-float(dM[self.inside].sum()))<.001
        assert abs(self.active_time-self.duration_certified)<1e-10
        return dict(fpid=self.fp,N=len(dM),steps=self.count,window_start_Gyr=self.bin0,window_duration_Gyr=self.active_time,
             boundary_first_nonzero_Gyr=self.first_tag,minimum_ratio=self.minD,maximum_ratio=self.peak,maximum_excess_ratio=self.peak_exc,
             peak_time_z_R_Q_C=self.peak_sample,maximum_within_step_ratio_bound=self.peak_bracket,fraction_step_time_meeting=self.hit_time/self.active_time,
             fully_excluded_step_fraction=self.duration_certified/self.active_time,window_initial_mass=self.q_init_window,
             final_mass=self.q,final_target=final[4],final_background=final[5],window_mass_counts=vals.tolist(),max_bin_balance_Msun=self.max_balance,
             relative_label_mass_above_floor_cap=float(dM[self.ever&(MX>self.cap)].sum()/self.cap),cap_floor_Msun=self.cap,
             max_initial_enclosed_mass_rank_entered_Msun=float(MX[self.ever].max()),largest_archived_fraction_difference=max(self.control),
             bins_columns=['end_Gyr_since_zi','z','R3_kpc','enclosed_cold_Msun','target_softened_Msun','homogeneous_cold_Msun',
                          'first_entry_Msun','repeat_entry_Msun','outward_Msun','entries_physically_noninward_Msun','mass_closure_error_Msun'],bins=self.bins)


def run(foot,N):
    ledger=Ledger(foot,N)
    source=inspect.getsource(native.n1_run)
    marker='        nsteps += 1'
    assert source.count(marker)==1
    source=source.replace(marker,marker+'\n        audit.update(t,ti,r,r_old,dM,MX,cos)')
    marker='    fb = s["omega_b"] / s["omega_d"]'
    assert source.count(marker)==1
    source=source.replace(marker,'    return audit.finish(MX,dM)\n'+marker)
    scope=dict(vars(native),audit=ledger)
    exec(compile(source,str(NED/'ned3_shells.py'),'exec'),scope)
    return scope['n1_run'](foot,10.,zs=[],N=N)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('foot',choices=('canonical','alt'));ap.add_argument('N',type=int);ap.add_argument('out',type=Path)
    args=ap.parse_args();args.out.write_text(json.dumps(run(args.foot,args.N),indent=2,allow_nan=False)+'\n')
