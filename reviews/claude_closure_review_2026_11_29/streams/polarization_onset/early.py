"""Finite-time kinetic continuation of the actual closed patch from first shell-order crossing."""
import json
import math
import sys
from pathlib import Path
import numpy as np
from events import HERE, PATCH, evolve, integer_current, G


class Found(Exception):
    pass


def snapshot(foot,N,trigger):
    original=evolve.Track
    class Capture(original):
        def observe(self,t,r,dt,cos):
            super().observe(t,r,dt,cos)
            active=self.capped>0
            crossing=np.any(np.diff(r[active])<0)
            if (trigger=='first' and crossing) or (trigger=='late' and self.first and self.first_hit[0] is not None):
                raise Found(self,t,r[active].copy(),self.vel[active].copy(),self.capped[active].copy(),cos)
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
    except Found as event:return event.args
    raise RuntimeError('requested event absent')


def gravity_states(r,m,eps):
    order=np.argsort(r,kind='stable')
    rr=r[order];mm=m[order];sum_m=np.cumsum(mm);mid=sum_m-.5*mm
    # Species initially coincide. Use the common average of both one-sided gravity traces.
    ties=np.flatnonzero(np.diff(rr)==0.)
    if len(ties):
        starts=ties[np.r_[True,np.diff(ties)>1]];ends=ties[np.r_[np.diff(ties)>1,True]]+1
        vals=.5*(sum_m[starts]-mm[starts]+sum_m[ends])
        if np.all(ends==starts+1):
            mid[starts]=vals;mid[ends]=vals
        else:
            for l,h,v in zip(starts,ends,vals):mid[l:h+1]=v
    effective=np.empty_like(r)
    effective[order]=mid
    return effective*r/np.maximum(r,eps)**3


def forces(t,rc,rb,mc,mb,cos,core,total_core,foot,eps,lam):
    a=cos.a_of_t(t);a0=evolve.col.a0_of(foot);H02=cos.H0**2
    r=np.r_[rc,rb];m=np.r_[mc,mb];soft=np.maximum(r,eps)
    hom=(cos.OL-cos.Or*a**-4)*H02
    grav=-G*1e10*r/(r*r+1.)**1.5-G*(gravity_states(r,m,eps)+total_core*r/soft**3)+hom*r
    # Exact Gauss source outside eps. Inside use precisely the effective mass
    # implied by N2's harmonic cold gravity G M(<r) r/eps^3.
    order=np.argsort(rc,kind='stable');rs=rc[order];ws=mc[order];cum=np.cumsum(ws)
    F=G*rs/np.maximum(rs,eps)**3
    background=(4*math.pi/3)*G*cos.rho_d*a**-3
    right=F*(core+cum)-background*rs
    left=F*(core+cum-ws)-background*rs
    i=np.searchsorted(rs,eps,side='right');q_at_eps=core+(cum[i-1] if i else 0.)
    y_eps=G*q_at_eps/eps**2-background*eps
    pos=int(np.argmax(right));neg=int(np.argmin(left))
    test=[(abs(right[pos])/a0,rs[pos],right[pos]/a0),(abs(left[neg])/a0,rs[neg],left[neg]/a0),
          (abs(y_eps)/a0,eps,y_eps/a0)]
    maximum,r_where,signed=max(test)
    if lam and maximum>=1:
        return None,(float(maximum),float(r_where),float(signed))
    if lam:
        mid=.5*(right+left)
        extra=np.empty_like(mid);extra[order]=a0*mid/(a0-np.abs(mid))
        grav[:len(rc)]+=extra
    return (grav[:len(rc)],grav[len(rc):]),(float(maximum),float(r_where),float(signed))


def run(foot,N,trigger,lam,eta,eps):
    track,t,rc,v,mc,cos=snapshot(foot,N,trigger)
    rb=rc.copy();vb=v.copy();vc=v.copy()
    mb=(track.gravity_factor/cos.fd-1)*mc
    assert np.all(mb>0)
    core=track.core;total_core=track.core_gravity
    start=t;end=cos.t_of_a(1.);time_q=0.;peak_q=0.;nstep=0;hist=[];next_report=0.;max_ratio=0.;max_at=None
    state,branch=forces(t,rc,rb,mc,mb,cos,core,total_core,foot,eps,lam)
    def row(t,r,branch):
        a=cos.a_of_t(t);z=1/a-1;R=float(np.interp(z,track.ze,track.edge))
        cold=float(core+mc[r<R].sum()) if R>=eps else None
        target=float(np.interp(z,track.zg,track.targets[0])) if 0<=z<=track.zcrit else None
        return dict(dt_Gyr=(t-start)*evolve.gl.TU,z=z,R3_kpc=R,cold_inside_Msun=cold,
                    compact_target_Msun=target,ratio=cold/target if target and cold else None,
                    max_abs_y_over_a0=branch[0],max_at_kpc=branch[1],signed_flux_at_max=branch[2])
    initial=row(t,rc,branch);last=initial
    guard_retries=0;cause='immediate outside regular branch' if state is None else 'present epoch'
    minimum_step=math.inf
    while t<end-1e-12 and state is not None:
        ac,ab=state;sc=np.maximum(rc,eps);sb=np.maximum(rb,eps)
        # As in N2 but both material components set the step and have separate accelerations.
        dt=min(eta*np.min(sc/np.maximum(abs(vc),1e-6)),eta*np.min(sb/np.maximum(abs(vb),1e-6)),
               eta*np.sqrt(np.min(sc/np.maximum(abs(ac),1e-12))),eta*np.sqrt(np.min(sb/np.maximum(abs(ab),1e-12))),
               .001/evolve.gl.TU,end-t)
        dt0=dt
        while True:
            hc=vc+.5*dt*ac;hb=vb+.5*dt*ab
            xc=rc+dt*hc;xb=rb+dt*hb;neg=xc<0;xc[neg]*=-1;hc[neg]*=-1;neg=xb<0;xb[neg]*=-1;hb[neg]*=-1
            new,b=forces(t+dt,xc,xb,mc,mb,cos,core,total_core,foot,eps,lam)
            if new is not None:break
            guard_retries+=1;dt*=.5
            if dt<max(1e-11,1e-6*dt0):
                cause='regular branch boundary under timestep refinement';break
        if new is None:break
        rc,rb=xc,xb;t+=dt
        vc=hc+.5*dt*new[0];vb=hb+.5*dt*new[1];state=new;branch=b;nstep+=1
        minimum_step=min(minimum_step,dt)
        if branch[0]>max_ratio:max_ratio=branch[0];max_at=row(t,rc,branch)
        last=row(t,rc,branch)
        if last['ratio'] is not None:
            peak_q=max(peak_q,last['ratio']);time_q+=float(last['ratio']>=1)*dt*evolve.gl.TU
        if last['dt_Gyr']>=next_report or t>=end-1e-12:
            hist.append(last);next_report=last['dt_Gyr']+.20
        if nstep>=1000000:
            cause='one-million-step computation bound';break
    return dict(foot=foot,N=N,trigger=trigger,polarized=bool(lam),eta=eta,softening_kpc=eps,steps=nstep,stop=cause,
                start=initial,last_regular=last,peak_branch=max_at,peak_slow_enclosed_over_target=peak_q,
                sampled_slow_time_at_target_Gyr=time_q,guard_retries=guard_retries,min_step_Gyr=(minimum_step*evolve.gl.TU if nstep else None),
                active_cold_Msun=float(mc.sum()+core),total_gravitating_Msun=float(mc.sum()+mb.sum()+total_core+1e10),
                history=hist)


if __name__=='__main__':
    f,N,trigger,lam,eta,eps,loc=sys.argv[1:]
    Path(loc).write_text(json.dumps(run(f,int(N),trigger,int(lam),float(eta),float(eps)),indent=2,allow_nan=False)+'\n')
