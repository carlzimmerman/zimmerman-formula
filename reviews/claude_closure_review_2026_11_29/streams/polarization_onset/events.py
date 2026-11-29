"""Constitutive domain and finite-stiffness cost on actual event snapshots of a closed dust patch."""
import json
import math
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
PATCH=HERE.parent/'growing_patch'
sys.path.insert(0,str(PATCH))
import evolve
import integer_current
import refined

G=evolve.gl.G
C_LIGHT=299792.458


def inspect_state(track,r,v,t,cos,R,why):
    a=cos.a_of_t(t);z=1/a-1
    a0=evolve.col.a0_of(track.foot)
    dm=track.capped
    live=dm>0
    rs=r[live]; weights=dm[live]
    order=np.argsort(rs,kind='stable')
    radii=rs[order]; cm=np.r_[0.,np.cumsum(weights[order])]
    kinetic=np.r_[0.,np.cumsum(.5*weights[order]*v[live][order]**2)]
    # Test only the local galaxy region, inside the original retained Lagrangian domain.
    hi=min(100.,.60*track.Xstock*a)
    def enclosed(radius):
        idx=np.searchsorted(radii,radius,side='right')
        return track.core+cm[idx],kinetic[idx]
    def bg(radius):return (4*math.pi/3)*cos.rho_d*(radius/a)**3
    def quantities(radius):
        q,k=enclosed(radius);d=q-bg(radius);qlim=a0*radius*radius/G
        surplus=max(0.,d-qlim)
        # mu=1/Mpc = .001/kpc. Both bounds rescale as 1/mu^2.
        hm=3*G*surplus/(1e-6*radius**3)
        e=1.5*G*surplus**2/(1e-6*radius**3)
        return dict(kpc=float(radius),cold_Msun=float(q),background_Msun=float(bg(radius)),y_over_a0=float(d/qlim),
                    mean_delta_h_lower_km2_s2=float(hm),mean_delta_h_lower_over_c2=float(hm/C_LIGHT**2),
                    density_energy_lower_over_interior_cold_kinetic=(float(e/k) if k>0 else None))
    # Each reported interval guarantees the bound for EVERY radius in that interval, including between delta shells.
    # Dropping the fixed core gives an additional independent regularization check.
    def annulus(lo,hi):
        q,_=enclosed(lo);back=bg(hi);qlim=a0*hi*hi/G
        return dict(low_kpc=float(lo),high_kpc=float(hi),y_lower_over_a0=float((q-back)/qlim),
                    y_lower_without_core_over_a0=float((q-track.core-back)/qlim))
    bounds=np.geomspace(1.,hi/1.2,500)
    intervals=[annulus(lo,1.2*lo) for lo in bounds]
    good=[w for w in intervals if w['y_lower_without_core_over_a0']>1]
    points=np.unique(np.r_[radii[(radii>=1.)&(radii<=hi)],np.geomspace(1.,hi,401),hi])
    best=max((quantities(x) for x in points),key=lambda w:w['y_over_a0'])
    # The weakest field on a point between enclosed-mass steps is at its right edge.
    # At each atom check the left trace as well for the absolute-value domain.
    worst_positive=best['y_over_a0']; negative_max=0.
    for x in points:
        i=np.searchsorted(radii,x,side='left')
        y=G*(track.core+cm[i]-bg(x))/(a0*x*x)
        negative_max=max(negative_max,-y)
    fixed=[quantities(x) for x in (1.,2.,3.,5.,10.,20.,30.,50.,R) if 1<=x<=hi]
    # Finite-sized witness for an exclusion at radii at least 3 times the numerical softening if available.
    resolved=[w for w in intervals if w['low_kpc']>=3.]
    strongest=max(resolved,key=lambda w:w['y_lower_without_core_over_a0'])
    most_outer=max(good,key=lambda w:w['high_kpc']) if good else None
    return dict(why=why,z=z,a=a,age_Gyr=t*evolve.gl.TU,R3_kpc=R,inspected_kpc=[1.,hi],
                max_positive_point=best,max_absolute_classical_flux=max(worst_positive,negative_max),negative_flux_magnitude_max=negative_max,
                strongest_resolved_annulus=strongest,outermost_excluded_annulus=most_outer,
                fixed_radii=fixed,core_Msun=track.core)


def run(foot,N):
    original=evolve.Track
    class Probe(original):
        def __init__(self,*args):
            super().__init__(*args);self.events={};self.resolved_starts={}
        def observe(self,t,r,dt,cos):
            super().observe(t,r,dt,cos)
            if 'first_target' in self.events:return
            z=1/cos.a_of_t(t)-1;R=float(np.interp(z,self.ze,self.edge))
            def save(key,why):
                self.events[key]=inspect_state(self,r,self.current_velocity,t,cos,R,why)
            if 'first_tag_order_cross' not in self.events or len(self.resolved_starts)<2:
                inv=np.flatnonzero((np.diff(r)<0)&(self.capped[1:]>0)&(self.capped[:-1]>0))
                if len(inv):
                    if 'first_tag_order_cross' not in self.events:
                        save('first_tag_order_cross',f'first adjacent original live ranks invert, near {r[inv[0]]:.8g} kpc')
                    for cutoff in (2,5):
                        sel=inv[np.minimum(r[inv],r[inv+1])>=cutoff]
                        if len(sel) and cutoff not in self.resolved_starts:
                            self.resolved_starts[cutoff]=True
                            save(f'first_resolved_{cutoff}',f'first inverted adjacent live ranks both at/above {cutoff} kpc')
            if 'first_center' not in self.events and np.any(self.centerflag & (self.capped>0)):
                save('first_center','first live radial orbit crosses the origin')
            if self.first and self.first_hit[0] is not None:
                save('first_target','first time initial stock inside R3 reaches the original compact-source demand')
        def finish(self,*args):
            result=super().finish(*args)
            return dict(foot=foot,N=N,events=self.events,original_control_endpoint_ratios=result['endpoint_ratios'],
                        original_control_peak_ratios=result['peak_matched_ratios'],original_control_first_target_z=result['first_z_at_target'][0])
    evolve.Track=Probe
    source=evolve.inspect.getsource
    class Interceptor:
        @staticmethod
        def getsource(fn):
            s=source(fn);old='        turned |= v <= 0';assert s.count(old)==1
            return s.replace(old,'        obs.current_velocity=v; obs.centerflag=neg\n'+old)
    evolve.inspect=Interceptor
    ref=json.loads((PATCH/('closed_resolution' if foot=='canonical' else 'closed_alt_resolution')/'result.json').read_text())
    out=integer_current.run('closed',foot,ref['amplitude_multiplier'],2,N)
    if N==4000:
        assert np.array_equal(out['original_control_endpoint_ratios'],ref['endpoint_ratios'])
        assert np.array_equal(out['original_control_peak_ratios'],ref['peak_matched_ratios'])
    assert 'first_tag_order_cross' in out['events'] and 'first_target' in out['events']
    return out


if __name__=='__main__':
    foot,N,location=sys.argv[1:];Path(location).write_text(json.dumps(run(foot,int(N)),indent=2,allow_nan=False)+'\n')
