"""Flux and incidence at the physical edge in the specific certified example."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"occupancy"))
import check as occ

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def quantile(x,w,q):
    order=np.argsort(x)
    return float(np.interp(q,np.cumsum(w[order])/np.sum(w),x[order]))

def run():
    file=occ.CLA/"runs/cla2_H_M10.45_s13_N44_e1.npz"
    setup=occ.CLA/"cla2_setup.json"
    reference=HERE.parent/"fed_orbits/results.json"
    arr=json.loads(reference.read_text())["cells"]
    c=next(z for z in arr if (z["group"],z["seed"],z["footing"],z["z"])==("10.45",13,"canonical",.3))
    tar=c["results"][0]
    with np.load(file,allow_pickle=True) as a:
        snap=a["snaps"].item()["z0.3"]; meta=a["meta"].item()
    pos=np.asarray(snap["x"],float)-snap["c"]
    r=np.linalg.norm(pos,axis=1); mass=meta["mass"]; iv=r.argsort()
    mta=np.cumsum(mass[iv])+snap["Mbt"]
    thresh=json.loads(setup.read_text())["rho_ta"]["0.3"]
    i=np.flatnonzero(mta>=thresh*4*np.pi/3*r[iv]**3)[-1]
    within=r<=r[iv[i]]
    rec=occ.xj.X.rec();occ.xj.install();rec["set_z"](.3)
    psi,cold,GM,R,T,S,acc=occ.target(rec,mta[i],.3,"canonical")
    assert abs(R-61.39819)<.00001
    weight=S/mass[within].sum();w=mass*weight
    vel=np.asarray(snap["v"],float)
    centre=r<.1*snap["r200"]
    vel=(vel-np.average(vel[centre],axis=0,weights=mass[centre]))/occ.KMS
    vr=np.einsum("ij,ij->i",vel,pos)/r
    speed=np.linalg.norm(vel,axis=1)
    j=np.linalg.norm(np.cross(vel,pos),axis=1); energy=speed**2/2-psi(r)
    vesc=np.sqrt(2*psi(np.array([R]))[0])
    assert abs(vesc/tar["edge_speed_kms"]-1)<1e-10
    angle=np.arctan2(j/r,-vr)*180/np.pi
    phi_sector=(pos[:,0]>0).astype(int)+2*(pos[:,1]>0)+4*(pos[:,2]>0)
    cuts=np.array([0,15,30,60,90])
    grid=R*np.linspace(0,1,4097)**2
    t=grid*np.sqrt(2*psi(np.maximum(grid,R*1e-16)))/(R*vesc)
    F=rec["F"];mb=S/F["Xsh"]("canonical");rm=np.sqrt(F["G"]*1000*mb/(F["A0MPC"]["canonical"]/1000))
    target_shape=PchipInterpolator(t,mb/(rm**2*np.sqrt(1+4*(grid/rm)**2)))
    u,v=leggauss(128);theta=(u+1)*np.pi/4;qw=v*np.pi/4*np.sin(theta)
    def current(sin_theta):
        return 2*R*vesc*sin_theta/np.pi*float(target_shape(sin_theta*np.sin(theta))@qw)/(1e9*occ.GYR)
    total=current(1);assert abs(total/tar["inward_Msun_per_year"]-1)<1e-8
    theory_bins=np.diff([current(s) for s in np.sin(cuts*np.pi/180)])
    median=brentq(lambda s:current(s)/total-.5,0,1)
    rows=[]
    for width in (.05,.10,.20):
        near=np.abs(r-R)<R*width/2
        inward=near&(vr<0)
        flow=w[inward]*(-vr[inward])*occ.KMS/(width*R*1e6)
        inward_sum=flow.sum()
        def part(mask):return float(flow[mask[inward]].sum())
        octants=np.bincount(phi_sector[inward],weights=flow,minlength=8)
        jack=8/7*(inward_sum-octants)
        row=dict(full_width_over_R=width,full_width_kpc=width*R,n_shell=int(near.sum()),n_in=int(inward.sum()),
                 influx=inward_sum,outflux=float(np.sum(w[near]*np.maximum(vr[near],0))*occ.KMS/(width*R*1e6)),
                 fraction_of_target=inward_sum/total,
                 independent_label_shot_scale=np.sqrt(np.dot(flow,flow)),
                 eight_octant_jackknife_scale=np.sqrt(7/8*np.sum((jack-jack.mean())**2)),
                 effective_incoming_labels=(flow.sum()**2)/np.dot(flow,flow),
                 angular_bins_msun_yr=np.histogram(angle[inward],cuts,weights=flow)[0].tolist(),
                 flux_weighted_median_incidence_deg=quantile(angle[inward],flow,.5),
                 flux_weighted_median_j_over_Rvesc=quantile(j[inward]/(R*vesc),flow,.5),
                 bound=part(energy<0),unbound=part(energy>=0),n_unbound_in=int(np.sum(inward&(energy>=0))),
                 max_energy_over_edge_psi=float(np.max(energy[inward])/(vesc**2/2)),
                 incident_flux_with_edge_kinematically_accessible=part(2*(energy+vesc**2/2)-(j/R)**2>0),
                 flux_weighted_median_speed_over_local_escape=quantile(speed[inward]/np.sqrt(2*psi(r[inward])),flow,.5),
                 has_recorded_inner_pericentre=part(snap["nperi"]>0),
                 has_recorded_three_inner_pericentres=part(snap["nperi"]>=3),
                 bound_with_prior_pericentre=part((energy<0)&(snap["nperi"]>0)),
                 outward_minus_inward_mass_flow=float(np.sum(w[near]*vr[near])*occ.KMS/(width*R*1e6)))
        rows.append(row)

    # Frozen potential event validation. Each particle's total energy bounds its speed
    # by the speed at the origin. The cut excludes labels unable to cover |r-R| in
    # the entire time window. Evaluate positive/negative time separately, retaining
    # the sign of physical dr/dt, and keep labels through radial turning points.
    duration=50.
    psi0=psi(np.array([R*1e-15]))[0]
    max_speed=np.sqrt(2*(energy+psi0))
    use=np.abs(r-R)<=max_speed*occ.KMS*duration
    idx=np.flatnonzero(use)
    def acceleration_vector(x):
        radii=np.linalg.norm(x,axis=1)
        # Tabulate on the range actually used (the exact native formula has joins).
        return x*(force(radii)/radii)[:,None]
    nodes=np.unique(np.r_[np.geomspace(.0001*R,20*T,15000),R,T])
    force=PchipInterpolator(nodes,[acc(s) for s in nodes],extrapolate=False)
    def crossings(h):
        events=[]
        for sgn in (-1,1):
            x=np.column_stack([r[idx],np.zeros(idx.size)])
            v=np.column_stack([vr[idx],j[idx]/r[idx]])
            a=acceleration_vector(x)
            for k in range(round(duration/h)):
                dt=sgn*h*occ.KMS
                v+=a*dt/2; step=v*dt
                # Time inside a step comes from both quadratic chord roots, allowing
                # a grazing orbit to enter and leave in one step. In physical time
                # the inward root has (x+s*step)·v < 0.
                d2=(step*step).sum(axis=1); dot=(x*step).sum(axis=1)
                residual=(x*x).sum(axis=1)-R*R; disc=dot**2-d2*residual
                select=disc>=0
                frac=np.full(idx.size,-1.)
                frac[select]=(-dot[select]-sgn*np.sqrt(disc[select]))/d2[select]
                at=np.flatnonzero((frac>0)&(frac<=1))
                for ii in at:
                    ident=idx[ii];time=sgn*h*(k+frac[ii])
                    events.append((ident,time))
                x+=step;a=acceleration_vector(x);v+=a*dt/2
            assert np.isfinite(x).all()
        return sorted(events)
    events=crossings(.25);half=crossings(.125)
    assert [a for a,b in events]==[a for a,b in half]
    max_time_error=max(abs(x[1]-y[1]) for x,y in zip(events,half))
    assert max_time_error<.002
    event_rows=[]
    for a,b in ((-50,50),(-25,25),(-10,10),(-50,0),(0,50)):
        ids=np.array([ident for ident,time in half if a<=time<b],dtype=int)
        factor=w[ids]/((b-a)*1e6)
        tang=j[ids]/R;sp=np.sqrt(2*(energy[ids]+psi(np.array([R]))[0]))
        ang=np.degrees(np.arcsin(np.clip(tang/sp,0,1)))
        event_rows.append(dict(start_Myr=a,end_Myr=b,in_crossings=len(ids),unique_labels=len(set(ids)),influx=float(factor.sum()),
             unbound_influx=float(factor[energy[ids]>=0].sum()),recorded_inner_pericentre_influx=float(factor[snap["nperi"][ids]>0].sum()),
             angular_bins_msun_yr=np.histogram(ang,cuts,weights=factor)[0].tolist(),
             flux_weighted_median_incidence_deg=quantile(ang,factor,.5)))
    return dict(galaxy=file.name,inputs_sha256={str(p.relative_to(occ.ROOT)):sha(p) for p in (file,setup,reference,Path(occ.__file__))},
        R_kpc=R,softening_kpc=float(snap["eps"]),total_labels=len(r),cold_weight=float(weight),per_label_cold_mass_msun=w[0],
        angular_bin_edges_deg=cuts.tolist(),theory=dict(edge_speed_kms=vesc,influx_Msun_per_year=total,
        angular_bins_msun_yr=theory_bins.tolist(),angular_fraction=(theory_bins/total).tolist(),
        median_incidence_deg=float(np.degrees(np.arcsin(median))),median_j_over_Rvesc=median),
        shell=rows,short_frozen_orbits=event_rows,frozen_candidate_count=idx.size,max_event_time_change_Myr=max_time_error,
        software=dict(python=sys.version.split()[0],numpy=np.__version__))

if __name__=="__main__":print(json.dumps(run(),indent=2,allow_nan=False))
