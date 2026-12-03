"""Radial baryon phase sheet coupled to a single-stream nonlinear DBI clock."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"mixed_dbi_evolution"))
from evolution import C, DbiClock, G, ev


def enclosed(x, X, mass, points):
    """Enclosed signed-sheet mass via monotone branches, linear x(X) per interval."""
    change = np.flatnonzero(np.diff(np.sign(np.diff(x))))+1
    result = np.zeros_like(points)
    for lo,hi in zip(np.r_[0,change],np.r_[change,len(x)-1]):
        u, v = x[lo:hi+1], X[lo:hi+1]
        if u[-1]<u[0]: u,v=u[::-1],v[::-1]
        if u[-1]==u[0]:
            result += (mass[hi]-mass[lo])*(points>=abs(u[0]))
        else:
            # The initial parcel mass is piecewise linear in launch volume X³.
            left = np.interp(-points,u,v)
            right = np.interp(points,u,v)
            result += np.abs(np.interp(right**3,X**3,mass)-np.interp(left**3,X**3,mass))
    return result


def run(radius=200., cells=96, bratio=2, eps_cells=.125, base_steps=768,
        step_fraction=.04, box_factor=2, footing="canonical", regularization="uniform",dust_control=False):
    field = DbiClock(footing, radius*box_factor,cells*box_factor)
    X,cos=field.X,field.cos
    B = np.linspace(0.,radius*box_factor,cells*bratio*box_factor+1)
    k = brentq(lambda z:spherical_jn(1,z),4,5)/radius
    baryon_mass = 4*np.pi/3*cos.rhob0*B**3
    inc = 4*np.pi*cos.rhob0*4*B**2*spherical_jn(1,k*B)/k
    inc[cells*bratio:]=0.
    baryon_mass += inc
    assert min(np.diff(baryon_mass))>0
    xb,xc=B.copy(),X.copy()
    pb,pc=np.zeros_like(B),np.zeros_like(X)
    a=ev.AI
    soft=eps_cells*radius/cells
    hl2=cos.H0**2*cos.OL
    events=[]
    start_mass=field.mass[1]
    pmax=field.hsat
    cold_events=0
    baryon_passages=0
    crossed=set()
    weak_last=None
    guards=[1.e-3,1.e-4,1.e-6,1.e-8,1.e-12,1.e-20]
    min_today=np.inf

    def baryons_at(coords):
        # Uniform cores conserve positive mass and match the exterior force.
        def softened(s):
            mf = enclosed(xb,B,baryon_mass,np.maximum(coords,s))
            return mf*np.minimum(1.,(coords/s)**3)
        if regularization=="uniform":return softened(soft)
        if regularization=="mixture":return .5*softened(soft/2)+.5*softened(1.5*soft)
        raise ValueError(regularization)

    def force():
        if dust_control:
            outward=np.zeros(len(xc)-2)
            local=np.diff(X**3)/np.diff(xc**3)
        else:
            outward,local,pi,dn = field.field(a,xc)
        babs = np.abs(xb[1:-1])
        coords=np.r_[babs,xc[1:-1]]
        mb = baryons_at(coords)
        mc=np.interp(coords**3,xc**3,field.mass)
        bg=4*np.pi/3*(cos.nbar0+cos.rhob0)*coords**3
        acc=np.divide(-G*(mb+mc-bg),(a*coords)**2,out=np.zeros_like(coords),where=coords>0)
        split=len(babs)
        return np.sign(xb[1:-1])*acc[:split],acc[split:]+outward,local

    def sample(label):
        pos = a*xc
        raw_b = enclosed(xb,B,baryon_mass,xc)
        dc = field.mass-4*np.pi/3*cos.nbar0*xc**3
        threshold = dc-4*np.pi/3*cos.nbar0*xc**3
        def point(q):
            r=a*q
            bv=enclosed(xb,B,baryon_mass,np.array([q]))[0]-4*np.pi/3*cos.rhob0*q**3
            cv=np.interp(q**3,xc**3,dc)
            pol=np.interp(q**3,xc**3,field.flux)
            gb=G*bv/r**2
            gtot=G*(bv+cv)/r**2
            law=gb/2+np.sqrt(gb**2/4+field.a0*gb)
            needed=(law-gb)*r**2/G
            streams=0
            for target in (q,-q):
                intervals=(np.minimum(xb[:-1],xb[1:])<=target)&(target<np.maximum(xb[:-1],xb[1:]))
                streams+=int(np.sum(intervals))
            return dict(r_kpc=r,baryon_excess_Msun=bv,cold_excess_Msun=cv,polar_Msun=pol,
                        total_g_over_law=gtot/law,required_cold_excess_Msun=needed,
                        supplied_over_required_cold=cv/needed,
                        cold_faces_inside=int(np.searchsorted(pos,r,side="right")-1),baryon_radial_streams=streams)
        ids=np.flatnonzero(threshold[1:]>0)+1
        edge=None
        if len(ids) and 8<=ids[-1]<len(xc)-1:
            j=ids[-1]
            frac=threshold[j]/(threshold[j]-threshold[j+1])
            edge=point(((1-frac)*xc[j]**3+frac*xc[j+1]**3)**(1/3))
        jj=np.searchsorted(pos,.05*a*radius)
        compact=2*G*(raw_b[1:]+field.mass[1:])/(pos[1:]*C**2)
        peak_motion=max(max(abs(cos.H_of_a(a)*a*xb+pb/a)),max(abs(cos.H_of_a(a)*pos+pc/a)))/C
        inner=min(min(abs(xb[xb!=0])),xc[1],soft/2)
        grid=np.geomspace(inner,xc[-1],max(2,int(np.ceil(np.log(xc[-1]/inner)/np.log(1.15)))+1))
        mass=baryons_at(grid)+np.interp(grid**3,xc**3,field.mass)
        # The sources are uniform inside grid[0]. Bound each exterior shell by
        # placing its entire nonnegative mass at its inner radius.
        phi=G*(1.5*mass[0]/grid[0]+np.sum(np.maximum(0,np.diff(mass))/grid[:-1]))/(a*C**2)
        turns=np.flatnonzero(np.diff(np.sign(np.diff(xb)))!=0)+1
        return dict(label=label,a=a,z=1/a-1,clock_center_radius_kpc=pos[1],cold_J=(xc[1]/X[1])**3,
                    minimum_cold_volume_J=float(np.min(np.diff(xc**3)/np.diff(X**3))),
                    max_raw_compactness_on_clock_faces=float(max(compact)),max_abs_physical_v_over_c=peak_motion,
                    cold_smallest_gap_index=int(np.argmin(np.diff(xc))),
                    central_abs_potential_upper_over_c2=phi,baryon_center_passages=baryon_passages,
                    negative_signed_baryon_intervals=int(np.sum(np.diff(xb)<0)),
                    signed_baryon_turning_points=len(turns),
                    outermost_signed_turn_radius_over_soft=max(abs(xb[turns]),default=0.)/soft,
                    distinct_baryon_faces_through_center=len(crossed),
                    inner=point(xc[jj]),at_10_kpc=point(10/a),at_30_kpc=point(30/a),
                    edge=edge,minimum_D_over_mean=float(local.min()))

    def certificate():
        # Physical radius obeys R''=-G(Mc+Mb)/R²+H_L²R+A before rank loss.
        # |A1| <= 4 hsat/R from the discrete enthalpy jump and R2>R1.
        pos=a*xc
        vel=cos.H_of_a(a)*pos+pc/a
        r=pos[1]
        gm=G*start_mass
        if not (vel[1]<0 and 4*pmax*r+hl2*r**3<gm/2):
            return None
        time_bound=r/abs(vel[1])
        gap=np.min(np.diff(pos[1:]))
        margin=gap/4
        min_r=pos[2]-margin
        accel=G*(baryon_mass[-1]+field.mass[-1])/min_r**2 + hl2*(pos[-1]+margin)+8*pmax/gap
        motion=(np.max(abs(vel[2:]))+cos.H_of_a(a)*margin)*time_bound+.5*accel*time_bound**2
        if motion>=margin:return None
        dz=cos.H_of_a(a)*time_bound/a
        return dict(r_kpc=r,inward_v_kms=-vel[1],pressure_to_gravity_bound=4*pmax*r/gm,
                    first_cold_cell_Msun=start_mass,cold_cell_compactness=2*gm/(r*C**2),
                    remaining_time_upper_kpc_per_kms=time_bound,remaining_time_upper_years=time_bound*977792221.68,
                    redshift_drop_upper_from_this_state=dz,other_face_motion_over_margin=motion/margin)

    ab,ac,local=force()
    for iteration in range(50000):
        min_today=min(min_today,local.min()/a**3)
        peak_speed=max(max(abs(cos.H_of_a(a)*a*xb+pb/a)),max(abs(cos.H_of_a(a)*a*xc+pc/a)))/C
        if .004<peak_speed<.01:
            snap=sample("late weak snapshot")
            if snap["central_abs_potential_upper_over_c2"]<.001:weak_last=snap
        cap=certificate()
        if cap:
            events.append(sample("cold central focus trapped"))
            cold_events=1
            break
        if a>=1:
            events.append(sample("today"));break
        h=min((1-ev.AI)/base_steps,1-a)
        drift=1/(a**3*cos.H_of_a(a))
        delta=np.diff(pc)*drift
        neg=delta<0
        if np.any(neg):h=min(h,step_fraction*np.min(np.diff(xc)[neg]/(-delta[neg])))
        dv=abs(pb)*drift
        moving=dv>0
        if np.any(moving):
            h=min(h,step_fraction*np.min(np.maximum(abs(xb[moving]),soft)/dv[moving]))
        if h<=0: raise ArithmeticError("nonpositive step")
        bh,ch=pb.copy(),pc.copy()
        bh[1:-1]+=.5*h*ab/cos.H_of_a(a)
        ch[1:-1]+=.5*h*ac/cos.H_of_a(a)
        mid=a+h/2
        db=h/(mid**3*cos.H_of_a(mid))
        bn,cn=xb+bh*db,xc+ch*db
        if np.min(np.diff(cn))<=0:
            raise ArithmeticError("unresolved cold crossing in drift")
        hits=np.flatnonzero(xb[1:]*bn[1:]<0)+1
        xb,xc,pb,pc=bn,cn,bh,ch
        a+=h
        ab,ac,local=force()
        pb[1:-1]+=.5*h*ab/cos.H_of_a(a)
        pc[1:-1]+=.5*h*ac/cos.H_of_a(a)
        baryon_passages+=len(hits)
        crossed.update(int(i) for i in hits)
        if len(hits) and baryon_passages==len(hits):events.append(sample("first baryon face passed center"))
        jac=(xc[1]/X[1])**3
        if guards and jac<=guards[0]:events.append(sample(f"J below {guards.pop(0)}"))
    else:raise ArithmeticError("iteration cap")
    return dict(footing=footing,Rkpc=radius,cells=cells,bratio=bratio,eps_cells=eps_cells,base_steps=base_steps,
                step_fraction=step_fraction,box_factor=box_factor,kernel=regularization,
                seed_cold_Msun=field.mass[cells],seed_baryon_Msun=baryon_mass[cells*bratio],
                steps=iteration,end_z=1/a-1,first_cold_foci_in_semidiscrete_trap=cold_events,
                baryon_center_passages=baryon_passages,endpoint=cap,events=events,min_D_over_today_mean=min_today,
                last_low_speed=weak_last,dust_control=dust_control,max_constraint_relative=field.max_resid)
