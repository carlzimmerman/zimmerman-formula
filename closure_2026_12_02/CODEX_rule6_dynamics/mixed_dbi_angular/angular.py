"""Angular baryon phase sheet and the regular D0 clock, in kpc, km/s and solar masses."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import spherical_jn
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"mixed_dbi_vlasov"))
from infall import DbiClock,C,G,ev,enclosed


def plane_drift(b,p,force,kick,drift):
    half=p.copy()
    half[:,1:-1]+=kick*force
    return b+drift*half,half


def run(eta, radius=2000., n=96, steps=768, bratio=2, soft_cells=.125,
        buffer=2, fraction=.04, footing="canonical", amplitude=4., angular_profile="enclosed_contrast",
        track_turns=False,end_a=1.):
    f=DbiClock(footing,radius*buffer,n*buffer)
    cos,X=f.cos,f.X
    B=np.linspace(0.,radius*buffer,n*bratio*buffer+1)
    m=n*bratio
    k=brentq(lambda t:spherical_jn(1,t),4,5)/radius
    window=np.ones_like(B)
    window[1:]=3*spherical_jn(1,k*B[1:])/(k*B[1:])
    window[m:]=0.
    mass=4*np.pi/3*cos.rhob0*B**3*(1+amplitude*window)
    assert min(np.diff(mass))>0
    a=ev.AI
    if angular_profile=="enclosed_contrast": angular_window=window
    elif angular_profile=="peculiar_circular": angular_window=np.sqrt(window)
    else:raise ValueError(angular_profile)
    vt=eta*a*cos.H_of_a(a)*B*angular_window
    j0=a*B*vt
    rot=float(np.sum(np.diff(mass[:m+1])*(vt[:m]**2+vt[1:m+1]**2)/4))
    launch=dict(vt_peak_kms=float(max(vt)),vt_rms_b_seed_kms=np.sqrt(2*rot/mass[m]),
                kinetic_over_rest_seed=rot/((mass[m]+f.mass[n])*C**2),
                central_peculiar_potential_depth_over_c2=4*np.pi*G*cos.rhob0*amplitude*(1-np.cos(k*radius))/(a*k**2*C**2),
                seed_b_Msun=mass[m],seed_c_Msun=f.mass[n],
                horizon_fraction=a*cos.H_of_a(a)*radius/C,
                central_inward_peculiar_sign_threshold=np.sqrt(4*np.pi*G*cos.rhob0*amplitude/(3*a**3*cos.H_of_a(a)**2)),
                max_abs_j_kpc_kms=max(j0),central_vt_over_Hr=eta)
    b=np.stack([B.copy(),np.zeros_like(B)])
    p=np.stack([np.zeros_like(B),a*vt])
    x=X.copy()
    pc=np.zeros_like(X)
    soft=soft_cells*radius/n
    peris=0
    peri_ids=set()
    jerr=max_seed_extent=0.
    lowest=np.inf
    epochs=[1/6,1/3,.5,2/3,1.]
    if end_a>1:epochs.append(end_a)
    records=[]
    late=None
    initial_volume=np.diff(X**3)
    status=""
    cap={}
    best=None
    good_spans=[]
    in_span=False
    previous_a=a
    turns={}

    def baryons(s):
        profile=b[0] if eta==0 else rb
        return enclosed(profile,B,mass,s)

    def evaluate():
        aa,local,pi,dn=f.field(a,x)
        coords=np.r_[rb[1:-1],x[1:-1]]
        if soft>0:
            mb=baryons(np.maximum(coords,soft))*np.minimum(1,(coords/soft)**3)
        else:
            mb=baryons(coords)
        mc=np.interp(coords**3,x**3,f.mass)
        bg=(4*np.pi/3)*(cos.rhob0+cos.nbar0)*coords**3
        acc=np.divide(-G*(mb+mc-bg),(a*coords)**2,out=np.zeros_like(coords),where=coords>0)
        s=len(rb)-2
        bacc=b[:,1:-1]*np.divide(acc[:s],rb[1:-1],out=np.zeros(s),where=rb[1:-1]>0)
        return bacc,acc[s:]+aa, local

    def shot(label):
        def aperture(r):
            xx=r/a
            bt=baryons(np.array([xx]))[0]
            ct=np.interp(xx**3,x**3,f.mass)
            bv,cv=bt-4*np.pi/3*cos.rhob0*xx**3,ct-4*np.pi/3*cos.nbar0*xx**3
            gb=G*bv/r**2
            law=(gb/2+np.sqrt(gb**2/4+gb*f.a0)) if gb>0 else None
            need=(law-gb)*r**2/G if law is not None else None
            polar=np.interp(xx**3,x**3,f.flux)
            j=max(0,min(len(local)-1,int(np.searchsorted(x,xx,side="right")-1)))
            branches=[]
            if track_turns:
                select=np.flatnonzero((np.minimum(rb[:-1],rb[1:])<=xx)&(xx<np.maximum(rb[:-1],rb[1:])))
                for s in select:
                    jj=np.array([s,s+1]); left,right=rb[jj]
                    weight=(xx-left)/(right-left)
                    vpec=np.divide(np.sum(b[:,jj]*p[:,jj],axis=0),a*rb[jj],out=np.zeros(2),where=rb[jj]>0)
                    transverse=np.divide(j0[jj],a*rb[jj],out=np.zeros(2),where=rb[jj]>0)
                    branches.append(dict(radial_kms=cos.H_of_a(a)*r+np.dot([1-weight,weight],vpec),
                                         tangential_kms=np.dot([1-weight,weight],transverse)))
            return dict(r_kpc=r,total_b_Msun=bt,total_c_Msun=ct,excess_b_Msun=bv,excess_c_Msun=cv,
                        excess_c_required_Msun=need,supplied_ratio=cv/need if need else None,
                        peculiar_g_over_law=G*(bv+cv)/(r*r*law) if law else None,
                        cold_physical_radial_speed_kms=cos.H_of_a(a)*r+np.interp(xx,x,pc)/a,
                        polarized_Msun=polar,kinetic_excess_Msun=cv-polar,kinetic_total_Msun=ct-polar,
                        local_kinetic_over_today=local[j]/a**3,baryon_velocity_branches=branches,
                        cold_faces_inside=int(np.searchsorted(x,xx,side="right")-1))
        dc=f.mass-4*np.pi/3*cos.nbar0*x**3
        diff=dc-4*np.pi/3*cos.nbar0*x**3
        ids=np.flatnonzero(diff[1:]>0)+1
        edge=None
        if len(ids) and 8<=ids[-1]<len(x)-1:
            i=ids[-1]; u=diff[i]/(diff[i]-diff[i+1])
            edge=aperture(a*((1-u)*x[i]**3+u*x[i+1]**3)**(1/3))
        mi=int(np.argmin(local)); jvol=np.diff(x**3)/initial_volume
        # Outer cold material labels, from 0.75R to R as in the radial experiment.
        outer=(X[:-1]>=.75*radius)&(X[:-1]<radius)
        return dict(label=label,z=1/a-1,a=a,at10=aperture(10.),at30=aperture(30.),edge=edge,
                    other_apertures=[aperture(rr) for rr in (5.,15.,20.,50.,100.,200.,500.,1000.,2000.)
                                     if rr<a*x[-1]],
                    minimum_D_over_at_epoch=float(local[mi]),minimum_D_over_today=float(local[mi]/a**3),
                    min_D_radius_kpc=[a*x[mi],a*x[mi+1]],outer_quarter_min_D=float(min(local[outer])),
                    remote_cell_D=float(local[-1]),cold_min_J=float(min(jvol)),cold_min_J_index=int(np.argmin(jvol)),
                    max_physical_speed_over_c=speed,peak_j_error=jerr,passed_baryon_pericentres=peris)

    def trap():
        # Physical central-trapping bound for this same unsoftened discrete clock.
        r=a*x; v=cos.H_of_a(a)*r+pc/a
        gm=G*f.mass[1]; hl2=cos.OL*cos.H0**2
        if v[1]<0 and 4*f.hsat*r[1]+hl2*r[1]**3<gm/2:
            t=r[1]/-v[1]; gap=min(np.diff(r[1:])); margin=gap/4
            bound=G*(f.mass[-1]+mass[-1])/(r[2]-margin)**2+hl2*(r[-1]+margin)+8*f.hsat/gap
            frac_motion=(max(abs(v[2:]))*t+.5*bound*t*t)/margin
            if frac_motion<1:
                return "first central cold focus",dict(T_years=t*977792221.68,motion_over_margin=frac_motion)
        # A shrinking separated noncentral gap must vanish when even the largest
        # permitted outward acceleration cannot reverse its relative velocity.
        gap=np.diff(r); j=int(np.argmin(gap/r[1:]))
        if j>0 and gap[j]<1.e-5*(a*X[1]) and v[j+1]<v[j]:
            u=v[j]-v[j+1]; t=2*gap[j]/u
            other=np.delete(gap,j)
            margin=min(other)/4
            spacing=r[2:]-r[:-2]
            bnd=G*(f.mass[-1]+mass[-1])/(r[1]-margin)**2+hl2*(r[-1]+margin)+4*f.hsat/(min(spacing)-2*margin)
            if (max(abs(v[1:]))*t+.5*bnd*t*t<margin and bnd*t*t<gap[j]):
                return "first off-centre cold fold",dict(index=j,r_kpc=r[j],T_years=t*977792221.68)
        return "",{}

    rb=np.hypot(*b)
    ab,ac,local=evaluate()
    speed=max(a*cos.H_of_a(a)*max(B),max(vt))/C
    records.append(shot("launch"))
    positive_velocity=np.ones(len(B),dtype=bool)
    for it in range(60000):
        rb=np.hypot(*b)
        speed=max(np.max(np.hypot(*(a*cos.H_of_a(a)*b+p/a))),
                  np.max(abs(a*cos.H_of_a(a)*x+pc/a)))/C
        if max(j0)>0:jerr=max(jerr,max(abs(b[0]*p[1]-b[1]*p[0]-j0))/max(j0))
        max_seed_extent=max(max_seed_extent,max(rb[:m+1])/radius)
        lowest=min(lowest,min(local)/a**3)
        agreeing=False
        if speed<.01:
            rr=np.array([10.,30.]); xx=rr/a
            bv=baryons(xx)-4*np.pi/3*cos.rhob0*xx**3
            if np.all(bv>0):
                cv=np.interp(xx**3,x**3,f.mass)-4*np.pi/3*cos.nbar0*xx**3
                g=G*bv/rr**2
                law=g/2+np.sqrt(g*g/4+f.a0*g)
                ratios=G*(bv+cv)/(rr**2*law)
                agreeing=np.max(abs(ratios-1))<=.1
                score=min(ratios)
                if best is None or score>best["lesser_force_ratio"]:
                    best=dict(lesser_force_ratio=score,z=1/a-1,radii_kpc=rr.tolist(),
                              force_ratios=ratios.tolist(),baryon_excess_Msun=bv.tolist(),cold_excess_Msun=cv.tolist())
        if agreeing and not in_span:good_spans.append(dict(previous_a=previous_a,first_a=a,last_a=a))
        if agreeing:good_spans[-1]["last_a"]=a
        if in_span and not agreeing:good_spans[-1]["next_a"]=a
        in_span=agreeing;previous_a=a
        if .004<speed<.01:late=shot("late sub-0.01c")
        status,cap=trap()
        if status or a>=end_a:
            status=status or ("today" if end_a==1. else "future limit")
            records.append(shot(status));break
        drift=1/(a**3*cos.H_of_a(a)); h=min((1-ev.AI)/steps,epochs[0]-a)
        dg=np.diff(pc)*drift
        fall=dg<0
        if np.any(fall):h=min(h,fraction*min(np.diff(x)[fall]/-dg[fall]))
        vb=np.hypot(*p)*drift
        moving=vb>0
        if np.any(moving):
            h=min(h,fraction*min(np.maximum(rb[moving],soft)/vb[moving]))
        if h<=0 or (h<1e-19 and int(np.argmin(np.diff(x)))>0):
            status="unresolved noncentral approach";records.append(shot(status));break
        # Orientations can be chosen afresh for each spherical shell. Its
        # representative moves in a plane. Each kick and drift conserves j.
        ch=pc.copy()
        kick=.5*h/cos.H_of_a(a)
        ch[1:-1]+=kick*ac
        amid=a+h/2; drift=h/(amid**3*cos.H_of_a(amid))
        nxt=x+drift*ch
        if min(np.diff(nxt))<=0:
            status="unresolved cold drift";records.append(shot(status));break
        if track_turns:
            old_a=a
            old_v=a*cos.H_of_a(a)*x+pc/a
            old_x=x.copy();old_flux=f.flux.copy();old_local=local.copy()
        b,ph=plane_drift(b,p,ab,kick,drift)
        x=nxt;rb=np.hypot(*b);a+=h
        ab,ac,local=evaluate()
        p,pc=ph,ch
        p[:,1:-1]+=.5*h*ab/cos.H_of_a(a);pc[1:-1]+=.5*h*ac/cos.H_of_a(a)
        if track_turns:
            new_v=a*cos.H_of_a(a)*x+pc/a
            for idx in np.flatnonzero((old_v>0)&(new_v<=0)):
                i=int(idx)
                if i in turns:continue
                w=old_v[i]/(old_v[i]-new_v[i])
                ta=old_a+w*h; tx=(1-w)*old_x[i]+w*x[i]
                pol=(1-w)*old_flux[i]+w*f.flux[i]
                ld=(1-w)*old_local[i-1]+w*local[i-1]
                excess=f.mass[i]-4*np.pi/3*cos.nbar0*tx**3
                turns[i]=dict(face=i,initial_comoving_kpc=X[i],z=1/ta-1,r_kpc=ta*tx,
                              total_c_Msun=f.mass[i],excess_c_Msun=excess,polar_Msun=pol,
                              kinetic_total_Msun=f.mass[i]-pol,kinetic_excess_Msun=excess-pol,
                              local_inner_cell_D_over_epoch=ld,local_inner_cell_D_over_today=ld/ta**3,
                              mean_interior_D_over_today=(f.mass[i]-pol)/(4*np.pi/3*cos.nbar0*(ta*tx)**3))
        now=(a*cos.H_of_a(a)*rb**2+np.sum(b*p,axis=0)/a)>=0
        hits=np.flatnonzero((~positive_velocity)&now)
        peris+=len(hits);peri_ids.update(int(i) for i in hits)
        positive_velocity=now
        if abs(a-epochs[0])<1e-14:
            a=epochs.pop(0)
            if a<end_a:records.append(shot("epoch"))
    else:
        status="step budget";records.append(shot(status))
    turnaround=None
    shape=None
    if track_turns:
        turnaround={}
        for rr in (5.,10.,15.,20.,30.,50.,100.,200.,500.,1000.,2000.):
            index=int(np.searchsorted(a*x,rr,side="right")-1)
            if 0<index<len(x):
                turnaround[str(int(rr))]=dict(final_face_kpc=a*x[index],first_turn=turns.get(index))
        def profile(lo,hi):
            radii=np.geomspace(lo,hi,81)
            xx=radii/a
            bv=baryons(xx)-4*np.pi/3*cos.rhob0*xx**3
            cv=np.interp(xx**3,x**3,f.mass)-4*np.pi/3*cos.nbar0*xx**3
            gb=G*bv/radii**2
            if min(gb)<=0:return {"has_nonpositive_baryon_excess":True}
            law=gb/2+np.sqrt(gb*gb/4+gb*f.a0)
            logs=np.log10(G*(bv+cv)/(radii*radii*law))
            return dict(points=81,rms_log10=np.sqrt(np.mean(logs**2)),peak_abs_log10=max(abs(logs)),
                        min_force_ratio=10**min(logs),max_force_ratio=10**max(logs))
        shape={f"{lo}-{hi}":profile(lo,hi) for lo,hi in [(5,100),(10,30),(10,100),(30,1000)]}
    return dict(eta=eta,radius_comoving_kpc=radius,footing=footing,amplitude=amplitude,cells=n,
                angular_profile=angular_profile,end_a=end_a,
                steps=steps,bratio=bratio,soft_cells=soft_cells,buffer=buffer,step_fraction=fraction,
                iterations=it,status=status,z_end=1/a-1,trap=cap,launch=launch,records=records,
                late=late,min_all_D_over_today=lowest,maximum_seed_extent_over_R=max_seed_extent,
                peak_joint_aperture=best,
                ten_percent_two_aperture_intervals=good_spans,
                first_turns_of_aperture_faces=turnaround,final_radial_shape=shape,
                pericentre_count=peris,distinct_baryon_knots_at_pericentre=len(peri_ids),
                maximum_field_residual=f.max_resid,angular_momentum_error_over_peak=jerr)
