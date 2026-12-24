"""lead check of R3's two findings, from the raw star tables, own code.
1: the relative motion of two stars, exact on the sphere, against the plain difference of pmra and pmdec. 2: how radial the motions are, by separation."""
import numpy as np
S="WORK/wbaudit/blind/"; K=4.74047; rng=np.random.default_rng(1)
x=np.linspace(-1.46,.99,4000); MG=4.887-5.693*x+.4164*x**2+.9611*x**3; o=np.argsort(MG)
mass=lambda g,d: np.exp(np.interp(np.clip(g-5*np.log10(d/10),.6,11.1),MG[o],x[o]))
def basis(ra,de): 
    c,s,cd,sd=np.cos(ra),np.sin(ra),np.cos(de),np.sin(de); z=0*c
    return np.c_[cd*c,cd*s,sd],np.c_[-s,c,z],np.c_[-sd*c,-sd*s,cd]
for n in ("near","far"):
    z=np.load(S+f"stars_{n}.npz"); p1,p2=[z["parallax%d"%i]-z["parallax_offset%d"%i] for i in(1,2)]; D=500/p1+500/p2
    q1,q2=[(np.radians(z["ra%d"%i]),np.radians(z["dec%d"%i])) for i in(1,2)]; r1,E1,N1=basis(*q1); r2,E2,N2=basis(*q2)
    m1=z["pmra1"][:,None]*E1+z["pmdec1"][:,None]*N1; m2=z["pmra2"][:,None]*E2+z["pmdec2"][:,None]*N2      # motions as vectors in space, mas/yr
    rm=r1+r2; rm/=np.linalg.norm(rm,axis=1)[:,None]; sepv=r2-r1; th=np.linalg.norm(sepv,axis=1); es=sepv/th[:,None]; et=np.cross(rm,es)
    dot=lambda a,b:(a*b).sum(1)
    plain=np.c_[z["pmra2"]-z["pmra1"],z["pmdec2"]-z["pmdec1"]]; dv=m2-m1; al=np.c_[dot(dv,es),dot(dv,et)]        # aligned; along / across the line
    # radial speed term: a common space motion with radial speed V gives r2-r1 a motion -V/(K d) * (r2-r1)
    rv=np.where(np.isfinite(z["radial_velocity1"]),z["radial_velocity1"],z["radial_velocity2"]); has=np.isfinite(rv); shrink=-np.where(has,rv,0)/K/D*1000*th     # mas/yr along es
    full=al.copy(); full[:,0]-=shrink
    # the common motion itself, exact: same V seen from two directions -> m_i = (V - r_i(r_i.V))/(K d); its difference along es
    mm=.5*(m1+m2); cor=-(dot(mm,r2)[:,None]*r2-dot(mm,r1)[:,None]*r1); full-=np.c_[dot(cor,es),dot(cor,et)]
    Mt=mass(z["phot_g_mean_mag1"],D)+mass(z["phot_g_mean_mag2"],D); s=th*206264.806/p1*1000; vc=29.7847*np.sqrt(Mt/s); U=lambda w: K*np.hypot(*w.T)*D/1e3/vc
    d_=np.hypot(*(plain).T); a_=np.hypot(*al.T); f_=np.hypot(*full.T)
    print(f"== {n}: |plain|-|aligned| rms {np.std(d_-a_):.4f} mas/yr; relative motion median {np.median(a_):.3f}; median u plain/aligned/full",*[round(float(np.median(U(w))),4) for w in(plain,al,full)],"has RV",round(has.mean(),2))
    # does the data contain the term? regress the plain difference on the term itself
    n1=np.c_[dot(m1,E1),dot(m1,N1)]; term=np.c_[dot(m1,E2)-z["pmra1"],dot(m1,N2)-z["pmdec1"]]    # what star 1's own motion looks like in star 2's frame, minus itself
    big=np.hypot(*term.T)>0; w=(plain*term).sum(1); b=w.sum()/(term**2).sum(); bs=[(w[i].sum()/((term**2).sum(1)[i]).sum()) for i in(rng.integers(0,len(w),len(w)) for _ in range(400))]
    print("   slope of the term in the plain differences (1 = the bug is there, 0 = not):",round(b,2),"+-",round(np.std(bs),2))
    y=np.log10(1.32712e20*Mt/(s*1.495979e11)**2/9.3603e-11)
    for a,bb in((-1.5,-.8),(-.8,-.2),(-.2,.5),(.5,1),(1,2.2)):
        k=(y>=a)&(y<bb); print("   log g/a0 %4.1f..%4.1f n %5d median u plain %.3f full %.3f  change %+.1f%%"%(a,bb,k.sum(),np.median(U(plain)[k]),np.median(U(full)[k]),100*(np.median(U(full)[k])/np.median(U(plain)[k])-1)))
    c2=(full[:,0]**2/f_**2); e=np.sqrt(z["pmra_error1"]**2+z["pmra_error2"]**2+z["pmdec_error1"]**2+z["pmdec_error2"]**2)/np.sqrt(2)
    print("   how radial (0.5 = no preference), by separation kAU; and only pairs with motion over 8 errors:")
    for a,bb in((2,3),(3,4.5),(4.5,7),(7,11),(11,18),(18,30)):
        k=(s>=a*1e3)&(s<bb*1e3); q=k&(f_>8*e); print("     %4.1f-%4.1f n %5d  %.4f +- %.4f | %5d %.4f +- %.4f"%(a,bb,k.sum(),c2[k].mean(),c2[k].std()/k.sum()**.5,q.sum(),c2[q].mean(),c2[q].std()/q.sum()**.5))
