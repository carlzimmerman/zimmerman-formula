"""Blind repeat of SYN25, part 2: round shells. python3 -B ho_shell.py ft alpha start [M=2 rh=4 X=12] [n=4000 h=0.1(Myr) K=16 cut=1 radial=0 T=8] -> one line in parts/shells.jsonl
starts: A at the law's radii, B half, C 1.5 times, D law's radii with twice the charge, all hot; rest: cold on the law; nudge: cold, every shell 2 per cent out. Information only."""
import os,sys,json,ctypes as C,time
sys.dont_write_bytecode=True
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); SO=os.environ["HO_SO"]; L=C.CDLL(SO); P=lambda a:a.ctypes.data_as(C.POINTER(C.c_double)); G=43007.1; TU=977.7922; D_=C.c_double
A0=dict(can=9.3603e-11*3.0857e13,alt=1.1312e-10*3.0857e13)
ft,al,st=sys.argv[1],float(sys.argv[2]),sys.argv[3]; o=dict(a.split("=") for a in sys.argv[4:]); g_=lambda k,d:type(d)(o.get(k,d))
M,rh,X=g_("M",2.),g_("rh",4.),g_("X",12.); n,h,K,cut,rad,T=g_("n",4000),g_("h",.1),g_("K",16),g_("cut",1.),g_("radial",0),g_("T",8.); a=rh/(1+2**.5); a0=A0[ft]
grid=np.geomspace(.003,3000,60000); gN=G*M/(grid+a)**2; Dl=-gN/2+np.sqrt(gN**2/4+gN*a0); Ql=Dl*grid**2/G        # the law g^2/(a0+g)=gN; Ql = its held charge
law=lambda r:np.interp(r,grid,gN+Dl)
Q=X*M; u=(np.arange(n)+.5)/n; c=np.r_[0,((np.arange(n)+1)/n)**2]*Q; q=np.diff(c); mid=(c[1:]+c[:-1])/2
# "resting edge": the law's radius for the whole charge of the start
Qt=Q*(2 if st in "DE" else 1); edge=float(np.interp(Qt,Ql,grid)); rng=np.random.default_rng(g_("seed",3)); r=np.interp(mid,Ql,grid)
if st in "DE": q=2*q; mid=2*mid
if st=="E": r=np.interp(mid,Ql,grid)
r=r*{"B":.5,"C":1.5,"nudge":1.02}.get(st,1.); order=np.arange(n); pull=G*M/(r+a)**2+G*mid/r**2; s=np.sqrt(.5*pull*r)
if st in "ABCDE": v=s*rng.normal(size=n); l=r*s*np.hypot(rng.normal(size=n),rng.normal(size=n))
else: v=np.zeros(n); l=np.zeros(n)
rr=np.geomspace(2,.8*edge,8); steps=int(round(T*1000/h)); every=int(round(10/h)); ns=steps//every+1; out=np.zeros(ns*8); loss=D_(); cf=D_()
def energy(r,v,l,q):
    i=np.argsort(r); r,v,l,q=r[i],v[i],l[i],q[i]; Qi=np.r_[0,np.cumsum(q)]; e=(.5*q*(v*v+(l/r)**2)).sum()-(q*G*M/(r+a)).sum(); lo=np.r_[r,1e5]; x5,w5=np.polynomial.legendre.leggauss(12)
    y=np.log(lo[:-1])[:,None]*(1-x5)/2+np.log(lo[1:])[:,None]*(1+x5)/2; R=np.exp(y); F=G*Qi[1:,None]/R**2; x=F/a0; cap=.97; w=np.where(x<cap,a0**2*(-x-np.log(1-np.minimum(x,cap))),a0**2*(-cap-np.log(1-cap))+a0*F*0+a0*cap**2/(1-cap)*(F-a0*cap)+(F**2-(a0*cap)**2)/2)
    # gravity's own energy density -F^2/2 and the push's +w: only the difference counts
    f=(w-F**2/2)*R**3/G; return float(e+((f*w5).sum(1)*(np.log(lo[1:]/lo[:-1])/2)).sum())
E0=energy(r,v,l,q); KE0=(.5*q*(v*v+(l/r)**2)).sum(); r,v,l,q=[np.ascontiguousarray(z,float).copy() for z in (r,v,l,q)]; t0=time.time()
L.run(n,P(r),P(v),P(l),P(q),D_(M),D_(a),D_(a0),D_(al),K,D_(h/TU),C.c_long(steps),C.c_long(every),8,P(rr),P(out),C.byref(loss),C.byref(cf),D_(cut),rad)
E1=energy(r,v,l,q); d=np.log10(out.reshape(ns,8)/law(rr)); last=d[-int(round(1000/10)):] if T>=1 else d
mean,rng_=last.mean(0),np.ptp(last,axis=0); res=dict(ft=ft,alpha=al,start=st,M=M,X=X,n=n,h=h,K=K,cut=cut,radial=rad,T=T,edge=round(edge,1),radii=rr.round(1).tolist(),mean=mean.round(3).tolist(),swing=rng_.round(3).tolist(),settles=bool((abs(mean)<=.1).all() and (rng_<=.1).all()),settles_half_swing=bool((abs(mean)<=.1).all() and (rng_<=.2).all()),
 dE=float((E1-E0+loss.value)/max(abs(E0),KE0)),loss=loss.value,E0=float(E0),E1=float(E1),cap=cf.value,series=[d[int(i)].round(3).tolist() for i in np.linspace(0,ns-1,17)],outer_r=float(np.quantile(r,.99)),sec=round(time.time()-t0,1))
if st=="nudge": res["trace"]=(d[:,2]).tolist()
open(H+"/parts/"+o.get("out","shells")+".jsonl","a").write(json.dumps(res)+"\n"); print({k:res[k] for k in ("ft","alpha","start","edge","mean","swing","settles","dE","cap","outer_r","sec")})
