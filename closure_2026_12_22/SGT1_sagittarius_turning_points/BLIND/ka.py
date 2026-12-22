from sgt import *
from sgt import _s,_d
import time
# 1 field: continuity at 10 kpc and values
for f in ("B_canonical","B_alt"):
    v2=field(f); g=0.5*(GN+np.sqrt(GN**2+4*GN*A0[f])); print(f,"v at 5,8.1,9.9,10,10.1,20,50,100,200:",np.round(np.sqrt(np.interp([5,8.1,9.9,10,10.1,20,50,100,200],RG,v2)),2),"law continued at 10-50 kpc / table:",np.round([g[int(r/DR)]/np.interp(r,FR,np.array(FT['g'][f])) for r in (10,12,20,50)],4))
# 2 energy without Cloud, on the real dwarf's orbit; my step
wl=phase(LMC_EQ,49.6,262.,1.91,0.23); ws=phase(SGR_EQ,26.5,142.,-2.692,-1.359); print("Sgr now",np.round(ws,2),"r",np.linalg.norm(ws[:3]),"LMC now",np.round(wl,1),"r",np.linalg.norm(wl[:3]),"v",np.linalg.norm(wl[3:]))
L=np.cross(ws[:3],ws[3:]); L/=np.linalg.norm(L); print("orbit pole l,b",lonlat(L)," angle to debris pole",np.degrees(np.arccos(abs(L@POLE))),"phi of dwarf",rphi(ws[:3]))
v2=field("B_canonical"); n=4000; dt=1.5/TU; cs,vs,cl,vl=orbit(v2,ws,wl,0.,n,-dt); r=np.linalg.norm(cs,axis=1)
rr=np.linspace(0.05,400,400001); from scipy.integrate import cumulative_trapezoid as ct; phi=ct(np.interp(rr,RG,v2)/rr,rr,initial=0); E=0.5*(vs**2).sum(1)+np.interp(r,rr,phi); print("6 Gyr energy drift (max |dE|/v^2)",np.abs(E-E[0]).max()/180**2,"peri,apo",r.min(),r.max())
# 3 point mass closes, flat curve angle
def apo_angles(v2,x0,v0,n=6000,dt=0.5/TU):
    cs,vs,_,_=orbit(v2,np.array([x0,0,0,0,v0,0.]),wl,0.,n,dt); r=np.linalg.norm(cs,axis=1); a=np.unwrap(np.arctan2(cs[:,1],cs[:,0])); k=np.where((r[1:-1]>r[:-2])&(r[1:-1]>=r[2:]))[0]+1; out=[]
    for i in k:
        y0,y1,y2=r[i-1],r[i],r[i+1]; t=0.5*(y0-y2)/(y0-2*y1+y2); out.append(np.interp(i+t,np.arange(len(a)),a))
    return np.degrees(np.diff(out)),r.min(),r.max()
vp=field("point",par=(3e11,)); d,a,b=apo_angles(vp,70.,60.); print("point mass: apo to apo",d[:4],"deg, peri/apo",a,b)
vf=field("flat",par=(180.,)); d,a,b=apo_angles(vf,75.,58.4); 
from scipy.integrate import quad
def flat_angle(p,q,v=180.):
    L2=2*v*v*math.log(q/p)/(1/p**2-1/q**2); E=v*v*math.log(q)+L2/(2*q*q); f=lambda u:(lambda R:math.sqrt(L2)/R**2/math.sqrt(max(2*(E-v*v*math.log(R))-L2/R**2,1e-300))*(q-p)/2*math.sin(u))((p+q)/2-(q-p)/2*math.cos(u)); return 2*math.degrees(quad(f,0,math.pi,limit=400)[0])
print("flat: apo to apo",d[:4],"formula",flat_angle(a,b),"-> between turning points",360-flat_angle(a,b),"peri/apo",a,b)
# 4 dwarf alone keeps its shape and energy (both gravities), timing
M,aa=1e9,1.0
for mode in (0,1):
    zero=np.zeros_like(v2)+1e-30; N=3000; rng=np.random.default_rng(1); x,v=plummer(N,M,aa,rng); n=700; dt=1.5/TU; cz=np.zeros((n+1,3)); snap=np.array([0,n],np.int32); sx,sv=np.empty((2,N,3)),np.empty((2,N,3)); sw=np.zeros((2,N),np.int32); w=np.zeros(N,np.int32); x=np.ascontiguousarray(x)+0; t0=time.time(); c0=time.process_time()
    _s.run(P(zero),len(zero),DR,0.,1.,N,P(x),P(v),PI(w),M,0.1,mode,n,dt,P(cz),P(cz+100),P(EX),P(EY),2,PI(snap),P(sx),P(sv),PI(sw))
    def en(X,V):
        K_=0.5*(V**2).sum()/N; W=0
        for i in range(0,N,500): W-=0.5*(G*M/N/np.sqrt(((X[i:i+500,None]-X[None])**2).sum(2)+0.01)).sum()/N
        return K_,W+0.5*G*M/N/0.1
    e0,e1=en(sx[0],sv[0]),en(sx[1],sv[1]); print("mode",mode,"K,W before/after",np.round(e0+e1,2),"dE/E %.4f"%((sum(e1)-sum(e0))/sum(e0)),"half-mass r",[round(float(np.median(np.linalg.norm(q,axis=1))),3) for q in sx],"cpu %.2f s wall %.2f s"%(time.process_time()-c0,time.time()-t0))
