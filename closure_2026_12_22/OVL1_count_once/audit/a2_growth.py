"""Audit 2: growth of the first equation by another method. Own 3D minimiser: preconditioned L-BFGS on the energy with a rounded corner; own web (own seed and amplitude), own growth equations.
nice -n 5 python3 -B a2_growth.py"""
import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np, math
from scipy.optimize import minimize
from scipy.integrate import solve_ivp, quad
MPC=3.0856775814913673e22; Om,h=.315,.674; H0=h*1e5/MPC; K0=3*h*1e5/2.99792458e8; fb=1/6.41
A0=dict(canonical=9.3603e-11,alt=1.1312e-10); XI=dict(canonical=1.29e4,alt=1.17e4)
E2=lambda a:Om/a**3+1-Om; C=1.5*Om*H0**2*MPC
def tk(k):
    q=k/(Om*h*h); return np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
p0=lambda k:k**.965*tk(k)**2; W=lambda x:3*(np.sin(x)-x*np.cos(x))/x**3
amp=.81**2/quad(lambda l:p0(math.exp(l))*W(math.exp(l)*8/h)**2*math.exp(3*l)/(2*math.pi**2),math.log(1e-5),math.log(50),limit=800)[0]
D=lambda a:math.sqrt(E2(a))*quad(lambda x:(x*math.sqrt(E2(x)))**-3,1e-6,a)[0]; D1=D(1.)
def box(n,L,seed,foot,z,ks,nn=8,eps=2e-5):
    a=1/(1+z); k1=2*np.pi*np.fft.fftfreq(n,L/n); kz=2*np.pi*np.fft.rfftfreq(n,L/n); k1[n//2]=0; kz[-1]=0
    KX,KY,KZ=np.meshgrid(k1,k1,kz,indexing="ij"); k2=KX**2+KY**2+KZ**2; ok=k2>0; k=np.sqrt(np.where(ok,k2,1))
    g=np.fft.rfftn(np.random.default_rng(seed).normal(size=(n,)*3)); d=np.where(ok,g*np.sqrt(amp*p0(k)*(n/L)**3),0)*D(a)/D1
    st=d*C/A0[foot]/a**2; m2=XI[foot]*K0**2*E2(a)**(nn/2)*a*a
    fw=lambda x:np.fft.rfftn(x); bw=lambda x:np.fft.irfftn(x,s=(n,)*3)
    stx=bw(st); w1=np.where(ok,1/k,0); w2=np.where(ok,1/np.sqrt(.2*k2+m2/2+1e-30),0)      # preconditioners; Y=w1 A, E=w2 B
    def en(v):
        A,B=v.reshape(2,n,n,n); Yh,Eh=fw(A)*w1,fw(B)*w2; gy=np.array([bw(1j*q*Yh) for q in(KX,KY,KZ)]); gu=np.array([bw(1j*q*Eh) for q in(KX,KY,KZ)]); eta=bw(Eh)
        y=np.sqrt((gy**2).sum(0)+1e-18); r=np.sqrt((gu**2).sum(0)+eps**2); u=r-eps; T=y+u; Y=bw(Yh)
        e=(y-np.log1p(y)+T*T/2-T+np.log1p(T)+m2/4*eta**2+stx*Y+fb*stx*eta).sum()
        FT=T*T/(1+T); fy=(y/(1+y)+FT)/y*gy; fu=FT/r*gu
        GY=st-sum(1j*q*fw(c) for q,c in zip((KX,KY,KZ),fy)); GE=fb*st+m2/2*Eh-sum(1j*q*fw(c) for q,c in zip((KX,KY,KZ),fu))
        return e*1e4,np.concatenate([bw(GY*w1).ravel(),bw(GE*w2).ravel()])*1e4
    r=minimize(en,np.concatenate([(-bw(st*w1)).ravel(),np.zeros(n**3)]),jac=True,method="L-BFGS-B",options=dict(maxiter=1500,maxfun=2000,maxcor=20,ftol=1e-15,gtol=1e-7))
    A,B=r.x.reshape(2,n,n,n); Yh,Eh=fw(A)*w1,fw(B)*w2; N=np.where(ok,-st/np.where(ok,k2,1),0); o=[]
    for q in ks:
        m=ok&(k>q/1.3)&(k<q*1.3); wt=np.where((KZ==0),1.,2.)*k2; den=(wt*abs(N)**2)[m].sum(); o+=[(wt*((Yh+Eh)*N.conj()).real)[m].sum()/den,(wt*(Yh*N.conj()).real)[m].sum()/den]
    return o,r.nit
if __name__=="__main__":
    print("== 2. own 3D boxes, L 260 Mpc, 32^3, first equation n = 8; their numbers (seed 11) in brackets")
    TH={("alt",0.):(1.1254,.9844,2.3711,.9770),("alt",.3):(1.0563,.9901,1.6868,.9855),("alt",.75):(1.0108,.9973,1.1488,.9960),("canonical",0.):(1.1110,.9845,2.1856,.9770)}
    for (f,z),t in TH.items():
        for s in (11,77):
            o,it=box(32,260.,s,f,z,(.05,.2)); print(f"[{f}] z {z} seed {s}: k .05 ordinary {o[0]:.4f} ({t[0]}), cold {o[1]:.4f} ({t[1]}); k .2 ordinary {o[2]:.4f} ({t[2]}), cold {o[3]:.4f} ({t[3]}) [{it} it]",flush=True)
    zs=[4.2,3,2.2,1.6,1.1,.75,.5,.3,.15,0]; print("== 3. own growth, alt, seed 77, over standard (per cent)")
    tab=[box(32,260.,77,"alt",z,(.05,.2))[0] for z in zs]; sh=[box(32,16.,77,"alt",z,(1.,3.))[0] for z in zs]
    x=np.log(1/(1+np.array(zs)))
    for nm,T,j in(("k .05",tab,0),("k .2",tab,2),("k 1 (no waves longer than the box)",sh,0),("k 3 (same)",sh,2)):
        T=np.array(T)
        def run(on):
            def r(t,y):
                a=math.exp(t); o=Om/a**3/E2(a); b,c=(np.interp(t,x,T[:,j]),np.interp(t,x,T[:,j+1])) if on and t>x[0] else (1,1); S=1.5*o*(fb*y[0]+(1-fb)*y[2]); q=2-1.5*o; return[y[1],S*b-q*y[1],y[3],S*c-q*y[3]]
            return solve_ivp(r,(math.log(1e-3),0),[1,1,1,1],rtol=1e-9,atol=1e-12,max_step=.02).y[:,-1]
        p,q=run(1),run(0); print(f"   {nm}: total {100*((fb*p[0]+(1-fb)*p[2])/q[0]-1):+.2f}, ordinary {100*(p[0]/q[0]-1):+.1f}, cold {100*(p[2]/q[0]-1):+.2f}",flush=True)
