from lib import *
import t1geom as T
sys.path.insert(0,ROOT+"/deepseek_push/AGENTS_2026_12_21_DR4_SWING7/TRIP1_triple_contamination_model")
import trip1_lib as TL
import multiprocessing as mp
def pool(n=3000000,seed=5):
    p=O+"/pool.npz"
    if os.path.exists(p):
        z=np.load(p); return {k:z[k] for k in z.files}
    r=np.random.default_rng(seed); e=np.sqrt(r.random(n)); Ma=r.uniform(0,2*np.pi,n); E=Ma.copy()
    for _ in range(60): E-=(E-e*np.sin(E)-Ma)/(1-e*np.cos(E))
    b=np.sqrt(1-e*e); x,y=np.cos(E)-e,b*np.sin(E); Ed=1/(1-e*np.cos(E)); vx,vy=-np.sin(E)*Ed,b*np.cos(E)*Ed
    w=r.uniform(0,2*np.pi,n); ci=r.uniform(-1,1,n); si=np.sqrt(1-ci**2); c,s=np.cos(w),np.sin(w)
    X,Y=x*c-y*s,x*s+y*c; VX,VY=vx*c-vy*s,vx*s+vy*c; Z=Y*si; Y=Y*ci; VY=VY*ci
    u=np.hypot(X,Y); o=np.argsort(u); u=u[o]; X,Y,VX,VY,Z=(q[o] for q in(X,Y,VX,VY,Z))
    par=(VX*X+VY*Y)/u*np.sqrt(u); per=(X*VY-Y*VX)/u*np.sqrt(u)     # vt components along / across the separation
    P=dict(u=u,par=par,per=per,zu=Z/u,e=e[o]); np.savez(p,**P); return P
PO=pool(); W06=np.concatenate([[0.],np.cumsum(PO['u']**.6)])
def draw(s,r,elaw=None,amax=60.,amin=1.,ap=None,K=40):
    u=PO['u']; n=len(s); i0=np.searchsorted(u,s/amax); i1=np.searchsorted(u,s/amin,'right')
    k=K if (elaw is not None or ap is not None) else 1
    x=W06[i0][:,None]+r.random((n,k))*(W06[i1]-W06[i0])[:,None]; j=np.clip(np.searchsorted(W06,x,'right')-1,i0[:,None],i1[:,None]-1)
    if k==1: return j[:,0]
    w=np.ones((n,k))
    if elaw is not None:
        al=elaw(s)[:,None]; w*=(al+1)/2*np.maximum(PO['e'][j],.01)**(al-1)
    if ap is not None:                       # density of a: relative weight to a^-1.6
        w*=ap(s[:,None]/u[j])
    c=np.cumsum(w,1); q=r.random(n)*c[:,-1]; return j[np.arange(n),(c<q[:,None]).sum(1)]
class Sky:
    def __init__(z,s):
        z.S=S=load(s); z.D=D=derive(S); z.n=len(D['d']); z.M=D['M1']+D['M2']
        z.vc=np.sqrt(H.G*z.M*H.MSUN/(D['sep']*H.KAU))/1e3; z.k=4.74047*D['d']/1000
        z.c0=T.geom(S,D,rv_on=False)[0]; z.cr=T.geom(S,D)[0]-z.c0
        a1,d1,a2,d2=(np.radians(S[q]) for q in('ra1','dec1','ra2','dec2')); dx=(a2-a1+np.pi)%(2*np.pi)-np.pi
        z.pa=np.arctan2(dx*np.cos((d1+d2)/2),d2-d1)   # east of north
        z.sg=[np.stack([S['pmra_error%d'%i],S['pmdec_error%d'%i]],1).astype(float) for i in(1,2)]; z.rho=[S['pmra_pmdec_corr%d'%i].astype(float) for i in(1,2)]
        z.pe=[S['parallax_error%d'%i].astype(float) for i in(1,2)]; z.p=1000/D['d']; z.G=[S['phot_g_mean_mag%d'%i].astype(float) for i in(1,2)]
        z.mu=0.5*np.stack([S['pmra1']+S['pmra2'],S['pmdec1']+S['pmdec2']],1)
    def obs(z,seed,boost=None,frame=True,rv=True,depth=True,inf=1.,trip=0.179,Mtrue=None,elaw=None,amax=60.,ap=None,plxn=1.,dmsys=None,unb=None,triM=False,noise=1.,full=False,vtcut=False):
        r=np.random.default_rng(seed); r2=np.random.default_rng([seed,2]); n=z.n; D=z.D
        n1,n2=(r.standard_normal((n,2)) for _ in 'ab'); q1,q2=(r.standard_normal(n) for _ in 'ab'); th=r.random(n)<(.179 if callable(trip) else trip); px,py,dg=TL.triple_perturbation(np.random.default_rng([seed,3]),D['sep']*H.KAU,z.M); 
        if callable(trip): th=np.random.default_rng([seed,9]).random(n)<trip(D['sep'])
        Mt=z.M.copy()
        if Mtrue is not None: Mt=Mt*np.exp(Mtrue*np.random.default_rng([seed,7]).standard_normal(n))
        if triM:
            qq=dg['q']; Mt=Mt+th*z.D['M2']*((1+qq)/(1+qq**4)**.25-1)
        if unb is not None: ub=np.random.default_rng([seed,8]).random(n)<unb(D['sep'])
        vc=np.sqrt(H.G*Mt*H.MSUN/(D['sep']*H.KAU))/1e3
        inf1,inf2=(inf(g) if callable(inf) else inf for g in z.G); inf1=np.broadcast_to(inf1,n);inf2=np.broadcast_to(inf2,n)
        todo=np.arange(n); vE=np.zeros(n);vN=np.zeros(n); zz=np.zeros(n); dE=np.zeros((n,2)); P1=np.zeros(n);P2=np.zeros(n); ntot=0
        for it in range(12):
            m=len(todo)
            if not m: break
            if it: n1[todo],n2[todo]=r2.standard_normal((m,2)),r2.standard_normal((m,2)); q1[todo],q2[todo]=r2.standard_normal(m),r2.standard_normal(m)
            if it and trip:
                a,b_,_=TL.triple_perturbation(r2,D['sep'][todo]*H.KAU,z.M[todo]); px[todo],py[todo]=a,b_
            i=draw(D['sep'][todo],r if not it else r2,elaw=elaw,amax=amax,ap=ap); par,per=PO['par'][i],PO['per'][i]*np.where((r if not it else r2).random(m)<.5,1,-1)
            f=vc[todo].copy()
            if boost: 
                rr=np.sqrt(1+PO['zu'][i]**2)*D['sep'][todo]*H.KAU; f*=wbp.gamma_of_y(H.G*Mt[todo]*H.MSUN/rr**2/boost[1],boost[0],wbp.y_extN(boost[1]))
            sp,cp=np.sin(z.pa[todo]),np.cos(z.pa[todo]); E=(par*sp+per*cp)*f; N=(par*cp-per*sp)*f
            E=E+th[todo]*px[todo]/1e3; N=N+th[todo]*py[todo]/1e3
            if unb is not None:
                a=r2.random(m)**.5*5/np.sqrt(z.M[todo]/1.)*vc[todo]/1.  # unrelated: uniform in the pm plane out to beyond the cut
                a=np.sqrt(5./z.M[todo])*1.15*vc[todo]*r2.random(m)**.5; t=r2.random(m)*2*np.pi; q=ub[todo]; E=np.where(q,a*np.cos(t),E); N=np.where(q,a*np.sin(t),N)
            d=-np.stack([E,N],1)/z.k[todo][:,None]
            if frame: d=d+z.c0[todo]
            if rv: d=d+z.cr[todo]
            if depth: d=d+z.mu[todo]*(PO['zu'][i]*D['sep'][todo]*1e3/206265/D['d'][todo])[:,None]
            if dmsys is not None: d=d+dmsys[todo]
            for nn,sg,rho,ii,sgn in((n1,z.sg[0],z.rho[0],inf1,1),(n2,z.sg[1],z.rho[1],inf2,-1)):
                a=nn[todo]; g=np.stack([a[:,0],rho[todo]*a[:,0]+np.sqrt(1-rho[todo]**2)*a[:,1]],1)*sg[todo]*ii[todo][:,None]*noise; d=d+sgn*g
            dE[todo]=d; P1[todo]=z.p[todo]+q1[todo]*z.pe[0][todo]*plxn; P2[todo]=z.p[todo]+q2[todo]*z.pe[1][todo]*plxn
            dm=np.hypot(*d.T); o_=z.S['parallax_offset1'][todo]; s_=np.sqrt((z.sg[0][todo]**2+z.sg[1][todo]**2).sum(1)/2)
            if vtcut:                       # builder's sigma(vtilde) cut, Rice width with the pm noise
                sc=s_*z.k[todo]/z.vc[todo]; nu=dm*z.k[todo]/z.vc[todo]; from scipy.special import ive
                X_=(nu/np.maximum(sc,1e-9))**2/4; mr=np.sqrt(np.pi/2)*sc*((1+2*X_)*ive(0,X_)+2*X_*ive(1,X_)); sd=np.sqrt(np.maximum(nu**2+2*sc**2-mr**2,0)); sd=np.hypot(sd,.031*nu)
            pr=P1[todo]+o_; ok=((sd<=.1*np.maximum(1,nu/2)) if vtcut else True)&(dm<0.44428*pr**1.5*(D['th'][todo])**-.5+2*s_); todo=todo[~ok]
        d=500/P1+500/P2; sep=D['th']/P1; M=sum(wbp.mass_of_MG(z.S['phot_g_mean_mag%d'%i]-5*np.log10(d/10)) for i in(1,2))
        if full: return sep,4.74047*np.hypot(*dE.T)*d/1000,M,dE
        return sep,4.74047*np.hypot(*dE.T)*d/1000,M
def one(a):
    z,seed,kw=a; g,v=gv(*ZZ[z].obs(seed,**kw)); return [H.gamma_fit(g,v,f,np.random.default_rng(seed))[:3] for f in F]
ZZ={}
def run(P,s,kw,n=48,s0=1000):
    return np.array(P.map(one,[(s,s0+k,kw) for k in range(n)],chunksize=4))   # (n,2,3)
def line(name,x,b=None):
    t="%-44s"%name
    for j,f in enumerate(F):
        t+="  %s %.4f+-%.4f k%.3f"%(f[:3],x[:,j,0].mean(),x[:,j,0].std(ddof=1)/len(x)**.5,x[:,j,2].mean())
        if b is not None: y=x[:,j,0]-b[:,j,0]; t+=" d%+.4f+-%.4f"%(y.mean(),y.std(ddof=1)/len(y)**.5)
    print(t,flush=True)
def init():
    for s in("near","far"): ZZ[s]=Sky(s)
class lin:
    def __init__(z,a,b,lo=2.,hi=30.): z.q=(a,b,lo,hi)
    def __call__(z,s): a,b,lo,hi=z.q; return a+(b-a)*np.clip(np.log(s/lo)/np.log(hi/lo),0,1)
TH=lin(1,1.00001);HW=lin(1.0,1.3);RD=lin(1.7,.9);RU=lin(1.7,1.2);E13=lin(1.3,1.3);R5=lin(1.,.5);R0=lin(1.3,0.)
def BK(a): return np.where(a>10,(a/10)**-1.,1.)
def IB(g): return np.where(g<13,1.5,1.)
def IF(g): return np.where(g>15,1.5,1.)

class st:
    def __init__(z,a,b): z.q=(a,b)
    def __call__(z,s): return z.q[0]+(z.q[1]-z.q[0])*np.clip(np.log(s/2)/np.log(15.),0,1)
