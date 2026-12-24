import numpy as np, torch, os, warnings
warnings.filterwarnings('ignore')
torch.set_num_threads(1)
from scipy.optimize import minimize
from data import *
dev=torch.device('mps' if torch.backends.mps.is_available() else 'cpu')
HERE=os.path.dirname(os.path.abspath(__file__))+'/'
NE=8; EED=np.linspace(0,1,NE+1); CELL=0.01; NG=152; PW=0.6
QN=np.arange(np.log(0.60),np.log(1.80)+0.049,0.05); NN=np.log(np.array([0.7,1.0,1.4,2.0]))
FOOT={'canonical':9.3603e-11,'alt':1.1303e-10}
def ye_(a0): x=1.778e-10/a0; return (-1+np.sqrt(1+4*x*x))/2
def ffun(gN,a0): ye=ye_(a0); return ye/(ye+gN/a0)
def orbits(e,rng):
    """unit a, unit GM: returns s, w_par,w_perp scaled by sqrt(GM/s), z/s"""
    n=len(e); Ma=rng.uniform(0,2*np.pi,n); E=Ma+e*np.sin(Ma)
    for _ in range(11):
        dE=(E-e*np.sin(E)-Ma)/(1-e*np.cos(E)); dE=np.clip(dE,-.5,.5); E-=dE
    ro=1-e*np.cos(E); b=np.sqrt(1-e*e)
    X=np.cos(E)-e;Y=b*np.sin(E);VX=-np.sin(E)/ro;VY=b*np.cos(E)/ro
    o=rng.uniform(0,2*np.pi,n);ci=rng.uniform(-1,1,n);si=np.sqrt(1-ci*ci)
    x=X*np.cos(o)-Y*np.sin(o);y=X*np.sin(o)+Y*np.cos(o);vx=VX*np.cos(o)-VY*np.sin(o);vy=VX*np.sin(o)+VY*np.cos(o)
    z=y*si;y=y*ci;vy=vy*ci; s=np.hypot(x,y); sq=np.sqrt(s)
    return s,(vx*x+vy*y)/s*sq,(-vx*y+vy*x)/s*sq,z/s
def build():
    fn=HERE+'orbgrid.npz'
    if os.path.exists(fn): return np.load(fn)
    rng=np.random.default_rng(11); H=np.zeros((NE,NG,NG)); rb=np.linspace(0,1.5,151); HR=np.zeros((NE,150)); zz=[]
    for k in range(NE):
        for r in range(5):
            e=rng.uniform(EED[k],EED[k+1],1000000); s,a,b,z=orbits(np.minimum(e,.9995),rng); w=s**PW
            i=np.minimum((abs(a)/CELL).astype(int),NG-1);j=np.minimum((abs(b)/CELL).astype(int),NG-1)
            H[k]+=np.bincount(i*NG+j,w,NG*NG).reshape(NG,NG); HR[k]+=np.histogram(np.hypot(a,b),rb,weights=w)[0]
            if r==0: zz.append(rng.choice(z,20000,p=w/w.sum()))
    H/=H.sum((1,2))[:,None,None]; H/=4*CELL**2  # density on the full plane
    HR/=HR.sum(1)[:,None]
    np.savez(fn,H=H,HR=HR,z=np.array(zz)); return np.load(fn)
RST=0.03;NR=201;KST=0.03;NK=260
def gtable(HR):
    r=(np.arange(150)+.5)*.01; R=np.arange(NR)*RST; k=np.arange(NK)*KST
    T=np.zeros((NR,NK,NE),np.float32)
    for a,Ri in enumerate(R):
        kk=np.maximum(k,1e-4)[:,None]; c=(r**2+kk**2-Ri**2)/(2*r*kk); fr=np.arccos(np.clip(c,-1,1))/np.pi
        T[a]=fr@HR.T
    return T
g_=build(); GT=gtable(g_['HR']); ZS=g_['z'].ravel()
# ---------- hidden stars
MB=np.array([.2,.3,.4,.5,.6,.7,.8,.95,1.1,1.3,1.7]); DB=np.array([50,90,140,190,240,290,340,390,440,490.])
def sigal(G): return np.sqrt(.15**2+(.12*10**(.2*(G-14)))**2)
def wobble_lib(mode='main',seed=5,N=24000):
    fn=HERE+f'kicks_{mode}.npz'
    if os.path.exists(fn): return dict(np.load(fn))
    rng=np.random.default_rng(seed); out={}; info=[]
    t=np.sort(rng.uniform(0,5.5,48)); A=np.stack([np.ones(48),t-t.mean()],1); Pinv=np.linalg.pinv(A)
    for a,m in enumerate(MB):
        for b,d in enumerate(DB):
            mu,sg=(4.6,1.8) if m<.6 else (5.0,2.3)
            P=10**rng.normal(mu,sg,N*3); P=P[(P>1)&(P<3e8)][:N]; n=len(P); Py=P/365.25
            q=rng.uniform(.05,1,n) if mode!='heavy' else rng.uniform(.6,1,n)
            MGc=mg_of_mass(m); lt=10**(-.4*MGc)
            mh=np.full(n,float(m))
            for _ in range(12): mh=mass_ms(-2.5*np.log10(np.maximum(lt-10**(-.4*mg_of_mass(np.maximum(q*mh,.08)))*((q*mh)>.08),lt*.45)))
            m3=q*mh; l3=10**(-.4*mg_of_mass(np.maximum(m3,.08)))*(m3>.08); lh=10**(-.4*mg_of_mass(mh)); be=l3/(l3+lh)
            ain=(Py**2*(mh+m3))**(1/3); ph=ain*(q/(1+q)-be)
            e=np.where(P<12,0,rng.uniform(0,.95,n)); T0=rng.uniform(0,2*np.pi,n)
            Ma=(T0[:,None]+2*np.pi*t[None]/Py[:,None]); E=Ma+e[:,None]*np.sin(Ma)
            for _ in range(15): E-=np.clip((E-e[:,None]*np.sin(E)-Ma)/(1-e[:,None]*np.cos(E)),-.7,.7)
            X=np.cos(E)-e[:,None];Y=np.sqrt(1-e*e)[:,None]*np.sin(E)
            o=rng.uniform(0,2*np.pi,(n,1));O=rng.uniform(0,2*np.pi,(n,1));ci=rng.uniform(-1,1,(n,1))
            x=X*np.cos(o)-Y*np.sin(o);y=(X*np.sin(o)+Y*np.cos(o)); z=y*np.sqrt(1-ci**2);y=y*ci
            x,y=x*np.cos(O)-y*np.sin(O),x*np.sin(O)+y*np.cos(O)
            x*=ph[:,None];y*=ph[:,None]; cx=x@Pinv.T;cy=y@Pinv.T
            res=np.sqrt(((x-cx@A.T)**2+(y-cy@A.T)**2).mean(1)/2)/d*1000 # mas per axis
            G=MGc+5*np.log10(d)-5; ruwe=np.sqrt(1+(res/sigal(G))**2)
            rho=np.hypot(x,y).mean(1)/np.maximum(abs(ph),1e-9)*ain/d; dm=-2.5*np.log10(np.maximum(be/(1-be),1e-6))
            keep=(ruwe<1.4)&~((rho>.35)&(dm<3))&~((rho>1.0)&(dm<6))
            vrv=(z[:,1]-z[:,0])/(t[1]-t[0])*ain*q/(1+q)*K
            kx,ky=cx[:,1]*K,cy[:,1]*K
            fast=Py<30; info.append((m,d,keep[fast].mean(),keep[~fast].mean(),fast.mean(),(~(ruwe<1.4))[fast].mean()))
            for nm,sel in(('f',keep&fast),('s',keep&~fast)):
                idx=rng.choice(np.where(sel)[0],3000)
                out[f'{nm}{a}_{b}']=np.stack([kx[idx],ky[idx],vrv[idx],ain[idx],(mh+m3)[idx]-m],1).astype(np.float32)
    res={nm:np.stack([np.stack([out[f'{nm}{a}_{b}'] for b in range(len(DB))]) for a in range(len(MB))]) for nm in'fs'}
    res['info']=np.array(info); np.savez(fn,**res); return res
def draw_kicks(D_,typ,J,rng,lib):
    """per pair J draws: kick vector /vc, mass factor"""
    N=len(D_['s']); M=np.stack([D_['M1'],D_['M2']],1); fr=np.where(M>.6,.45,.3); p1=fr[:,0]/fr.sum(1)
    ib=np.abs(D_['d'][:,None]-DB).argmin(1)[:,None]
    ia=np.abs(np.log(M[:,:,None]/MB)).argmin(2)
    L=lib[typ]; out=np.zeros((N,J,3),np.float32); todo=np.ones((N,J),bool)
    for _ in range(25):
        i,j=np.where(todo)
        if len(i)==0: break
        st=(rng.random(len(i))>p1[i]).astype(int)
        r=L[ia[i,st],ib[i,0],rng.integers(0,L.shape[2],len(i))]
        ok=(r[:,3]<D_['s'][i]/5)&(abs(r[:,2]+rng.normal(size=len(i))*np.minimum(D_['srv'][i],1e4))<np.maximum(3*D_['srv'][i],3*D_['vc'][i]))
        i,j,r=i[ok],j[ok],r[ok]
        out[i,j,0]=r[:,0]/D_['vc'][i];out[i,j,1]=r[:,1]/D_['vc'][i]
        out[i,j,2]=np.sqrt(1+r[:,4]/M[i].sum(1)); todo[i,j]=False
    out[todo]=np.array([50,0,1]); return out
P4=None
def lookup_p(w):
    global P4
    if P4 is None:
        H=g_['H'];P=np.zeros((NG+1,NG+1,NE),np.float32);P[:NG,:NG]=H.transpose(1,2,0);P4=torch.tensor(P.reshape(-1,NE),device=dev)
    a=torch.clamp(w.abs()/CELL-.5,0,NG-1.001); i=a.long(); f=(a-i)
    ix=i[...,0]*(NG+1)+i[...,1]; fx=f[...,:1]; fy=f[...,1:]
    return (P4[ix]*(1-fx)*(1-fy)+P4[ix+NG+1]*fx*(1-fy)+P4[ix+1]*(1-fx)*fy+P4[ix+NG+2]*fx*fy)
GTt=torch.tensor(GT.reshape(-1,NE),device=dev)
def lookup_G(R,k):
    a=torch.clamp(R/RST,0,NR-1.001);b=torch.clamp(k/KST,0,NK-1.001);i=a.long();j=b.long();fx=(a-i)[...,None];fy=(b-j)[...,None];ix=i*NK+j
    return GTt[ix]*(1-fx)*(1-fy)+GTt[ix+NK]*fx*(1-fy)+GTt[ix+1]*(1-fx)*fy+GTt[ix+NK+1]*fx*fy
def tables(D_,lib,seed=1,Jc=128,Jh=512,umaxcut=None,hidden=True):
    rng=np.random.default_rng(seed); N=len(D_['s']); Lc=np.linalg.cholesky(D_['C']).astype(np.float32); T={}
    um=D_['umax'] if umaxcut is None else np.minimum(D_['umax'],umaxcut)
    for typ in(['c','f','s'] if hidden else ['c']):
        J=Jc if typ=='c' else Jh; nodes=NN if typ=='c' else NN[1:2]
        Lq=np.zeros((N,len(QN),len(nodes),NE),np.float32);Pq=np.zeros_like(Lq)
        for a in range(0,N,600):
            sl=slice(a,a+600); sub={k:v[sl] for k,v in D_.items()}; n=len(sub['s'])
            g=rng.normal(size=(n,J//2,2)); g=np.concatenate([g,-g],1).astype(np.float32); eps=np.einsum('nab,njb->nja',Lc[sl],g)
            base=ZS[rng.integers(0,len(ZS),(n,J))][...,None]*sub['zt'][:,None]
            mf=1+.04*rng.normal(size=(n,J))
            if typ!='c':
                k=draw_kicks(sub,typ,J,rng,lib); base=base+k[...,:2]; mf=mf*k[...,2]
            tt=lambda x:torch.tensor(np.asarray(x,np.float32),device=dev)
            eps,base,mf,u,pp,U=map(tt,(eps,base,mf,sub['u'],sub['persp'],um[sl]))
            for c,nn in enumerate(nodes):
                de=base+float(np.exp(nn))*eps; ku=(de+pp[:,None]).norm(dim=-1)
                if umaxcut is not None: ku=de.norm(dim=-1)
                for b,lq in enumerate(QN):
                    qj=mf*float(np.exp(lq))
                    w=(u[:,None]-de)/qj[...,None]
                    Lq[sl,b,c]=(lookup_p(w)/qj[...,None]**2).mean(1).cpu().numpy()
                    Pq[sl,b,c]=lookup_G(U[:,None]/qj,ku/qj).mean(1).cpu().numpy()
        T['L'+typ]=Lq;T['P'+typ]=Pq
    T['um']=um; return T
def lag(x,nodes,torchmod=torch):
    """cubic Lagrange weights; x tensor -> idx (n,4), w (n,4)"""
    h=nodes[1]-nodes[0]; t=(x-nodes[0])/h; i=torch.clamp(torch.floor(t.detach()).long()-1,0,len(nodes)-4); t=t-i
    w=torch.stack([-(t-1)*(t-2)*(t-3)/6,t*(t-2)*(t-3)/2,-t*(t-1)*(t-3)/2,t*(t-1)*(t-2)/6],-1)
    return i[:,None]+torch.arange(4),w
NAMES=['B','lnM','ac','aw','hf','hs','c','lnn','kap']
X0=np.array([.05,0,2,1.8,.2,.08,.003,0.,0.15])
BND=[(-.45,.9),(-.4,.4),(-.95,6),(-.95,6),(0,.8),(0,.8),(0,.2),(-.35,.69),(0,.8)]
class Fit:
    def __init__(s,D_,T,a0,mask=None,fix=None,same=False,mprior=.10):
        N=len(D_['s']); m=np.ones(N,bool) if mask is None else mask; t=lambda x:torch.tensor(np.asarray(x[m],np.float64))
        s.f=t(ffun(D_['gN'],a0)); s.ls=t(np.log(D_['s'])); s.lm=t(np.log((D_['M1']+D_['M2'])/1.4)); s.n=int(m.sum())
        s.T={k:t(v) for k,v in T.items() if k!='um'}; s.U=1/(np.pi*t(T['um'])**2); s.cs=(torch.exp(s.ls)/1e4)**1.6
        s.fix={'kap':0.} if fix is None else {'kap':0.,**fix}; s.same=same; s.hid='Lf' in T; s.mp=mprior; s.ix=torch.arange(s.n)[:,None]
        if s.fix.get('kap',0) is None: del s.fix['kap']
        if not s.hid: s.fix.update(hf=0.,hs=0.)
        s.ed=torch.tensor(EED)
    def per(s,x):
        B,lnM,ac,aw,hf,hs,c,lnn,mixw=x; kap=0.
        if s.same: aw=ac
        lq=.5*(lnM+kap*s.lm)+torch.log(torch.clamp(1+B*s.f,.2)); lq=torch.clamp(lq,QN[0]+.001,QN[-1]-.001)
        i,w=lag(lq,QN)
        al=ac+(aw-ac)*(s.ls-np.log(3e3))/np.log(4.); al=torch.clamp(al,-.97,8)
        ew=s.ed[1:][None]**(al[:,None]+1)-torch.cat([torch.zeros(s.n,1,dtype=torch.float64),s.ed[1:-1][None]**(al[:,None]+1)],1)
        wl=((1-(1-s.ed[1:])**2)-(1-(1-s.ed[:-1])**2))[None]; ew=(1-mixw)*ew+mixw*wl
        nw=[]  # Lagrange on 4 irregular nodes
        for a in range(4):
            p=1.
            for b in range(4):
                if b!=a:p=p*(lnn-NN[b])/(NN[a]-NN[b])
            nw.append(p)
        nw=torch.stack([torch.as_tensor(p,dtype=torch.float64) for p in nw])
        def g(k,nw_): 
            t=s.T[k][s.ix,i] # n,4,nn,NE
            return torch.einsum('nqae,nq,a,ne->n',t,w,nw_,ew)
        ci=torch.clamp(c*s.cs,max=.5); one=torch.ones(1,dtype=torch.float64)
        h0=1-hf-hs; L=h0*g('Lc',nw);P=h0*g('Pc',nw)
        if s.hid: L=L+hf*g('Lf',one)+hs*g('Ls',one);P=P+hf*g('Pf',one)+hs*g('Ps',one)
        return torch.clamp((1-ci)*L+ci*s.U,1e-9)/torch.clamp((1-ci)*P+ci,1e-6)
    def nlp(s,x):
        pr=.5*(x[1]/s.mp)**2+.5*(x[6]/.01)**2+.5*(x[7]/.3)**2+.5*(x[8]/.1)**2
        pr=pr+500*torch.clamp(x[4]+x[5]-.9,min=0)**2
        return -torch.log(s.per(x)).sum()+pr
    def pr(s,x):
        i=np.array([1/s.mp**2,1/.01**2,1/.3**2,1e-9]); k=[1,6,7,8]; ov=max(x[4]+x[5]-.9,0)
        g=np.zeros(9);H=np.zeros((9,9)); g[k]=i*x[k]; H[k,k]=i; g[[4,5]]+=1000*ov
        return .5*(i*x[k]**2).sum()+500*ov**2,g,H
    def lnl(s,x):
        with torch.no_grad(): return torch.log(s.per(torch.tensor(np.asarray(x,float)))).numpy()
    def val(s,x): return -s.lnl(x).sum()+s.pr(x)[0]
    def run(s,fixB=None,x0=None,tol=.004,itmax=30):
        """damped Gauss-Newton on per-pair scores (numerical derivatives), bounds by active set"""
        fx=dict(s.fix)
        if fixB is not None: fx['B']=fixB
        if s.same: fx['aw']=0.
        x=np.array(X0 if x0 is None else x0,float)
        for n,v in fx.items(): x[NAMES.index(n)]=v
        fr=[i for i,n in enumerate(NAMES) if n not in fx]; h=np.array([.01,.01,.05,.05,.01,.01,.0005,.02,.02]); lo=np.array([q[0] for q in BND]);hi=np.array([q[1] for q in BND])
        x=np.clip(x,lo,hi); v=s.val(x); lam=1e-3
        for it in range(itmax):
            S=np.zeros((s.n,9))
            for i in fr:
                a=x.copy();b=x.copy();a[i]=min(x[i]+h[i],hi[i]);b[i]=max(x[i]-h[i],lo[i]); S[:,i]=(s.lnl(a)-s.lnl(b))/(a[i]-b[i])
            _,pg,pH=s.pr(x); g=-S.sum(0)+pg; H=S.T@S+pH
            act=[i for i in fr if not((x[i]<=lo[i]+1e-9 and g[i]>0)or(x[i]>=hi[i]-1e-9 and g[i]<0))]
            ok=False
            for _ in range(8):
                HH=H[np.ix_(act,act)];st=-np.linalg.solve(HH+lam*np.diag(np.diag(HH)),g[act]); y=x.copy();y[act]+=st;y=np.clip(y,lo,hi);vv=s.val(y)
                if vv<v: ok=True;break
                lam=max(lam*8,.03)
            if not ok: break
            dv=v-vv; x,v=y,vv; lam=max(lam/6,1e-4)
            if dv<tol: break
        s.H=H;s.act=act
        if s.same: x[3]=x[2]
        return x,v
    def profile(s):
        x,v=s.run(); x2,v2=s.run(x0=np.r_[max(x[0]-.1,-.3),0,.5,.5,.3,.05,.001,0,0]); 
        if v2<v:x,v=x2,v2
        B=x[0]; e=[]
        for sg in(-1,1):
            h=.05; 
            for _ in range(4):
                b=B+sg*h; y,vv=s.run(fixB=b,x0=x)
                if vv<v-1e-3: x,v=y,vv; B=b
                dv=max(2*(vv-v),1e-3); h2=h/np.sqrt(dv)
                if .6<dv<1.7: break
                h=np.clip(h2,h/4,h*3)
            e.append(h/np.sqrt(dv))
        return x,v,e
def simulate(D_,x,a0,rng,lib,boost=None):
    """a made-up sky: every pair keeps s, masses, errors; motions drawn anew, pair-finder's cut applied"""
    B,lnM,ac,aw,hf,hs,c,lnn,mixw=x; kap=0.; N=len(D_['s']); u=np.zeros((N,2)); todo=np.arange(N); Lc=np.linalg.cholesky(D_['C'])*np.exp(lnn); typ=np.zeros(N,int)
    f=ffun(D_['gN'],a0); lm=np.log((D_['M1']+D_['M2'])/1.4)
    for it in range(60):
        n=len(todo)
        if n==0:break
        sub={k:v[todo] for k,v in D_.items()}
        al=np.clip(ac+(aw-ac)*np.log(sub['s']/3e3)/np.log(4),-.97,8)
        if boost is None:
            R=12; e=np.minimum(rng.random((n,R))**(1/(al[:,None]+1)),.9995); e=np.where(rng.random((n,R))<mixw,1-np.sqrt(rng.random((n,R))),e); e=np.repeat(e[:,:1],R,1); s,a,b,z=[q.reshape(n,R) for q in orbits(e.ravel(),rng)]
            w=(s/2)**PW; pick=(rng.random((n,R))<w).argmax(1); I=np.arange(n); v=np.stack([a[I,pick],b[I,pick]],1); z=z[I,pick]
            q=np.exp(.5*(lnM+kap*lm[todo]))*(1+B*f[todo])
        else: v,z=boost(sub,al,rng); q=np.exp(.5*lnM)
        q=q*(1+.04*rng.normal(size=n)); r=rng.random(n); t=np.where(r<hf,1,np.where(r<hf+hs,2,0)); k=np.zeros((n,3));k[:,2]=1
        for ty,nm in((1,'f'),(2,'s')):
            j=np.where(t==ty)[0]
            if len(j): k[j]=draw_kicks({kk:vv[j] for kk,vv in sub.items()},nm,1,rng,lib)[:,0]
        un=v*(q*k[:,2])[:,None]+k[:,:2]+z[:,None]*sub['zt']+np.einsum('nab,nb->na',Lc[todo],rng.normal(size=(n,2)))
        ch=rng.random(n)<np.minimum(c*(sub['s']/1e4)**1.6,.5); rr=sub['umax']*np.sqrt(rng.random(n));ph=rng.uniform(0,2*np.pi,n)
        un[ch]=np.stack([rr*np.cos(ph),rr*np.sin(ph)],1)[ch]; t=np.where(ch,3,t)
        ok=ch|(np.hypot(*(un+sub['persp']).T)<sub['umax']); u[todo[ok]]=un[ok];typ[todo[ok]]=t[ok];todo=todo[~ok]
    E=dict(D_);E['u']=u;return E,typ
