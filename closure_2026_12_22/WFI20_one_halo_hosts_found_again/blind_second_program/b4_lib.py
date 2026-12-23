"""WFI20 blind: from the stacks to numbers, tables against D, and the joint fit."""
import os, numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import erf
from scipy.stats import chi2 as CH
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.abspath(os.path.join(HERE,'..','..','..','_external_data','wfi20_blind'))
UA=[-.2,-.1,0,.1,.2,.3,.42,.55]; UC=[0,.1,.2,.3,.42,.55]
WL=np.array([.055,.08,.10,.13,.17,.21,.25]); WL=WL/WL.sum()
SH={'DESI':[0,1,2],'fresh':[3,4,5]}; QG=np.round(np.arange(0,1.001,.05),3)
_c={}
def load(way,u):
    k='st_%s_%+.3f.npz'%(way,u)
    if k not in _c: z=np.load(os.path.join(OUT,k)); _c[k]={n:z[n] for n in z.files}
    return _c[k]
vm=np.arange(60)*25+12.5; ve=np.arange(61)*25.
def width(h):
    """peak plus flat floor, maximum likelihood, on |dv| up to 1500 km/s; gives ln s and the pairs in the peak"""
    n=h.sum()
    def f(p,full=False):
        s=np.exp(p); G=np.diff(erf(ve/s/np.sqrt(2)))/erf(1500/s/np.sqrt(2)); x=.7
        for _ in range(200):       # share of the peak by repeated weighting
            m=x*G+(1-x)/60; y=(h*x*G/m).sum()/n
            if abs(y-x)<1e-7: break
            x=y
        L=-(h*np.log(x*G+(1-x)/60)).sum()/n
        return (L,x) if full else L
    r=minimize_scalar(f,bounds=(np.log(40),np.log(700)),method='bounded',options=dict(xatol=1e-6))
    return r.x,f(r.x,True)[1]*n
AR=(500.**2-30**2)/(1000.**2-700**2)
def stats(way,u,qs=QG,cells=None,eq=False,rad=None):
    """light in seven rings, D's mean mass, ln pull and ln number per sample [class,shell,q]"""
    z=load(way,u); c=np.arange(27) if cells is None else cells; S=lambda x,ax:x.take(c,axis=ax).sum(ax)
    w=S(z['w'],1); o=dict(m=S(z['mc'],1)/S(z['wc'],1),sat=1-S(z['wc'],1)/w)
    o['light']=S(z['light'],2)/w[None,:,None]
    h=S(z['hist'],1); h=h.sum(3) if rad is None else h[:,:,:,rad]; n=S(z['num'],1)
    nq=n[:,:,0]+0; o['s']=np.zeros((3,6,len(qs))); o['n']=np.zeros((3,6,len(qs))); o['wp']=np.zeros((3,6)); o['wn']=np.zeros((3,6))
    for k in range(3):
        for l in range(6):
            for i,q in enumerate(qs):
                o['s'][k,l,i],pk=width(h[k,l,0]+q*h[k,l,1])
                a=n[k,l,0]+q*n[k,l,1]; net=a[0]-AR*a[1]; o['n'][k,l,i]=np.log(net/w[k])
            o['wp'][k,l]=pk; o['wn'][k,l]=net**2/(a[0]+AR**2*a[1])
    return o
class Table:
    """ln light, ln pull, ln number against D and q, all against u = 0 and q = 1"""
    def __init__(t,way,cells=None,eq=False,rec=0,us=None):
        us=us or (UA if way=='A' else [-.2,-.1]+UC)
        src=[('A' if u<0 else way,u) for u in us]; st=[stats(w,u,cells=cells) for w,u in src]; z=st[us.index(0)]
        t.us=us; t.st=st; t.ref=z
        t.D=np.array([s['m']-z['m'] for s in st]).T                         # [class,u]
        t.L=np.array([lightratio(s,z,rec) for s in st]).T
        t.P={};t.N={}
        for sm in SH: t.P[sm],t.N[sm]=[np.array(x) for x in zip(*[pn(s,z,sm,eq) for s in st])]   # [u,class,q]
    def at(t,sm,k,D,q,smooth=False):
        """model for class k at an array of D and one q"""
        o=np.argsort(t.D[k]); x=t.D[k][o]; f=q/.05; i=min(int(f),19); f-=i
        g=lambda T:T[o,k,i]*(1-f)+T[o,k,i+1]*f
        L=t.L[k][o]; P=g(t.P[sm]); N=g(t.N[sm])
        if smooth: return [np.polyval(np.polyfit(x,y,2),D) for y in (L,P,N)]
        return [np.interp(D,x,y) for y in (L,P,N)]
def lightratio(s,z,rec=0): return ((s['light'][rec]/z['light'][rec])*WL).sum(1)
def pn(s,z,sm,eq=False,qi=None):
    P=np.zeros((3,s['s'].shape[2]));N=P.copy()
    for k in range(3):
        l=SH[sm]; wp=np.ones(3) if eq else z['wp'][k,l]; wn=np.ones(3) if eq else z['wn'][k,l]
        P[k]=np.average(2*(s['s'][k,l]-z['s'][k,l,-1][:,None]),axis=0,weights=wp)
        N[k]=np.average(s['n'][k,l]-z['n'][k,l,-1][:,None],axis=0,weights=wn)
    return P,N
SKY=dict(light=[.615,.745,.601],DESI=([.137,.011,-.276],[.049,-.062,-.396]),fresh=([-.066,.013,-.140],[.057,-.065,-.403]))
ERR=dict(light=[.088,.051,.030],DESI=([.034,.027,.031],[.021,.013,.019]),fresh=([.069,.056,.050],[.055,.029,.026]))
def cov(sm,half=1.):
    e=[np.array(ERR['light']),np.array(ERR[sm][0]),np.array(ERR[sm][1])]
    ex=[.05,0,.05]; cm=[.04,.06,.10]
    return [np.linalg.inv(np.diag(a**2+b**2)+(c*half)**2) for a,b,c in zip(e,ex,cm)]
def fit(t,sm,sky,half=1.,use=(0,1,2),lightscale=None,smooth=False,sm_err=None):
    """best D of each class and q; sky = three groups of three. lightscale='free': light times s"""
    Ci=cov(sm_err or sm,half); lo=t.D.min(1); hi=t.D.max(1); sky=[np.array(x) for x in sky]
    grid=[np.linspace(lo[k],hi[k],45) for k in range(3)]
    def quad(R):  # R[group][class] broadcastable arrays
        x=0
        for g in use:
            C=Ci[g]
            for a in range(3):
                for b in range(3): x=x+C[a,b]*R[g][a]*R[g][b]
        return x
    shp=[(-1,1,1),(1,-1,1),(1,1,-1)]
    def ev(D,q,s=1.):
        m=[t.at(sm,k,np.array([D[k]]),q,smooth) for k in range(3)]
        return quad([[sky[g][k]-m[k][g][0]*(s if g==0 else 1) for k in range(3)] for g in range(3)])
    cand=[]
    for s in ([1.] if lightscale is None else np.arange(.4,1.6,.1)):
        for q in QG[::2]:
            m=[t.at(sm,k,grid[k],q,smooth) for k in range(3)]
            X=quad([[(sky[g][k]-m[k][g]*(s if g==0 else 1)).reshape(shp[k]) for k in range(3)] for g in range(3)])
            i=np.unravel_index(X.argmin(),X.shape); cand.append((X[i],[grid[k][i[k]] for k in range(3)]+[q]+([] if lightscale is None else [s])))
    cand.sort(key=lambda c:c[0]); bd=[(lo[k],hi[k]) for k in range(3)]+[(0,1)]+([] if lightscale is None else [(.2,2.5)]); best=None
    f=lambda p:ev(p[:3],min(max(p[3],0),1),*p[4:])
    for c in cand[:3]:
        r=minimize(f,c[1],method='Powell',bounds=bd,options=dict(xtol=1e-4,ftol=1e-6))
        r=minimize(f,r.x,method='Nelder-Mead',bounds=bd,options=dict(xatol=1e-4,fatol=1e-5,maxiter=4000))
        if best is None or r.fun<best.fun: best=r
    m=[t.at(sm,k,np.array([best.x[k]]),best.x[3],smooth) for k in range(3)]
    return dict(chi2=float(best.fun),D=best.x[:3],q=best.x[3],s=best.x[4] if lightscale else 1.,model=np.array([[m[k][g][0] for k in range(3)] for g in range(3)]),
                p=float(CH.sf(best.fun,3*len(use)-4)))
def word(p): return 'ONE HALO FITS ALL THREE' if p>=.05 else 'NO ONE HALO FITS' if p<.01 else 'CANNOT TELL'
