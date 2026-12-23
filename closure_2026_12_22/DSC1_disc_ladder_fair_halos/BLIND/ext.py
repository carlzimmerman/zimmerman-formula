# extended halo models and free parameters
from lad import *
from scipy.optimize import minimize
class XModel(Model):
    """p: shift (dex halo mass), slope (dex per dex in ordinary mass about 10.5), curv, dc (dex conc.), kg (dex halo mass per dex gas/star ratio about 0.3),
    core: 'dc14', nu: contraction exponent (0 none, 0.8 near Gnedin, 1 Blumenthal, negative = expansion), la: dex shift in a0, bymass: relation from ordinary mass = power law"""
    def __init__(s,name,a0=None,p=None,core=None,bymass=False,conc='std',mode='mean',rel=None,scale_R=0.0):
        super().__init__(name,a0=a0,conc=conc,mode=mode); s.p=dict(p or {}); s.core=core; s.by=bymass; s.rel=rel; s.sR=scale_R
    def lmh(s,ms,mg):
        g=lambda k:s.p.get(k,0.0)
        x=np.log10(ms+mg)-10.5
        if s.by: l=11.9+1.0*x
        elif s.rel is not None: l=np.interp(np.log10(ms),*s.rel)
        else:
            t=(s.shift,s.slope); s.shift=s.slope=0.; l=Model.lmh(s,ms,mg); s.shift,s.slope=t
        q=np.clip(np.log10(mg/ms),-2,2)+0.3
        return l+g('shift')+g('slope')*x+g('curv')*x*x+g('kg')*q
    def logV(s,a,st=0.,ga=0.,di=0.,hm=0.,hc=0.):
        g=lambda k:s.p.get(k,0.0)
        D=10**np.asarray(di); fs=10**(np.asarray(st)+g('lst')); fg=10**np.asarray(ga)
        b=np.maximum((a.b_gas.values*fg+(a.b_disc.values+a.b_bul.values)*fs)*D,1e-3); R=a.R.values*D*10**(s.sR+g('lR'))
        ms=a.ms.values*fs*D*D; mg=a.mg.values*fg*D*D
        if s.name=='law':
            A=s.a0*10**g('la'); return 0.5*np.log10(0.5*(b+np.sqrt(b*b+4*A*R*b)))
        if s.name=='btfr': return 0.25*np.log10(G*(ms+mg)*s.a0*10**g('la'))+g('sl4')*(np.log10(ms+mg)-10.5)
        lM=np.clip(s.lmh(ms,mg)+hm,8,15.8); c=s.cc(lM)*10**(np.asarray(hc)+g('dc'))
        if s.core=='dc14': v2=v2_dc14(lM,c,R,np.log10(ms)-lM)
        elif g('nu')!=0 or s.core=='nu':
            v2=v2_contr(lM,c,R,b,g('nu'))
        else: v2=v2_halo(lM,c,R)
        return 0.5*np.log10(b+v2)
def v2_dc14(lM,c,R,X):
    X=np.clip(X,-4.1,-1.3)
    al=2.94-np.log10(10**((X+2.33)*-1.08)+10**((X+2.33)*2.29)); be=4.23+1.34*X+0.26*X*X; ga=-0.06+np.log10(10**((X+2.56)*-0.68)+10**(X+2.56))
    cs=c*(1+0.00003*np.exp(3.4*(X+4.5))); rv=r200(lM); r2=rv/cs; rs=r2/((2-ga)/(be-2))**(1/al)
    u=np.linspace(0,1,161)[1:]-0.5/160       # integrate m(r)=int r^2 rho with r=rmax*u^2
    def m(rm):
        r=rm[:,None]*u[None,:]**2; y=r/rs[:,None]; rho=y**(-ga[:,None])*(1+y**al[:,None])**(-(be-ga)[:,None]/al[:,None])
        return (r*r*rho*2*u[None,:]*rm[:,None]).sum(1)/160
    return G*FC*10**lM*m(R)/m(rv)/R
def v2_contr(lM,c,R,b,nu):
    """dark shell now at R came from ri; R/ri=Gam^nu with Gam=ri*M_i(ri)/(R*(Mb(R)+Mdm))/... (Dutton et al. style, spherical baryons)"""
    Mb=b*R/G; rv=r200(lM); M=lambda r:10**lM*m_nfw(r*c/rv)/m_nfw(c)
    lo=np.log(R)-1.6; hi=np.log(R)+1.6
    # full contraction: R (Mb+FC M(ri)) = ri M(ri);  Gam=R/ri(full) ; actual ri = R/Gam^nu
    for _ in range(40):
        mid=0.5*(lo+hi); ri=np.exp(mid); f=ri*M(ri)-R*(Mb+FC*M(ri)); hi=np.where(f>0,mid,hi); lo=np.where(f>0,lo,mid)
    Gam=R/np.exp(0.5*(lo+hi)); ri=R/Gam**nu
    return G*FC*M(ri)/R
def freefit(a,mk_,names,pri,x0=None,**k):
    """outer search over named parameters with gaussian priors, inner linear fit of shared scales and own scatters"""
    P=np.array([pri[n] for n in names]); it=k.pop('it',2)
    st=[None]
    def f(x):
        F=Fit(a,mk_(dict(zip(names,x))),**k); r=F.fit(sc0=st[0],it=it); st[0]=None
        return r['L']+(np.array(x)**2/P**2).sum()
    x0=np.zeros(len(names)) if x0 is None else np.array(x0,float)
    smp=np.vstack([x0]+[x0+np.eye(len(names))[i]*0.15 for i in range(len(names))])
    r=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=smp,xatol=4e-3,fatol=0.03,maxiter=260))
    F=Fit(a,mk_(dict(zip(names,r.x))),**k); q=F.fit()
    return r.fun,dict(zip(names,np.round(r.x,3))),q,F
