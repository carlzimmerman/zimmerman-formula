"""marginal likelihood per galaxy: halos against one law, same nuisances."""
from rev_lib import *
from scipy.optimize import minimize
LN=np.log(10); SU=0.10; LGA=np.log10
CT={c:cmodel(c) for c in CSC}
_H={}
def H(rel):
    if rel not in _H: _H[rel]=halo_of_star(rel,'count')
    return _H[rel]
def dc14(r,lM,lc,X):
    X=np.clip(X,-4.1,-1.3); al=2.94-LGA((10**(X+2.33))**-1.08+(10**(X+2.33))**2.29); be=4.23+1.34*X+.26*X*X
    ga=-.06+LGA((10**(X+2.56))**-.68+10**(X+2.56)); c=10**lc*(1+3e-5*np.exp(3.4*(X+4.5)))
    rv=(3*10**lM/(4*np.pi*200*RHOC))**(1/3.); r2=rv/c; rs=r2/((2-ga)/(be-2))**(1/al)
    from scipy.special import hyp2f1      # outer slope may be below 3, so no incomplete beta function
    p=(3-ga)/al
    def m(x): return x**(3-ga)*hyp2f1(p,(be-ga)/al,1+p,-x**al)
    return G*(1-FB)*10**lM*m(r/rs)/m(rv/rs)/r
def model(z,s,m,U=0.5):
    """predicted V at the listed radii. m: dict kind, params"""
    d=np.exp(s['eD']/s['D']*z[0]); i=np.radians(np.clip(s['i']+s['ei']*z[1],8,90)); u=10**(SU*s.get('su',1.)*z[2]); ub=10**(SU*s.get('su',1.)*z[3])
    r=s['r']*d; b2=d*(s['vg2']+U*u*s['vd2']+1.4*U*ub*s['vb2'])
    if m['k']=='law':
        a0=10**(m['a']+m.get('s',0)*z[4])/ACC; b=np.maximum(b2,1e-3)/r
        g=formB(b,a0) if not m.get('rar') else b/(-np.expm1(-np.sqrt(b/a0)))
        v2=g*r
    else:
        ls=LGA(1e9*d*d*(U*u*(s['L']-s['Lb'])+1.4*U*ub*s['Lb'])); mu,sg=H(m['rel'])
        lM=np.interp(ls,sgrid,mu)+m.get('sh',0)+m.get('sm',1.)*np.interp(ls,sgrid,sg)*z[4]
        lc=np.interp(lM,lm,CT[m.get('c','diemer19')])+CSC[m.get('c','diemer19')]*z[5]
        v2=b2+(dc14(r,lM,lc,ls-lM) if m.get('dc') else vh2(r,lM,lc,b2,m.get('con',0)))
    return np.sqrt(np.maximum(v2,1.))*np.sin(i)/np.sin(np.radians(s['i']))
def npar(m): return 6 if m['k']=='halo' else 5
def lnZ(s,m,f,U=0.5,full=False,z0=None):
    n=npar(m); sig=np.sqrt(s['e']**2+(f*s['V'])**2+1.0); z=np.zeros(n) if z0 is None else np.array(z0,float); lam=1e-2
    fc=abs(m.get('fc',0))
    if fc>0:      # errors that go together along the curve (motions that are not circular, warps, disc shape); length 2 disc scales
        C=np.diag(sig**2)+fc**2*np.outer(s['V'],s['V'])*np.exp(-abs(s['r'][:,None]-s['r'][None])/(2*max(s['Rd'],.2)))
        ch=np.linalg.cholesky(C); Li=np.linalg.inv(ch); ld=np.log(np.diag(ch)).sum()
        def res(z): return Li@(s['V']-model(z,s,m,U))
    else:
        ld=np.log(sig).sum()
        def res(z): return (s['V']-model(z,s,m,U))/sig
    q=res(z); F=q@q+z@z
    for it in range(40):
        J=np.empty((len(q),n))
        for k in range(n):
            e=np.zeros(n); e[k]=1e-3; J[:,k]=(res(z+e)-res(z-e))/2e-3
        Hh=np.eye(n)+J.T@J; gr=J.T@q+z; dF=0
        for _ in range(12):
            st=-np.linalg.solve(Hh+lam*np.diag(np.diag(Hh)),gr); z1=np.clip(z+st,-6,6); q1=res(z1); F1=q1@q1+z1@z1
            if F1<F: dF=F-F1; z,q,F=z1,q1,F1; lam=max(lam/5,1e-7); break
            lam*=5
        else: break
        if dF<1e-4: break
    J=np.empty((len(q),n))
    for k in range(n):
        e=np.zeros(n); e[k]=1e-3; J[:,k]=(res(z+e)-res(z-e))/2e-3
    Hh=np.eye(n)+J.T@J
    L=-.5*F-.5*np.linalg.slogdet(Hh)[1]-ld-.5*len(q)*np.log(2*np.pi)
    return (L,z,Hh,sig) if full else L
def is_check(s,m,f,N=4000,seed=1,U=.5):
    L,z,Hh,sig=lnZ(s,m,f,U,True); C=np.linalg.inv(Hh)*1.5; ch=np.linalg.cholesky(C); n=len(z); rg=np.random.default_rng(seed); nu=6
    e=rg.standard_normal((N,n)); w=rg.chisquare(nu,N)/nu; X=z+(e@ch.T)/np.sqrt(w)[:,None]
    from scipy.special import gammaln
    lq=gammaln((nu+n)/2)-gammaln(nu/2)-n/2*np.log(nu*np.pi)-np.log(np.diag(ch)).sum()-(nu+n)/2*np.log1p((e*e).sum(1)/w/nu)
    lp=np.array([-.5*(((s['V']-model(x,s,m,U))/sig)**2).sum()-.5*x@x for x in X])-n/2*np.log(2*np.pi)-np.log(sig).sum()-.5*len(sig)*np.log(2*np.pi)
    w=lp-lq; return L,np.logaddexp.reduce(w)-np.log(N)
def fit(S,m,free,x0,U=.5):
    """free: names of global numbers besides the floor f"""
    W={}
    def nll(x):
        f=np.exp(x[0]); mm=dict(m); mm.update({k:(v if k not in('s','sm') else abs(v)) for k,v in zip(free,x[1:])})
        t=0.
        for j,s in enumerate(S):
            L,z,_,_=lnZ(s,mm,f,U,True,W.get(j)); W[j]=z; t-=L
        return t
    x=np.r_[np.log(.05),x0]; n=len(x); sim=np.vstack([x]+[x+np.eye(n)[k]*(.25 if k==0 else .12) for k in range(n)])
    o=minimize(nll,x,method='Nelder-Mead',options=dict(initial_simplex=sim,xatol=.004,fatol=.05,maxfev=140))
    f=np.exp(o.x[0]); mm=dict(m); mm.update({k:(v if k not in('s','sm') else abs(v)) for k,v in zip(free,o.x[1:])})
    return dict(x=[float(f)]+[float(v) for v in o.x[1:]],lnL=float(-o.fun),each=[float(max(lnZ(s,mm,f,U),lnZ(s,mm,f,U,True,W[j])[0])) for j,s in enumerate(S)],m=mm)
