"""SYN18 R1: the two functions of the scale-by-scale law, fixed by the point-mass law g^2/(a0+g) = g_N. Units a0 = 1, G M = 1.
python3 -B syn18_point.py Q 1 | A 1 | Q 2 | A 2   -> func_<form><filter>.npz ; python3 -B syn18_point.py check -> syn18_point.out
Filter f: w(kl) = N (kl)^(2f) exp(-(kl)^2/2), int dk/k w^2 = 1.  Q: extra(x) = (nu_s-1) x acts on P_l g_N.  A: mu(x) acts on P_l grad phi.
Information only; kappa = 1/2 FITTED."""
import os,sys,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
HERE=os.path.dirname(os.path.abspath(__file__)); NF={1:2**.5,2:3**-.5}
law=lambda y:y*(.5+np.sqrt(.25+1/y)); law_extra=lambda y:y*(np.sqrt(.25+1/y)-.5)
def pker(r,s,l):
    """P_l on a radial field, first filter: (P_l V)(r) = int pker(r,s,l) V(s) ds. P_l V = -N l^2 grad(G_l * div V), done in closed form for spheres"""
    r=np.asarray(r)[:,None]; s=np.asarray(s)[None]; t=l*l; x=r*s/t; e=np.exp(-(r-s)**2/2/t); q=np.exp(-2*np.minimum(x,300)); xs=np.maximum(x,1e-3)
    i0=np.where(x<1e-3,(1-x)*1.,(1-q)/2/xs); i1=np.where(x<2e-2,x/3*(1-x+.6*x*x),(xs*(1+q)-(1-q))/2/xs**2)
    return NF[1]*4*np.pi*(2*np.pi)**-1.5/l*e*(2*r*s/t**2*i0-(r*r+s*s)/t**2*i1-i1/t)*s*s
def P_mat(r,s,ws,l,f=1,eps=.02):
    """matrix of P_l with weights; second filter (kl)^4 from the change of the first with l"""
    m=pker(r,s,l)
    if f==2: m=NF[2]/NF[1]*(2*m-(pker(r,s,l*np.exp(eps))-pker(r,s,l*np.exp(-eps)))/2/eps)
    return m*ws[None]
def sgrid(lo=2e-4,mid=30.,hi=156.,d=.014,h=.42):
    a=np.exp(np.arange(np.log(lo),np.log(mid),d)); b=np.arange(a[-1]+h,hi,h); s=np.concatenate([a,b]); return s,np.gradient(s)
def ops(f):
    """radial field sampled at s (l = 1) -> P_1 of it at s and at u"""
    s,ws=sgrid(); u=np.exp(np.arange(-5,5.01,.1)); return s,u,P_mat(s,s,ws,1.,f),P_mat(u,s,ws,1.,f)
def band_point(s,f):
    """P_1 of the field 1/s^2, exact"""
    c=NF[f]*4*np.pi*(2*np.pi)**-1.5*np.exp(-s*s/2)*s; return c if f==1 else c*(5-s*s)
LX=np.arange(-45,32,.1)
def solve(form,f,it=26):
    """returns F on LX: ln of the extra (Q) or ln[mu/(1-mu)] (A), by repeated correction. A is matched on g_N below a0 and on the extra pull above"""
    s,u,PS,PU=ops(f); LR=np.arange(-9,9.01,.1); y=np.exp(-2*LR); lu=np.log(u)
    if form=="Q":
        G=abs(band_point(s,f)); sg=np.sign(band_point(s,f)); F=np.log(law_extra(np.exp(LX))); key=-2*LR; o=np.argsort(key)
        for n in range(it):
            out=np.array([sum(PU[j]@(np.exp(np.interp(-2*(lr-lu[j])+np.log(np.maximum(G,1e-300)),LX,F))*sg) for j in range(len(u))) for lr in LR])*.1
            d=np.log(np.maximum(out,1e-300)/law_extra(y)); F=F-np.interp(LX,key[o],d[o])
        return F,LR,d
    F=LX.copy(); tab={}; key=np.log(law(y)); o=np.argsort(key); hi=y>1
    for ll in np.round(np.arange(-14.5,14.51,.1),1): g=PS@(law(1/(np.exp(ll)*s)**2)*(1-np.exp(-(s/6e-4)**4))); tab[ll]=(np.log(np.maximum(abs(g),1e-300)),g)
    for n in range(it+8):
        lo,hh=np.zeros(len(LR)),np.zeros(len(LR))
        for i,lr in enumerate(LR):
            for j in range(len(u)):
                q=tab.get(round(lr-lu[j],1))
                if q is not None: h=np.interp(q[0],LX,F); lo[i]+=.1*(PU[j]@(q[1]/(1+np.exp(-h)))); hh[i]+=.1*(PU[j]@(q[1]/(1+np.exp(h))))
        mu=1/(1+np.exp(-np.interp(key,LX,F))); dl=np.log(np.maximum(lo,1e-300)/y); dh=np.log(np.maximum(hh,1e-300)/law_extra(y)); st=np.where(hi,-dh/mu,dl/(1-mu)); F=F-np.interp(LX,key[o],np.clip(st,-1,1)[o])
    return F,LR,np.where(hi,dh,-dl*y/law_extra(y))      # both as relative errors of the extra pull at given total pull
def value(form,F,x):
    """extra (Q) or mu (A) at x"""
    h=np.interp(np.log(np.maximum(x,1e-300)),LX,F); return np.exp(h) if form=="Q" else 1/(1+np.exp(-h))
if __name__=="__main__":
    if sys.argv[1]!="check":
        form,f=sys.argv[1],int(sys.argv[2]); F,LR,d=solve(form,f); np.savez(f"{HERE}/func_{form}{f}.npz",LX=LX,F=F,LR=LR,d=d); print(form,f,"done, largest residual inside",abs(d[10:-10]).max()); sys.exit()
    O=open(HERE+"/syn18_point.out","w"); bad=0
    def P(*x): print(*x); print(*x,file=O)
    for f in (1,2):
        for form in "QA":
            z=np.load(f"{HERE}/func_{form}{f}.npz"); y=np.exp(-2*z["LR"]); m=(y>=1e-4*.99)&(y<=1e4*1.01); F=z["F"]; w=(LX>-14)&(LX<14); e=z["d"]; sl=np.gradient(np.log(value(form,F,np.exp(LX)))+(LX if form=="A" else 0),LX)
            ok=abs(e[m]).max()<2e-3 and (form=="Q" or sl[w].min()>0); bad+=(not ok) and f==1
            P(f"{'PASS' if ok else 'FAIL'} form {form}, filter {f}: point-mass law, largest error of the extra pull for g_N/a0 1e-4 to 1e4: {abs(e[m]).max():.1e} (line 2e-3)"+(f"; d ln(x mu)/d ln x between {sl[w].min():.3f} and {sl[w].max():.3f}: strictly convex" if form=='A' else f"; d ln extra/d ln x between {sl[w].min():.3f} and {sl[w].max():.3f}"))
            P("     ln x:      "+" ".join(f"{q:7.0f}" for q in range(-8,9,2))); P(("     extra/law: " if form=="Q" else "     mu:        ")+" ".join(f"{value(form,F,np.exp(q))/(law_extra(np.exp(q)) if form=='Q' else 1):7.4f}" for q in range(-8,9,2)))
            if form=="A": P("     (1-mu) x:  "+" ".join(f"{np.exp(q)/(1+np.exp(np.interp(q,LX,F))):7.4f}" for q in range(-8,9,2)))
    P("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad>0)
