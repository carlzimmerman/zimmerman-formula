# distance errors listed by ALFALFA, averaged the same way as the star-mass errors
from model import *
import model
of=Run.f
def f(s,key,da=0,db=0,dg=0,dD=0,dm=0,dc=0,vec=None):
    m,ft=key; a0=FOOT[ft]*s.o.get('fa0',1.0) if ft else 0
    if not hasattr(s,'wd'):
        sg=np.clip(s.x.e_Dist.values/s.x.Dist.values/np.log(10),0,0.2); s.tn=np.linspace(-2.5,2.5,9); g=np.arange(6,13,.02); h=np.histogram(s.lmb,np.append(g,13.)-.01)[0].astype(float); kk=np.exp(-.5*(np.arange(-30,31)*.02/.1)**2); de=np.convolve(h,kk/kk.sum(),'same')
        s.sg=sg; s.wd=np.exp(-.5*s.tn**2)[None,:]*np.interp(s.lmb[:,None]+2*sg[:,None]*s.tn[None,:],g,np.maximum(de,1e-3)); s.wd/=s.wd.sum(1,keepdims=True)
    out=0
    for j,t in enumerate(s.tn):
        d=dD+t*s.sg; L=s.lms[:,None]+s.dl[None,:]; L=L+da+db*(L-10)+2*d[:,None]; v=logV(m,L,(s.lmhi+dg+2*d)[:,None],(s.r*10**(.506*2*d))[:,None],a0,s.T,dm,dc,concall=s.o.get('concall')); out=out+s.wd[:,j]*(v*s.w).sum(1)
    return out
Run.f=f; res={}
for rd in('logmean','meanlog'):
    r=Run(rd); q=r.go(nmock=40,nbig=160); print('distance errors averaged',rd); show(q,'big'); res[rd]=q
    if rd=='logmean': table(q)
json.dump(res,open('dist.json','w'))
