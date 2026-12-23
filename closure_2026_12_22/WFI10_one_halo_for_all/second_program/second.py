"""after the first output: chi-square in plain differences instead of logarithms (the logarithm of a negative simulated count failed); same numbers otherwise. Adds: halo shift that the counts alone want."""
from first import *
import first as F1
kof=lambda C,D: np.interp(D,(C['lMh']-C['lMh'][KG==0])[::-1],KG[::-1])
def resid(D,lt,sk,sm):
    r=[];v=[];g=[]
    for c in range(3):
        C=lt[c]['C']; k=kof(C,D[c]); S=np.array([np.interp(k,KG,C['S'][:,j]) for j in range(11)]); r.append(lt[c]['a']-fit(S,lt[c]['S'],lt[c]['v'],lt[c].get('rings',slice(0,7)))); v.append(lt[c]['e']**2); g.append(1)
    for c in range(3):
        for s in range(3): C=sm[c][s]; q=sk[c][s]; r.append(q['net']-np.interp(kof(C,D[c]),KG,C['net'])); v.append(q['e']**2+C['e']**2); g.append(q['net'])
    return np.array(r),np.array(v),np.array(g)
def chi(D,lt,sk,sm,add=1.,idx=None,parts=False,cn=None):
    r,v,g=resid(D,lt,sk,sm); V=np.diag(v); V[:3,:3]+=add**2*(np.eye(3)*SL**2+SC**2); u=g[3:]; V[3:,3:]+=add**2*(np.diag(u*u)*(CL if cn is None else cn)**2+np.outer(u,u)*(CS if cn is None else cn)**2)
    if idx is not None: r,V=r[idx],V[np.ix_(idx,idx)]
    x=float(r@np.linalg.solve(V,r)); return (x,r/np.sqrt(np.diag(V))) if parts else x
def bestl(lt,sk,sm,**kw):
    b=None
    for st in ([o['shift'] if np.isfinite(o['shift']) else -.4 for o in lt],[-.05]*3,[-.2]*3):
        q=minimize(chi,st,args=(lt,sk,sm)+((kw.get('add',1.),kw.get('idx'),False,kw.get('cn'))),method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-3,maxiter=1500)); b=q if b is None or q.fun<b.fun else b
    return b
def counts_shift(c,sk,sm,add=1.):
    """shift of mean log halo mass that the three counts of a class want, with the light left out"""
    g=np.linspace(-.7,.4,221); idx=np.arange(3+3*c,6+3*c)
    x=np.array([(lambda r,v,u:(lambda rr,V:float(rr@np.linalg.solve(V,rr)))(r[idx],np.diag(v[idx]+add**2*u[idx]**2*CL**2)+add**2*CS**2*np.outer(u[idx],u[idx])))(*resid([d if j==c else 0 for j in range(3)],LTg,sk,sm)) for d in g]); i=x.argmin(); ok=g[x<x[i]+1]; return g[i],ok[0],ok[-1],x[i]
if __name__=='__main__':
    Z=pickle.load(open('first.pkl','rb')); LT,sk,SM,NRm=Z['LT'],Z['sk'],Z['SM'],Z['NR']; LTg=LT[1.]
    P('sim net companions with the light halo (all orphans / none / none, not matched again), sky, and at the light shift -1 and +1 own error')
    for c in range(3):
        for s in range(3):
            q=sk[c][s]; f=lambda C,D: round(float(np.interp(kof(C,D),KG,C['net'])),3); o,o0=LT[1.][c],LT[0.][c]; P(CLS[c],SH[s],'sky',round(q['net'],3),'+-',round(q['e'],3),'as it is',f(SM[1.][c][s],0),'as it is, none',f(SM[0.][c][s],0),'| light, all',f(SM[1.][c][s],o['shift']),(f(SM[1.][c][s],o['shift']-o['eshift']),f(SM[1.][c][s],o['shift']+o['eshift'])),'light, none',f(SM[0.][c][s],o0['shift']),(f(SM[0.][c][s],o0['shift']-o0['eshift']),f(SM[0.][c][s],o0['shift']+o0['eshift'])),'not matched again',f(NRm[c][s],o['shift']))
    tot=lambda D,f:[sum(np.interp(kof(SM[f][c][s],D[c]),KG,SM[f][c][s]['net'])*sk[c][s]['n'] for s in range(3)) for c in range(3)]; S_=[sum(sk[c][s]['net']*sk[c][s]['n'] for s in range(3)) for c in range(3)]
    for nm,D,f in (('as it is',[0]*3,1.),('light, all orphans',[o['shift'] for o in LT[1.]],1.),('as it is, none',[0]*3,0.),('light, none',[o['shift'] for o in LT[0.]],0.)): t=tot(D,f); P('all shells together, sky over simulation:',nm,'by class',np.round(np.array(S_)/np.array(t),2),'all',round(sum(S_)/sum(t),2))
    P('shift the counts alone want (best, 1-sigma range, chi2 for 2)'); 
    for f in FG: LTg=LT[f]; P('  orphans',f,[tuple(np.round(counts_shift(c,sk,SM[f]),3)) for c in range(3)],' light wants',[(round(o['shift'],3),round(o['eshift'],3)) for o in LT[f]])
    for add,lab in ((1.,'with added simulation errors'),(0.,'own errors only')):
        P('chi-square, 12 data,',lab)
        for f in FG:
            z0=chi([0]*3,LT[f],sk,SM[f],add); zl=chi([o['shift'] for o in LT[f]],LT[f],sk,SM[f],add); b=bestl(LT[f],sk,SM[f],add=add); x,p=chi(b.x,LT[f],sk,SM[f],add,parts=True); P('  orphans',f,'as it is',round(z0,1),'light halo',round(zl,1),'best',round(x,1),'p for 9',f'{chi2.sf(x,9):.1e}','p for 8',f'{chi2.sf(x,8):.1e}','shifts',b.x.round(3),'pulls light',p[:3].round(1),'counts',p[3:].round(1))
            if add: P('       class by class (4 data, 1 shift):',[(lambda q:(round(float(q[0]),3),round(float(q[1]),1)))(min(((d,chi([d if j==c else 0 for j in range(3)],LT[f],sk,SM[f],1.,np.array([c,3+3*c,4+3*c,5+3*c]))) for d in np.linspace(-.7,.3,201)),key=lambda t:t[1])) for c in range(3)])
    for cn in (.1,.15,.2,.3): P('counts given',cn,'per cell and',cn,'common:',[(f,round(bestl(LT[f],sk,SM[f],cn=cn).fun,1)) for f in FG])
