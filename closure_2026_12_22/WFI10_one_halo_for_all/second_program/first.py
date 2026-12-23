"""WFI11 blind, main reading: (A) light, (B) halo shifts, (C) companions, one halo for both?"""
from obs import *
import model as MD, sys, pickle, time
from scipy.optimize import brentq,minimize
from scipy.stats import chi2
t0=time.time(); P=lambda *a:print(*a,flush=True); np.set_printoptions(linewidth=200,suppress=True)
KG=np.round(np.arange(-2.5,4.01,.25),2); FG=(1.,.75,.5,.25,0.)
SL,SC,CL,CS=.05,.04,.05,.05                                      # added errors: light per class, light common, counts per cell, counts common
def curve(o,M,w,K=KG):
    r=[MD.calc(o,k,M,w) for k in K]; return dict(k=K,S=np.array([x['S'] for x in r]),lMh=np.array([x['lMh'] for x in r]),net=np.array([x['net'] for x in r]),N=np.array([x['N'] for x in r]),share=o['share'],sg=o['sg'])
def solve(D,v,C,r=slice(0,7)):
    """k at which the simulated signal fits with amplitude 1; amplitude at each k"""
    a=np.array([fit(D,s,v,r) for s in C['S']]); g=np.interp(1,a,C['k']) if a[0]<=1<=a[-1] else (np.nan); return g
def shift(C,k): return np.interp(k,C['k'],C['lMh'])-np.interp(0,C['k'],C['lMh'])
def light(OK='main',iso='lone',W=None,rings=slice(0,7),simkw={},cls=CLS,verbose=True,orf=1.,Ls=None,colours=True):
    L,R=Ls; out=[]
    for c in range(3):
        k=(cl==c)&LZ_[iso]; a=Light(L,R,k,W); o=MD.hosts(LZ[c],CLS[c],orf=orf,**simkw); M=LZ_['m'][k]; w=a.lw(L); C=curve(o,M,w); S0=C['S'][KG==0][0]; am,er,J,Bt=a.amp(S0,rings); ks=solve(a.D,a.v,C,rings)
        ksJ=np.array([solve(d,a.v,C,rings) for d in a.JD]); sh=shift(C,ks); eJ=np.sqrt((NPAT-1)*np.nanmean((shift(C,ksJ)-np.nanmean(shift(C,ksJ)))**2)); up=np.array([solve(a.D/(am)*(am+s*np.hypot(er,np.hypot(SL,SC))),a.v,C,rings) for s in (-1,1)])
        r=dict(a=float(am),e=float(er),C=C,k=float(ks),shift=float(sh),eshift=float(eJ),shift_lo=float(shift(C,up[0])),shift_hi=float(shift(C,up[1])),D=a.D,eD=np.maximum(a.eJ,a.eB),S=S0,v=a.v,n=int(k.sum()),chi=float((((a.D-am*S0)**2/a.v)[rings]).sum()),share=o['share'])
        if colours:
            col=[]
            for q in (True,False): kk=k&(LZ_['red']==q); b=Light(L,R,kk,W); s=MD.calc(o,0,LZ_['m'][kk],b.lw(L))['S']; x=b.amp(s,rings); col.append((float(x[0]),float(x[1]),x[2]))
            r['red'],r['blue']=col[0][:2],col[1][:2]; r['RJ']=(col[0][2],col[1][2])
        out.append(r)
    return out
def ratio(out):
    """one blue over red for the three classes"""
    ar=np.array([o['red'] for o in out]); ab=np.array([o['blue'] for o in out])
    def best(ar_,ab_): f=lambda R:np.sum((ab_-R*ar_)**2/(ab[:,1]**2+R*R*ar[:,1]**2)); g=np.linspace(-.5,2.5,3001); return g[np.argmin([f(x) for x in g])]
    R=best(ar[:,0],ab[:,0]); J=np.array([best(np.array([o['RJ'][0][p] for o in out]),np.array([o['RJ'][1][p] for o in out])) for p in range(NPAT)]); f=lambda R:np.sum((ab[:,0]-R*ar[:,0])**2/(ab[:,1]**2+R*R*ar[:,1]**2)); return R,np.sqrt((NPAT-1)*((J-J.mean())**2).mean()),f(R)
NREG=50; HP=np.load('sky_hosts.npz'); SK={k:HP[k] for k in HP.files}; _pr=None
_o=np.lexsort((SK['de'],np.floor(SK['ra']/8))); REG=np.empty(len(_o),int); REG[_o]=np.arange(len(_o))*NREG//len(_o)
def skycount(c,s,iso='lone',hw=True,weight=True):
    global _pr
    if _pr is None: q=np.load('sky_pairs.npz'); _pr={k:q[k] for k in q.files}
    (a,b),(z1,z2,mc)=CLS[c],SH[s]; k=SK[iso]&SK['ok']&(SK['m']>=a)&(SK['m']<b)&(SK['z']>z1)&(SK['z']<z2); w=np.where(k,1/SK['ph'] if hw else 1.,0.); t=k[_pr['I']]&(_pr['mj']>mc)
    I=_pr['I'][t]; rb=np.digitize(_pr['R'][t],CR)-1; g=(rb>=0)&(rb<7); I,rb=I[g],rb[g]; pw=(_pr['w'][t][g] if weight else 1.)*w[I]; NN=np.bincount(REG[I]*7+rb,pw,NREG*7).reshape(NREG,7); W=np.bincount(REG,w,NREG); bg=CA[MD.N0:5].sum()/CA[6]; net=lambda x,y:x[MD.N0:5].sum()/y-bg*x[6]/y
    T=NN.sum(0); v=net(T,W.sum()); J=np.array([net(T-NN[p],W.sum()-W[p]) for p in range(NREG)]); return dict(net=v,e=np.sqrt((NREG-1)*((J-J.mean())**2).mean()),n=int(k.sum()),N=T/W.sum(),M=SK['m'][k],w=w[k],z=np.average(SK['z'][k],weights=w[k]),J=J)
def simcount(c,s,sky,orf=1.,**kw):
    z1,z2,mc=SH[s]; o=MD.hosts((z1,z2),CLS[c],orf=orf,mc=mc,**kw); C=curve(o,sky['M'],sky['w']); v=C['net'][KG==0][0]
    J=np.array([MD.calc(o,0,sky['M'],sky['w'],sel=o['cell']!=p)['net'] for p in range(27)]); C['e']=np.sqrt(26*((J-J.mean())**2).mean()); return C
def chisq(D,lt,sk,sm,own=False,parts=False):
    """D: three shifts of mean log halo mass; lt[c], sm[c][s] at one share of orphans"""
    r=[];v=[]
    for c in range(3): C=lt[c]['C']; k=np.interp(D[c],-(C['lMh']-C['lMh'][KG==0])[::-1] if 0 else (C['lMh']-C['lMh'][KG==0])[::-1],KG[::-1]); S=np.array([np.interp(k,KG,C['S'][:,j]) for j in range(11)]); A=fit(S,lt[c]['S'],lt[c]['v']); r.append(lt[c]['a']-A); v.append(lt[c]['e']**2)
    for c in range(3):
        for s in range(3): C=sm[c][s]; k=np.interp(D[c],(C['lMh']-C['lMh'][KG==0])[::-1],KG[::-1]); r.append(np.log(sk[c][s]['net']/np.interp(k,KG,C['net']))); v.append((sk[c][s]['e']/sk[c][s]['net'])**2+(C['e']/C['net'][KG==0][0])**2)
    r=np.array(r); V=np.diag(v)
    if not own: V[:3,:3]+=np.eye(3)*SL**2+SC**2; V[3:,3:]+=np.eye(9)*CL**2+CS**2
    x=r@np.linalg.solve(V,r); return (x,r,np.sqrt(np.diag(V))) if parts else x
def best(lt,sk,sm,own=False):
    b=None
    for st in (np.array([o['shift'] for o in lt]),np.zeros(3)):
        q=minimize(chisq,np.nan_to_num(st),args=(lt,sk,sm,own),method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-4,maxiter=2000)); b=q if b is None or q.fun<b.fun else b
    return b
if __name__=='__main__':
    L=sums(np.load('O_lens.npy')); R=sums(np.load('O_rand.npy')); LT={f:light(Ls=(L,R),orf=f,colours=(f==1.)) for f in FG}; lt=LT[1.]
    P('(A) light, 60 to 300 kpc');
    for c in range(3): o=lt[c]; P(CLS[c],'n',o['n'],'a',round(o['a'],3),'+-',round(o['e'],3),'shape chi2 (6)',round(o['chi'],1),'red',np.round(o['red'],3),'blue',np.round(o['blue'],3)); P('   sky ',o['D'].round(2)); P('   err ',o['eD'].round(2)); P('   sim ',o['S'].round(2))
    a=np.array([o['a'] for o in lt]); e=np.array([o['e'] for o in lt]); P('plain mean a',a.mean().round(3),'+-',(np.sqrt((e**2).sum())/3).round(3),'| blue over red',np.round(ratio(lt),3))
    P('(B) shift of mean log halo mass that gives the light (all orphans)');
    for f in (1.,0.): P(' share of orphans kept',f,[(round(o['a'],3),'k',round(o['k'],2),'shift',round(o['shift'],3),'+-',round(o['eshift'],3),'with 0.05+0.04 for the simulation',round(o['shift_lo'],3),round(o['shift_hi'],3)) for o in LT[f]])
    P('mean log halo mass of the simulated hosts',[round(float(o['C']['lMh'][KG==0][0]),3) for o in lt],time.time()-t0)
    sk=[[skycount(c,s) for s in range(3)] for c in range(3)]; SM={f:[[simcount(c,s,sk[c][s],orf=f) for s in range(3)] for c in range(3)] for f in FG}; NR_=[[simcount(c,s,sk[c][s],orf=0.,rematch=False) for s in range(3)] for c in range(3)]
    P('(C) net companions per lone host, 30 to 500 kpc; columns: sky, error, sim as it is, ratio as it is | light halo all orphans | as it is, none | light halo, none | light halo, none, not matched again')
    tab=[]
    for c in range(3):
        for s in range(3):
            q=sk[c][s]; row=[q['net']]
            for f,lf in ((1.,None),(1.,1.),(0.,None),(0.,0.)):
                C=SM[f][c][s]; k=0 if lf is None else np.interp(LT[lf][c]['shift'],(C['lMh']-C['lMh'][KG==0])[::-1],KG[::-1]); row.append(q['net']/np.interp(k,KG,C['net']))
            C=NR_[c][s]; k=np.interp(lt[c]['shift'],(C['lMh']-C['lMh'][KG==0])[::-1],KG[::-1]); row.append(q['net']/np.interp(k,KG,C['net'])); tab.append(row)
            P(CLS[c],SH[s],'n',q['n'],'z',round(q['z'],3),'sky',round(q['net'],3),'+-',round(q['e'],3),'sim',round(float(SM[1.][c][s]['net'][KG==0][0]),3),'+-',round(float(SM[1.][c][s]['e']),3),'ratios',np.round(row[1:],3),'by ring',(q['N'][:5]-CA[:5]/CA[6]*q['N'][6]).round(3),'sim',(SM[1.][c][s]['N'][KG==0][0][:5]-CA[:5]/CA[6]*SM[1.][c][s]['N'][KG==0][0][6]).round(3),'bg',q['N'][6].round(3),SM[1.][c][s]['N'][KG==0][0][6].round(3))
    tab=np.array(tab); P('mean of the nine ratios',tab[:,1:].mean(0).round(3)); P('mean by class',[tab[3*c:3*c+3,1:].mean(0).round(3) for c in range(3)])
    P('chi-square, 12 data')
    for f in FG:
        b=best(LT[f],sk,SM[f]); bo=best(LT[f],sk,SM[f],True); z=chisq(np.array([o['shift'] for o in LT[f]]),LT[f],sk,SM[f]); z0=chisq(np.zeros(3),LT[f],sk,SM[f]); x,r,v=chisq(b.x,LT[f],sk,SM[f],parts=True)
        P(' orphans',f,'as it is',round(z0,1),'light halo',round(z,1),'best',round(b.fun,1),'p(9)',chi2.sf(b.fun,9).round(4),'p(8)',chi2.sf(b.fun,8).round(4),'shifts',b.x.round(3),'pulls',(r/v).round(1),'| own errors only: best',round(bo.fun,1),'shifts',bo.x.round(3))
    pickle.dump(dict(LT=LT,sk=sk,SM=SM,NR=NR_),open('first.pkl','wb')); P(time.time()-t0)
