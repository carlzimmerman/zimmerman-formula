import numpy as np,os
from multiprocessing import Pool
from scipy.spatial import cKDTree
from lib import *
from count import names
def hc(a):
    tt,x,y,z=a; d=np.load(B+'cache/'+str(names[tt])+'.npz'); k=d['pi']>=1000
    return cKDTree(np.c_[d['x'],d['y']][k]).query_ball_point(np.c_[x,y],rpix(z)*250,return_length=True)
def run(t,x,y,z,p):
    o=np.argsort(t,kind='stable'); gr=np.split(o,np.flatnonzero(np.diff(t[o]))+1); r=p.map(hc,[(int(t[h[0]]),x[h],y[h],z[h]) for h in gr],chunksize=1); C=np.empty(len(t),np.int32)
    for h,c in zip(gr,r): C[h]=c
    return C
if __name__=='__main__':
    from model import *
    from cam import make,fold,kTg,absb,e_g,A_g
    g,e=load(1)
    with Pool(4) as p: hg=run(g['t'],g['x'],g['y'],g['z'],p); he=run(e['t'],e['x'],e['y'],g['z'][e['i']],p)
    b=background(g,e); ok=b['n']>=20; pat=patches(g); n=len(ok); i=e['i']; v=~b['fe'][:,0]
    T=lambda a,m:np.bincount(i[m],a[m],n)
    al=np.ones(len(i),bool); Ha=T(he,al)/T(e['E'][:,0],al)*g['E'][:,0]; Hb=T(he,v)/T(e['E'][:,0],v)*g['E'][:,0]
    eH,AH,_=make(1.,2.3)
    for nm,qq,comp in(('CROWDED',(3,),.89),('LONELY',(0,1),0.)):
        s0=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],s0)*g['red']; k=np.where(w>0)[0]; W=w[k]; u=~b['fg'][k,0]
        for lab,X,H,m in(('(a) all',g['C'][k,0]-b['Ba'][k,0],hg[k]-Ha[k],np.ones(len(k),bool)),('(b) rest',g['C'][k,0]-b['Bb'][k,0],hg[k]-Hb[k],u)):
            for zl,zm in(('all z',np.ones(len(k),bool)),('z<.33',g['z'][k]<.33),('z>=.33',g['z'][k]>=.33)):
                q=np.where(m&zm)[0]; f=lambda s:np.array([(W*H)[q][s].sum()/W[q][s].sum(),(W*X)[q][s].sum()/W[q][s].sum(),(W*H)[q][s].sum()/(W*X)[q][s].sum()]); s=np.ones(len(q),bool)
                print(nm,lab,zl,'excess 1-2.3 keV %.4f, 0.6-2.3 keV %.4f, share above 1 keV %.3f'%tuple(f(s)),'+-',np.round(jk(f,pat[k][q]),4))
        zz=g['z'][k]; tw=W*g['tx'][k]*(1+zz)/dL(zz)**2; h=np.histogram(zz,np.append(ZG-.0125,.5125),weights=tw)[0]
        for Zm in(.3,.1):
            F=fold(ZG,Zm);FH=fold(ZG,Zm,eH,AH); print(nm,'expected share above 1 keV, one temperature, Z',Zm,[(kT,round(float((FH[(j:=np.argmin(abs(kTg-kT)))]*h).sum()/(F[j]*h).sum()),3)) for kT in(.2,.3,.4,.5,.7,1,1.5,2)])
            for cfg,f in(('R250 Z.3',7. if comp else 2.65),('R250 Z.1',9.8 if comp else 3.8),('R700 Z.3',4. if comp else 1.43),('even250 Z.1',12.9 if comp else 5.)):
                Rg,sh,Z=CFG[cfg]
                if Z!=Zm: continue
                r,V,rho,kT=structure(10**11.05,f,comp,9.3603e-11,Rg,sh); Wt=Wtab(r,Rg)[0]; em=(rho/(1.4*mp)*1e-6)**2*V; lk=np.log(kTg); lt=np.log(np.clip(kT,kTg[0],kTg[-1]))
                a=[sum(h[j]*(Wt[j]*em*np.interp(lt,lk,Q[:,j])).sum() for j in range(len(ZG))) for Q in(FH,F)]; print('   model',cfg,'f',f,'share above 1 keV %.3f'%(a[0]/a[1]))
    pe=absb(e_g)*e_g**-2.*np.diff(np.geomspace(.1,12,60001)); print('photon index 2: %.3f'%((pe*AH).sum()/(pe*A_g).sum()))
