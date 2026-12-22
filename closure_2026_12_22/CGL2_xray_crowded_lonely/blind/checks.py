import numpy as np,sys
from lib import *
from model import *
from fit import fits,setup,fmt,zero,Lconv
from cam import fold,kTg
which=sys.argv[1]; A1=9.3603e-11
if which=='plant':
    # pseudo-galaxies = empties of set 2, zero level = empties of set 1; photons planted one by one with own positions
    g,e1=load(1); g2,e2=load(2); b=background(g,e1); ok=b['n']>=20; rg=np.random.default_rng(77); pat=patches(g)
    for nm,qq,comp in(('CROWDED',(3,),.89),('LONELY',(0,1),0.)):
        sel=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],sel)*g['red']; use=np.where(w[e2['i']]>0)[0]; i=e2['i'][use]
        aa=np.pi*(250*rpix(g['z'][i])*PIX/60)**2; t=e2['E'][use,0]/aa; med=b['med'][i]*e2['E'][use,0]
        Ba=b['Ba'][i,0]/g['E'][i,0]*e2['E'][use,0]; Bb=b['Bb'][i,0]/g['E'][i,0]*e2['E'][use,0]
        for cfg,ft in (('R250 Z.3',None),('R250 Z.3',2.),('R250 Z.3',6.),('R700 Z.3',2.),('R700 Z.3',6.),('even250 Z.1',6.)):
            Rg,sh,Zm=CFG[cfg]; add=np.zeros(len(i))
            if ft:
                nM,nz=8,24; mc=np.linspace(10.9,11.3,nM+1); zc=np.linspace(.1,.5,nz+1); im=np.clip(np.searchsorted(mc,g['m'][i])-1,0,nM-1); iz=np.clip(np.searchsorted(zc,g['z'][i])-1,0,nz-1)
                zm=.5*(zc[1:]+zc[:-1]); mm=.5*(mc[1:]+mc[:-1]); F=fold(zm,Zm); lk=np.log(kTg)
                cum=[];tot=np.empty((nM,nz))
                for a in range(nM):
                    r,V,rho,kT=structure(10**mm[a],ft,comp,A1,Rg,sh,800); nH=rho/(NHX*mp)*1e-6; em=1.2*nH**2*V*1e6
                    for c in range(nz):
                        cts=em*np.interp(np.log(np.clip(kT,kTg[0],kTg[-1])),lk,F[:,c]); tot[a,c]=cts.sum()*(1+zm[c])/(4*np.pi*(dL(zm[c])*3.0856776e24)**2); cum.append(np.cumsum(cts)/cts.sum())
                # correct to exact z by distance and mass by local slope via the table ratio (table used only as ratio)
                T=get(cfg,comp,A1)[0][3]; kf=np.argmin(abs(FG-ft)); ex=rates(T,g['m'][i],g['z'][i])[:,kf]/rates(T,mm[im],zm[iz])[:,kf]
                N=rg.poisson(tot[im,iz]*ex*t); own=np.repeat(np.arange(len(i)),N); cell=(im*nz+iz)[own]; U=rg.random(len(own)); rad=np.empty(len(own))
                for c in np.unique(cell): q=cell==c; rad[q]=np.interp(U[q],np.concatenate([[0],cum[c]]),np.concatenate([[0],r]))
                cs=rg.uniform(-1,1,len(own)); pr=rad*np.sqrt(1-cs*cs); ph=rg.uniform(0,2*np.pi,len(own))
                sc=8.66/206264.806*dA(g['z'][i])*1e3; v=rg.random(len(own)); off=sc[own]*np.sqrt(1/(1-v)**2-1); p2=rg.uniform(0,2*np.pi,len(own))
                add=np.bincount(own[np.hypot(pr*np.cos(ph)+off*np.cos(p2),pr*np.sin(ph)+off*np.sin(p2))<250],minlength=len(i))
            C=e2['C'][use,0]+add; fl=poisson.sf(C-1,med)<1e-6
            d=dict(w=w[i],m=g['m'][i],z=g['z'][i],t=t,Xa=C-Ba,Xb=C-Bb,E=e2['E'][use,0],fl=fl,p=pat[i],C=C); r=fits(d,get(cfg,comp,A1)[0])
            print('plant',nm,cfg,'f true',ft,'places',len(i),'mean planted in 250 kpc %.4f'%np.average(add,weights=w[i]),'(a) excess %.4f+-%.4f f %s | (b) rest %.4f+-%.4f f %s phi %.4f comb %s jk+-%.2f'%(r['ma'],r['sa'],fmt(r['a']),r['mr'],r['sr'],fmt(r['r']),r['phi'],fmt(r['c']),r['sc']),flush=True)
if which=='halves':
    zm=np.load(B+'cnt_gal.npz')['z']; 
    for lab,f in (('z<.33',lambda g:g['z']<.33),('z>=.33',lambda g:g['z']>=.33),('z<.25',lambda g:g['z']<.25),('south dec<-15',lambda g:g['dec']<-15),('north',lambda g:g['dec']>-15)):
        o=setup(1,mask=f)
        for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
            for cfg in('R250 Z.3','R700 Z.3'):
                d=o[nm]; r=fits(d,get(cfg,comp,A1)[0]); print(lab,nm,cfg,'n',len(d['w']),'(a) %.4f+-%.4f f %s | (b) rest %.4f+-%.4f f %s phi %.4f comb %s jk+-%.2f'%(r['ma'],r['sa'],fmt(r['a']),r['mr'],r['sr'],fmt(r['r']),r['phi'],fmt(r['c']),r['sc']),flush=True)
