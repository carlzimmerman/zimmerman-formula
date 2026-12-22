import numpy as np
from lib import *
from model import *
from fit import setup
from cam import fold,kTg
o=setup(1); geo=(1+ZG)/(4*np.pi*(dL(ZG)*3.0856776e24)**2)
for nm in('Q4=CROWDED','LONELY Q1+2'):
    d=o[nm]; u=~d['fl']; w=d['w']
    for cfg in CFG:
        Rg,sh,Z=CFG[cfg]; M=1e11; r,V,rho,kT=structure(M,1.,0.,9.36e-11,Rg,sh); nH=rho/(NHX*mp)*1e-6; em=1.2*nH**2*V*1e6; We=Wtab(r,Rg)[0]@em; F=fold(ZG,Z); out=[]
        for t in(.3,.7,1.,1.3):
            c=np.exp(np.interp(np.log(t),np.log(kTg),np.arange(len(kTg)))*0)*np.array([np.interp(np.log(t),np.log(kTg),F[:,j]) for j in range(len(ZG))])*We*geo
            p=np.interp(d['z'],ZG,np.log(c)); P=np.exp(p)*(10**d['m']/M)**2*d['t']*w
            xa=(w*d['Xa']).sum(); xb=(w*d['Xb']*u).sum(); out.append('%.1f keV: (a) %.2f (b rest) %.2f'%(t,np.sqrt(max(xa,0)/P.sum()),np.sqrt(max(xb,0)/P[u].sum())))
        print(nm,cfg,'f if the gas is at one temperature:',' | '.join(out))
