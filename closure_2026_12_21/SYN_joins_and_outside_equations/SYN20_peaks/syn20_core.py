"""SYN20, after the frozen rows: where the extra part of a small galaxy's curve gets as steep as ln V / ln R = 0.3, with and without the size cut L. python3 -B syn20_core.py > syn20_core.out"""
import numpy as np
from syn20_lib import round_peak
G=4.30091e-6; A=dict(canonical=9.3603e-11*3.0857e19/1e6,alt=1.1312e-10*3.0857e19/1e6); s=np.exp(np.arange(np.log(1e-6),np.log(1e7),.04)); r=np.geomspace(.01,20,400)
for f,L in (("canonical",.1005),("canonical",.09),("alt",.1071),("alt",.09)):
    for M,b in ((1e8,0.),(4e8,0.),(4e8,.5),(4e8,1.)):
        rho=M*(2*np.pi*(s+b*b))**-1.5; c=s/(s+b*b); x=round_peak(r,s,rho,c,G,A[f],1,L); v=np.gradient(np.log(np.sqrt(r*x)),np.log(r)); k=np.interp(-.3,-v,r); print(f,"L %.0f pc"%(L*1e3),"M %.0e, Gaussian size %.1f kpc"%(M,b),"extra part alone: slope 0.3 at %.0f pc = %.2f L; without a cut %.0f pc"%(k*1e3,k/L,(lambda x0:np.interp(-.3,-np.gradient(np.log(np.sqrt(r*x0)),np.log(r)),r))(round_peak(r,s,rho,c,G,A[f],1,0.))*1e3))
