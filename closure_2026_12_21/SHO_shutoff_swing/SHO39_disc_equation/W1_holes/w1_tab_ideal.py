"""W1: the ring mechanisms on an ideal exponential disc (Rd 3 kpc, GM/(Rd^2 a0) = 0.3, stars only). python3 w1_tab_ideal.py"""
import numpy as np, w1_tab as T
C=T.C; G=T.G; R=np.linspace(.3,30,100); Rd=3.; a=np.exp(C.L0)*C.KPC; M=.3*a*9/G
from scipy.special import iv,kv
u=R/2/Rd; v2=2*G*M/Rd*u*u*(iv(0,u)*kv(0,u)-iv(1,u)*kv(1,u)); S=M/(2*np.pi*Rd**2)*np.exp(-R/Rd)/1e6
x=dict(R=R,Rd=Rd,g=0*R,b=0*R,d=v2,gas=0*R,star=S/np.exp(C.UN[2]),V=np.sqrt(v2)); j=int(np.argmin(abs(C.AN-C.L0)))
q=[.5,1,1.5,2,3,4,5,8]; print(" "*10+" ".join(f"{z:6.2f}" for z in q)+"   Rd; ln V - ln V_round, a0 node %.2fe-10"%(np.exp(C.AN[j])*1e10))
for k,(f,_,_) in T.Q.items():
    if not k.startswith("gas"): t=f(x)[2,j]/2; print(f"{k:10s}"+" ".join(f"{z:+.3f}" for z in np.interp(q,R/Rd,t)))
