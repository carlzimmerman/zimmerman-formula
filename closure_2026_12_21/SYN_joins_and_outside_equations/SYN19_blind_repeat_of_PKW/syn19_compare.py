"""SYN19, AFTER the numbers were committed: my disc program on PKW's own rough Milky Way disc (quick_look/t1.py), so that only the programs differ. -> syn19_compare.out
Theirs: extra pull toward the plane at R 8.2, z 1.1 kpc, canonical / alt: 15.8 / 18.1 (m = 3), 11.9 / 13.7 (m = 4). Disc 44.3 Msun/pc^2 at 8.2 kpc, length 2.6 kpc, height parameter 0.3 kpc, plus a round 1e10 Msun ball."""
import sys,numpy as np
sys.dont_write_bytecode=True; sys.argv=["x","-"]
from syn19_sun import pull,HERE
G=4.30091e-6; a0=[x*3.0857e19/1e6 for x in (9.3603e-11,1.1312e-10)]; Rd=2.6; S0=44.3e6*np.exp(8.2/Rd); rb=.6; O=open(HERE+"/syn19_compare.out","w")
def ball(r): return np.where(r<6,1e10*1.21*2*rb*r/(r+rb)**3/(4*np.pi*np.maximum(r,1e-4)**2),0.)
V=dict(gauss=lambda z,h:np.exp(-z*z/2/h/h)/np.sqrt(2*np.pi)/h,exponential=lambda z,h:np.exp(-abs(z)/h)/2/h,sech2=lambda z,h:1/np.cosh(np.minimum(abs(z)/h,300))**2/2/h)
for n in (sys.argv[2:] or V):
    o=pull(lambda R,z:S0*np.exp(-R/Rd)*V[n](z,.3)+ball(np.hypot(R,z)),8.2,1.1,a0,G); u=2*np.pi*G*1e6; x=[o[k]/u for k in ((3,0),(3,1),(4,0),(4,1))]
    s=f"{n:12s} m = 3: {x[0]:.2f} / {x[1]:.2f}   m = 4: {x[2]:.2f} / {x[3]:.2f}   (theirs 15.8 / 18.1, 11.9 / 13.7); Newton {o['N']/u:.2f}"; print(s,flush=True); print(s,file=O,flush=True)
