# own check: exponential disc (4.6e10, 2.6 kpc) + point bulge 1e10. law speed from the disc's true in-plane Newton field,
# RM-v = disc Newton + sphere with M_c(<r) = r v_law^2/G - M_b(<r)
import numpy as np
from scipy.special import i0,i1,k0,k1
G=4.30091e-6; a0=9.3603e-11*3.0857e19/1e6   # (km/s)^2/kpc
Md,Rd,Mb=4.6e10,2.6,1e10
for R in (5,8.122,12,20,27,40):
    y=R/2/Rd
    v2d=2*G*Md/Rd*y*y*(i0(y)*k0(y)-i1(y)*k1(y)); v2N=v2d+G*Mb/R
    gN=v2N/R; g=gN/2+np.sqrt(gN*gN/4+gN*a0); vlaw=np.sqrt(g*R)
    Menc=Mb+Md*(1-(1+R/Rd)*np.exp(-R/Rd))
    vrm=np.sqrt(v2N+vlaw**2-G*Menc/R)
    print(f'R {R:6.2f}  law {vlaw:6.1f}  RM-v {vrm:6.1f} km/s  ratio {vrm/vlaw:.4f}   (if M_b were the disc Newton mass: 1)')
