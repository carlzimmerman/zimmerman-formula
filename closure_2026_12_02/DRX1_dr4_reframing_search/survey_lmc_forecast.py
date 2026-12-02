#!/usr/bin/env python3
"""DRX1 survey forecast (information only, no data): LMC rotation curve, the law (isolated and with the Milky Way's
actual field at 50 kpc, crude 1D EFE) against an LCDM NFW halo from a c-M relation at M200 1.0 / 1.5 / 2.0e11.
Baryons: exponential stellar disc R_d 1.5 kpc (M* 1.5 / 2.7 / 3.5e9) + gas 5.9e8 (R_d 3 kpc). Look-up values PROVISIONAL."""
import numpy as np
from scipy.special import i0,i1,k0,k1
G=4.30091e-6 # kpc (km/s)^2/Msun
a0s={"can":9.3603e-11,"alt":1.1312e-10}; conv=3.0857e19/1e6  # m/s^2 -> (km/s)^2/kpc
def vdisc2(R,M,Rd):
    y=R/(2*Rd); return 4*np.pi*G*(M/(2*np.pi*Rd**2))*Rd*y*y*(i0(y)*k0(y)-i1(y)*k1(y))
R=np.array([1,2,3,4,5,6,7,8.])
for Ms in (1.5e9,2.7e9,3.5e9):
  vb2=vdisc2(R,Ms,1.5)+vdisc2(R,5.9e8,3.0)
  gN=vb2/R
  gMW=(190**2)/50.  # MW field at LMC, (km/s)^2/kpc
  for f,a in a0s.items():
    A=a*conv
    gl=0.5*(gN+np.sqrt(gN**2+4*gN*A))      # law, isolated
    # crude EFE (1D, QUMOND-like): g = nu(|gN+ge|/a0) gN with nu simple
    ge=gMW*A/A; x=np.sqrt(gN**2+ (gMW**2*0+0)) # placeholder
    xe=(gMW**2/(gMW+A)) # Newtonian external from actual field g^2/(a0+g)=gN
    gt=np.sqrt(gN**2+xe**2); nu=0.5+np.sqrt(0.25+A/gt)
    ge_=nu*gN
    print(f"M*{Ms:.1e} {f}: Vlaw iso "+" ".join(f"{v:5.1f}" for v in np.sqrt(gl*R))+" | law+EFE "+" ".join(f"{v:5.1f}" for v in np.sqrt(ge_*R)))
  print(f"   baryons "+" ".join(f"{v:5.1f}" for v in np.sqrt(vb2)))
  for M200 in (1.0e11,1.5e11,2.0e11):
    rho=200*277.5*0.674**2  # Msun/kpc^3 *1e0? rho_crit=277.5 h^2 Msun/kpc^3
    r200=(3*M200/(4*np.pi*rho))**(1/3); c=10**(1.025-0.097*np.log10(M200/(1e12/0.674)))
    rs=r200/c; m=lambda x: np.log(1+x)-x/(1+x)
    vh2=G*M200*m(R/rs)/m(c)/R
    print(f"   LCDM M200 {M200:.1e} c {c:.1f}: "+" ".join(f"{v:5.1f}" for v in np.sqrt(vh2+vb2)))
