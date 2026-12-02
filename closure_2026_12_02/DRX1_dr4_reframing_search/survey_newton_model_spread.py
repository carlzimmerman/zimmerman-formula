#!/usr/bin/env python3
"""DRX1 survey red team of rank 1 (information only, no data): how much does NEWTON's outer/inner projected dispersion
ratio move with the cluster model? Isotropic or Osipkov-Merritt Jeans, total plane-of-sky PM dispersion, inner annulus
0.5-1 R_e, outer R_out = min(4 R_e, 0.3 r_t). Models: Plummer (P4), EFF gamma 3 / 5, mass more extended than light
(scale x1.6, Baumgardt's rh_m / rh_l is 1.4-1.7), OM anisotropy r_a = 2 and 1.5 R_e, EFF 3 with a crude tidal taper."""
import numpy as np
def model(gam, Re, ra=None, am_stretch=1.0, rt=None):
    a=Re/np.sqrt(2**(2/(gam-2))-1)
    r=np.geomspace(1e-3,1e3,8000)*1.0
    nu=(1+(r/a)**2)**(-(gam+1)/2)
    if rt: nu=nu*np.clip(1-(r/rt)**2,0,1)**1.5  # crude taper
    rhom=(1+(r/(a*am_stretch))**2)**(-(gam+1)/2)
    if rt: rhom=rhom*np.clip(1-(r/rt)**2,0,1)**1.5
    M=np.concatenate([[0],np.cumsum(0.5*(rhom[1:]*r[1:]**2+rhom[:-1]*r[:-1]**2)*np.diff(r))])*4*np.pi
    g=M/r**2
    w=1.0 if ra is None else (r**2+ra**2)
    f=nu*g*w; P=np.concatenate([np.cumsum((0.5*(f[1:]+f[:-1])*np.diff(r))[::-1])[::-1],[0]])
    nsr=P/w; beta=0 if ra is None else r**2/(r**2+ra**2)
    def proj(R):
        m=r>R; rr=r[m]; k=rr/np.sqrt(rr**2-R**2+1e-30)
        S=np.trapz(nu[m]*k,rr)
        b=beta[m] if ra else 0
        aR=np.trapz((1-b+b*R**2/rr**2)*nsr[m]*k,rr); aT=np.trapz((1-b)*nsr[m]*k,rr)
        return np.sqrt(0.5*(aR+aT)/S)
    return proj
for Re,rt,lab in ((4.03,124.6,"47Tuc"),(7.56,208.6,"wCen"),(5.17,82.3,"N3201"),(2.5,53.9,"M4")):
    Rin=[0.5*Re,Re]; Rout=min(4*Re,0.3*rt); Rm=0.5*(2*Re+Rout)
    res={}
    for name,kw in (("P4",dict(gam=4)),("E3",dict(gam=3)),("E5",dict(gam=5)),("P4stretch1.6",dict(gam=4,am_stretch=1.6)),("P4_OM2",dict(gam=4,ra=2*Re)),("E3_taper",dict(gam=3,rt=rt)),("P4_OM1.5",dict(gam=4,ra=1.5*Re))):
        p=model(Re=Re,**kw); s=[p(R) for R in Rin+[Rout]]; res[name]=s[2]/np.mean(s[:2])
    print(lab," ".join(f"{k}:{v:.3f}" for k,v in res.items()))
