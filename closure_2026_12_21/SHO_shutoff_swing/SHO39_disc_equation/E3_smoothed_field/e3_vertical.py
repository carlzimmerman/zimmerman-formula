"""vertical pull of a disc like the Milky Way's (6e10 Msun, Rd 2.5 kpc, hz 0.3 kpc) at R = 8 kpc, as surface density K_z/(2 pi G) in Msun/pc^2. python e3_vertical.py"""
import e3_core as E, e3_more as M, numpy as np, s39_ideal as I; from scipy.interpolate import RectBivariateSpline as RB; S=E.S; A0=I.A0
g=S.Grid(.025,1000,300,128); h=.3; m=g.mass(lambda R,z:6e10/(4*np.pi*6.25*h)*np.exp(-R/2.5-z/h))
def kz(P,z): f=RB(g.xc,g.tc,P); e=.02; q=lambda z:f(.5*np.log(64+z*z),np.arctan2(8,z))[0,0]; return (q(z+e)-q(z-e))/2/e/(2*np.pi*S.G)/1e6
print("z (kpc)                0.5    1.1    2.0"); P0=g.newton(m)
with np.errstate(all="ignore"):
    for n,e in [("Newton",lambda *a:P0),("quasi-linear",E.fixed(0)),("l = 0.1 kpc",E.fixed(.1)),("l = 0.3 kpc",E.fixed(.3)),("l = 1 kpc",E.fixed(1.)),("l = 3 kpc",E.fixed(3.)),("sharp 1.5, l = 1 kpc",E.fixed(1.,a=1.5)),("pot c = .2",E.local("pot",.2))]: P=e(g,m,A0); print(f"{n:22s}"+" ".join(f"{kz(P,z):6.1f}" for z in (.5,1.1,2.)))
