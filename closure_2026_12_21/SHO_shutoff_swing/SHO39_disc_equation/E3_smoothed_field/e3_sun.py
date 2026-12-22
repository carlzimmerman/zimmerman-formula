"""lengths taken from the potential, at the Sun: isolated star, but the length sees the Galaxy's own baryonic potential (about GM/R = 4.3e-6 x 6e10 / 8 = (180 km/s)^2). python e3_sun.py"""
import e3_core as E, e3_more as M, numpy as np; S=E.S; A0=E.S.G*0+9.3603e-11/S.ACC; AU=4.8481e-9
h=S.Grid(1e-3*AU,1e7*AU,500,24); p=np.zeros((500,24)); p[0]=h.dc/h.dc.sum()/2; r=np.array([1,1.52,9.58,100,1e3,7e3,2e4])*AU; N=S.G/r**2
print("extra pull / a0 at 1, 1.52, 9.58, 100, 1000, 7000, 20000 AU; limits of the record at Mars, Saturn: 1.5e-5, 7.4e-5 a0")
for n,e in [("law, no smoothing",E.fixed(0)),("l = 7 kAU",E.fixed(7e3*AU)),("l = 0.3 kpc",E.fixed(.3)),("pot .3 matched, alone",M.local("pot",.3))]+[(f"pot .3 matched, outside {v} km/s",M.local(M.ext("pot",.3,v*v),.3)) for v in (1,10,180)]:
    with np.errstate(all="ignore"): print(f"{n:36s}"," ".join(f"{q:+.2e}" for q in (h.gplane(e(h,p,A0)-h.newton(p),r))/A0))
