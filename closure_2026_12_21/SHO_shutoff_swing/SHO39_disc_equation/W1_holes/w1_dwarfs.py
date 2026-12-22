"""W1: the ceiling against dwarf spheroidals (half-light radius, dispersion, luminosity, mass inside it from arXiv:0908.2995 Table 1), and the spherical rule against the solved equation on ideal discs. python3 w1_dwarfs.py"""
import numpy as np, w1_lib as W, w1_cap as K, s39_ideal as I
G,A0,nu=W.G,I.A0,W.S.nu_s; print("round body, stars 2 Msun/Lsun, half of them inside r_half, canonical a0, no external field; dispersion km/s")
for n,r,s,e,L,M in (("Leo II",.233,6.6,.5,7.8e5,7.25e6),("Leo I",.388,9.0,.4,5.0e6,2.21e7),("Sculptor",.375,9.0,.2,2.5e6,2.25e7),("Carina",.334,6.4,.2,4.3e5,9.56e6),("Draco",.291,10.1,.5,2.2e5,2.11e7),("Fornax",.944,10.7,.2,1.7e7,7.39e7)):
    gN=G*L/r**2; g=G*M/r**2; law=nu(gN/A0)*gN; need=(g-gN)*3/(4*np.pi*G*r)/K.RC0; o=[]
    for w in (3e5,1e6): c=gN+min(law-gN,4*np.pi/3*G*w*K.RC0*r); o.append(f"ceiling {w:g}: {s*np.sqrt(c/g):.1f}")
    print(f"{n:9s} measured {s} +- {e}; law alone {s*np.sqrt(law/g):.1f}; "+"; ".join(o)+f"; ceiling needed at least {need:.2g} x 126 Msun/kpc^3")
print("ideal exponential disc, ceiling 3e5: rule minus solved equation in ln V at R/Rd =",I.RR[:9])
for y0 in (.03,.3,3.):
    Rd=3.; M=y0*A0*9/G; g,m=I.disc("exp",Rd,.3,M,nr=160,nt=48); R=I.RR*Rd; gN=g.gplane(g.newton(m),R); q=g.gplane(g.aqual(m,A0)[0],R); c=g.gplane(K.capped(g,m,A0,3e5*K.RC0),R); r=gN+np.minimum(q-gN,4*np.pi/3*G*3e5*K.RC0*R); print(y0," ".join(f"{v:+.3f}" for v in .5*np.log(r/c)[:9]))
