import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
CC=299792.458; H0=70.; OM=.3
_z=np.linspace(0,4,20001); _E=np.sqrt(OM*(1+_z)**3+1-OM); _c=np.r_[0,np.cumsum(.5*(1/_E[1:]+1/_E[:-1])*np.diff(_z))]*CC/H0
def chi(z): return np.interp(z,_z,_c)                     # comoving Mpc
def DA(z): return chi(z)/(1+z)
def Ez(z): return np.sqrt(OM*(1+z)**3+1-OM)
def uv(ra,de): r,d=np.radians(ra),np.radians(de); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
G=4.30091e-9                                              # Mpc km2/s2/Msun
def vol(z1,z2,area=2720.): return area/(4*np.pi*(180/np.pi)**2)*4*np.pi/3*(chi(z2)**3-chi(z1)**3)
CLS=((10.6,10.9),(10.9,11.2),(11.2,11.7)); LZ=((.05,.20),(.05,.25),(.05,.30))
SH=((.02,.09,9.5),(.09,.15,10.),(.15,.20,10.3))
RING=np.geomspace(.06,.3,8); RING=np.r_[RING,np.geomspace(.3,1.,5)[1:]]      # 7 + 4 rings, physical Mpc
CR=np.array([.03,.06,.1,.15,.25,.5,.7,1.0])               # companion rings; last one is the background
CA=np.pi*np.diff(CR**2)
