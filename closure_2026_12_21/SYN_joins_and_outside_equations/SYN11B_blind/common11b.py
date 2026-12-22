"""SYN11B shared numbers. Own code, no other lane's script read."""
import numpy as np
G=6.6743e-11; C=2.99792458e8; MPC=3.0856776e22; KPC=MPC/1e3; MSUN=1.98847e30
h=0.674; H0=h*1e5/MPC; OM=0.315; OL=1-OM; FB=1/6.41; OB=OM*FB; OC=OM-OB
A0={'canonical':9.3603e-11,'alt':1.1312e-10}
XI={'alt':{6:1.44e4,8:1.17e4,10:9.5e3},'canonical':{6:1.59e4,8:1.29e4,10:1.05e4}}
RHOC=3*H0**2/(8*np.pi*G)
def E2(z): return OM*(1+z)**3+OL
def extra(x,a0):   # law g^2/(a0+g)=x ; returns g-x, stable form
    s=np.sqrt(x*x/4+a0*x); return a0*x/(x/2+s)
def dextra(x,a0):  # d extra / d x
    s=np.sqrt(x*x/4+a0*x); return -0.5+(x/2+a0)/(2*s)
