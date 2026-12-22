# Lead's check of SYN1's deciding number: the bare law on Li et al.'s clean lenses. Own projection, done numerically; no lane code opened.
import sys, os, re
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np
from scipy.stats import chi2 as X2
here=os.path.dirname(os.path.abspath(__file__)); repo=os.path.abspath(os.path.join(here,*['..']*4)); mut='MUT' in sys.argv
G=4.30091e-9                                    # Mpc (km/s)^2 / Msun
kms2=lambda a: a*3.0857e22/1e6                  # m/s^2 -> (km/s)^2 / Mpc
# universal shape: M(r)=M/2 (1+sqrt(1+4u^2)), u=r/r_M. Extra mass density per (M/r_M^3): u-derivative / (4 pi u^2)
du=lambda u: 2*u/np.sqrt(1+4*u*u)               # dM_extra/du / M
U=np.logspace(-3,6,3000)
def sig(b):                                     # projected extra density at b, in M/r_M^2
    t=np.linspace(0,np.arccosh(1e7/b) if b<1e7 else 1,4000); u=b*np.cosh(t); return 2*np.trapz(du(u)/(4*np.pi*u*u)*u,t)
B=np.logspace(-3,5,700); S=np.array([sig(b) for b in B])
cum=np.concatenate([[0],np.cumsum(.5*(S[1:]*B[1:]**2+S[:-1]*B[:-1]**2)*np.diff(np.log(B)))])+.5*S[0]*B[0]**2*2
DS=2*cum/B**2-S+1/(np.pi*B**2)                  # extra shear plus the point mass, in M/r_M^2
h=lambda x: np.exp(np.interp(np.log(x),np.log(B),np.log(DS)))
print('deep limit check: h*4x at x=1000 -> %.4f (1 for a flat curve)'%(h(1000.)*4000))
z=np.load(os.path.join(repo,'closure_2026_12_21/NWT_new_ways_to_a_theory/NWT12R_blind_review/blind_pop.npz')); lm=z['lm']; q=z['qu'].astype(bool)
src=open(os.path.join(repo,'closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.py')).read()
LI=os.path.join(repo,*re.findall(r'"([^"]+)"',re.search(r'^LI *=.*$',src,re.M).group(0)))
a=np.genfromtxt(os.path.join(LI,'lensing/combined/clean1_delta_sigma.csv'),delimiter=',',names=True); C=np.load(os.path.join(LI,'lensing/combined/clean1_delta_sigma_covariance.npy'))
names=a.dtype.names; print('columns',names); R=a[names[0]]; D=a[names[1]]
ok=(R>.08)&(R<2.75); print('radii used',ok.sum(), np.round(R[ok],3))
Ci=np.linalg.inv(C[np.ix_(ok,ok)])*47/63
for early in (.15,0.):
    M=(10**lm+10**(.31*lm+6.63))*10**(-.010+early*q)
    for foot,a0 in (('canonical',9.3603e-11),('alt',1.1312e-10)):
        rM=np.sqrt(G*M/kms2(a0)); m=np.array([np.mean(M/rM**2*h(r/rM)) for r in R[ok]])/1e12     # Msun/pc^2
        d=m.copy() if mut else D[ok]; res=d-m; c=res@Ci@res
        out=[]
        for lo,hi in ((.08,.135),(.145,.26),(.27,.46),(.49,1.12),(1.25,2.75)):
            s=(R[ok]>lo)&(R[ok]<hi); W=np.linalg.inv(C[np.ix_(ok,ok)][np.ix_(s,s)]); A=(m[s]@W@d[s])/(m[s]@W@m[s]); out.append('%.2f+-%.2f'%(A,(m[s]@W@m[s])**-.5))
        print('early +%.2f %-9s law alone chi2 %.1f / %d  p %.1e  data/model %s'%(early,foot,c,ok.sum(),X2.sf(c,ok.sum()),' '.join(out)))
        if early and foot=='canonical': c0=c
sys.exit(0 if c0>49.5+9 else 1)
