from core import *
from t1b import fam
import warnings;warnings.filterwarnings('ignore')
th,mu,ft=.8,.01,'can';k=Key(th);a0=A0[ft]
print('strict largest R, fine scan')
for mm,M in((.01,1e12),(.01,1e13),(.04,1e10),(.1,1e10),(.24,1e10),(.24,1e11)):
    x0=G*M*Ms/a0/kpc**2;b=None
    for a in np.linspace(-4,6,81):
        try:q=fam(dict(k=k,mu=mm,x0=x0),a)
        except Exception:continue
        if q and q[4]>=1:b=q
    print(mm,'%.0e'%M,b and 'R %.4g uR %.3g SR %.3g r_M %.3g'%(b[0],b[2],b[3],sqrt(x0)),flush=True)
