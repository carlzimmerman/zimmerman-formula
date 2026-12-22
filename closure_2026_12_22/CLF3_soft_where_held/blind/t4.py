from core import *
from t1b import fam
th,mu,ft=.8,.01,'can';k=Key(th);a0=A0[ft]
print('--- g: push vs constant stiffness, same charge; e: inward force on charge just outside; ')
for M in(1e9,1e10,1e11):
    h=halo(th,mu,M,ft);R=h['R'];x0=h['x0'];r=np.linspace(R*1e-5,R,200001);u=np.array(ulaw_v(r)) if 0 else (x0/r**2+np.sqrt((x0/r**2)**2+4*x0/r**2))/2
    Q=r*r*u-x0;dQ=np.diff(Q);rm=(r[1:]+r[:-1])/2;Qt=Q[-1]
    A=np.sum(dQ*np.sinh(mu*rm)/(mu*rm))+Q[0]
    o=[]
    for q in(1.001,1.3,2,4,8):
        z=q*R;uc=A*exp(-mu*z)*(1+mu*z)/z**2;uk=exp(h['sol'].sol(z)[1]);uN=(Qt+x0)/z**2;o.append('%gR key/const %.4f, key %.4g, const %.4g, (gphi-gXi)/a0 %.4g'%(q,uk/uc,uk,uc,uN-uk))
    print('M %.0e Mtot/Mb %.2f'%(M,(Qt+x0)/x0),*o,sep='\n   ')
print('--- f: larger mu, theta sweep, big masses: R[kpc] uR SR, and min u/u1 inside')
from t1 import run
def mi(h):
    q=fam(h,h['lnA']-1e-7);return q[4],q[5]
for a,b,c in((.8,.01,1e10),(.8,.04,1e10),(.8,.1,1e10),(.8,1.,1e10),(.8,10.,1e10),(.2,.01,1e10),(.5,.01,1e10),(.95,.01,1e10),(.999,.01,1e10),(.8,.01,1e8),(.8,.01,1e12),(.8,.01,1e13),(.8,.01,1e14)):
    try:
        h=halo(a,b,c,ft);print(a,b,'%.0e'%c,'R %.4g u %.4g S %.4g'%(h['R'],h['uR'],h['SR']),'min u/u1 inside %.4f at %.3g'%mi(h),flush=True)
    except Exception as e:print(a,b,c,'fail',e)
