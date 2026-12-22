from core import *
# health scan, finite differences of H; K_par=1-H_uu, K_perp=1-H_u/u must be in (0,1)
rng=np.random.default_rng(1)
for th in(.05,.5,.8,.95,.999,1.0,1.02,1.2,-.1):
    k=Key(abs(th));lo=[9,9];hi=[-9,-9];mm=[]
    for S in np.geomspace(1e-4,30,60):
        w=k.u1(S)
        for u in w*np.concatenate([np.geomspace(1e-5,1,60)[:-1],[1.001,1.5,3]]):
            s,su,sS,eS,_=k.all(u,S)
            if th<0:s,su=-s,-su
            a=1-Jpp(u)-su;b=1-Jp(u)/u-s/u
            lo=[min(lo[0],a),min(lo[1],b)];hi=[max(hi[0],a),max(hi[1],b)]
    print('theta',th,'K_par in [%.4g,%.6g] K_perp in [%.4g,%.6g]'%(lo[0],hi[0],lo[1],hi[1]))
# LP check of the bound: maximise int_0^w s dv, s<=v/(1+v), d(s+J')/dv>=0, s(w)=0 (jump down forbidden)
from scipy.optimize import linprog
for w in(.05,.2,1,5):
    n=400;v=(np.arange(n)+.5)*w/n;d=w/n;jp=v*v/(1+v)
    A=np.zeros((n,n));b=np.zeros(n)
    for i in range(n-1):A[i,i]=1;A[i,i+1]=-1;b[i]=jp[i+1]-jp[i]
    A[n-1,n-1]=1;b[n-1]=Jp(w)-jp[-1]
    r=linprog(-np.ones(n)*d,A_ub=A,b_ub=b,bounds=[(-10,x/(1+x)) for x in v])
    print('w',w,'LP max',-r.fun,'F1',F1(w))
# sub-leading: homogeneous free region mass term eta_SS
k=Key(.8)
for S in(.01,.1,1):
    w=k.u1(S);h=1e-4*S
    print('S',S,'eta_SS at u/u1=.02,.1,.3,.6,.9:',[round((k.all(q*w,S+h)[3]-k.all(q*w,S-h)[3])/2/h,3) for q in(.02,.1,.3,.6,.9)])
