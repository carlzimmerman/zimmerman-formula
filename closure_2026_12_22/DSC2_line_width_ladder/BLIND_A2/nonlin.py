import json
from core import *
r=json.load(open('main.json')); D=Discs(); SB=Simba()
for f,k in [('canonical','law'),('alt','law'),('canonical','simba')]:
    m=Model(D,k,A0[f] if k=='law' else None,sky=SB if k=='simba' else None); q=r[f][k]; z=q['shifts']
    # exact: star scale and drift moved inside the forecast
    D2T=D.T.copy(); ds=0.1*z['star']+0.03*z['drift']*(D.T-10)
    y=m.lvn(ds=ds,dg=.04*z['gas'],dD=.02*z['dist'],dm=.1*z.get('mass',0))
    F=(D.pw[q['e']]*y).sum(1); w=np.linalg.cholesky(PC)@np.array([z['w0'],z['w1']])
    lin=D.lv-m.F[q['e']]-sum(m.dF[q['e']][n]*z[n] for n in m.names)-w[0]-w[1]*D.x
    ex=D.lv-F-w[0]-w[1]*D.x
    print(k,f,'left linear',np.round([np.median(lin[i]) for i in D.ib],4),'left exact',np.round([np.median(ex[i]) for i in D.ib],4))
