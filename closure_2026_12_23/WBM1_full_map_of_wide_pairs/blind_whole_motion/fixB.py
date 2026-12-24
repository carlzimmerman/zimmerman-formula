# what it costs to hold B at the tested value, and what B is tied to
import model,model_mix,numpy as np
for w in('near','far'):
    D_=model.load(w);T=dict(np.load(f'realT_{w}_off.npz'))
    for nm,m,fx in(('main',model,None),('mix',model_mix,{'kap':None})):
        for f,b in(('canonical',.16),('alt',.19)):
            F=m.Fit(D_,T,m.FOOT[f],fix=fx);x,v=F.run();C=np.linalg.inv(F.H[np.ix_(F.act,F.act)]);c=C[0]/np.sqrt(C[0,0]*np.diag(C));act=list(F.act);y,vv=F.run(fixB=b,x0=x)
            print(w,nm,f,'B=%.2f costs chi2 %.1f'%(b,2*(vv-v)),dict(zip(m.NAMES[1:],y[1:].round(2))),'corr',{m.NAMES[i]:round(q,2) for i,q in zip(act,c)})
