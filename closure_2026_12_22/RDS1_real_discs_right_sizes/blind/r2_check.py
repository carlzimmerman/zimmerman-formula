from b7_fit import *
z=np.load(X+'r2_nodes.npz'); U,V,Y=z['U'],z['V'],z['Y']; me=d['dA'][:,:,0].mean(1); b0=Y[0]; k=keepmask(0); f=(b0*me)**2*k; w=f/f.sum()
def poly(u): return np.concatenate([np.ones((1,)+u.shape[1:]),u]+[(u[i]*u[j])[None] for i in range(4) for j in range(i,4)]+[u**3])
def p2(u): return poly(u)[:-4]
print('largest |u| at nodes',abs(U).max(0),'discs with any negative bend, weight',w[(Y<=0).any(0)].sum(),(Y<=0).any(0)[k].mean())
i=np.argsort(-w)[:6]; print('top discs weight',w[i].round(3),'u0',V[0][0][i].round(1),'u1',V[0][1][i].round(1))
for nm,P,tr,inv in(('asinh cubic',poly,lambda y:np.arcsinh(y/(.05*abs(b0)+1e6)),lambda q:np.sinh(q)*(.05*abs(b0)+1e6)),('log quadratic',p2,lambda y:np.log(np.maximum(y,1e6)),np.exp),('log cubic',poly,lambda y:np.log(np.maximum(y,1e6)),np.exp)):
    c=np.linalg.lstsq(P(U.T).T,tr(Y[:35]),rcond=None)[0]
    for v,y in zip(V[:2],Y[35:]): q=inv((c*P(v)).sum(0)); r=q/y; print(nm,'5-95',np.percentile(r[k],[5,50,95]).round(3),'weighted emul/table %.2f exact/table %.2f'%(w@(q/b0),w@(y/b0)),'weight >20%% off %.2f'%w[abs(r-1)>.2].sum(), r[i].round(2))
