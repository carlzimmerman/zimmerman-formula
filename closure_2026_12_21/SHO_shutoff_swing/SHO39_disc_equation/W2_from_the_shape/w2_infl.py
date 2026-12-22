"""W2: how much the -2 ln L curvature understates the scatter from galaxy to galaxy, per template (robust variance over curvature variance). Uses out/scores_*.pkl of our own w2_vars.py."""
import pickle,sys,numpy as np, w2_vars as v
for sm in v.SAM:
    s=pickle.load(open(f"W2_from_the_shape/out/scores_{sm.replace(' ','')}.pkl","rb")); g,H=s["g"],s["H"]; q=g.shape[1]-1; o=[]
    for k in range(1,q):
        t=[0,k,q]; h=H[:,t][:,:,t]; d=v.solve(g[:,t].sum(0),h.sum(0)); r=g[:,t]+h@d; I=np.linalg.inv(h.sum(0)); rob=(I@(r.T@r)@I)[1,1]; cur=2*I[1,1]; o.append((rob/cur,d[1],np.sqrt(rob),np.sqrt(cur)))
    o=np.array(o); m=len(v.NAMES); print(f"{sm}: robust / curvature variance, singles median {np.median(o[:m,0]):.1f}, range {o[:m,0].min():.1f} to {o[:m,0].max():.1f}; all {np.median(o[:,0]):.1f}")
    for k in range(m): print(f"   {v.NAMES[k]:36s} natural size {o[k,1]/s['norm'][1][k]:+.3f} +- {o[k,2]/s['norm'][1][k]:.3f} ({o[k,1]/o[k,2]:+.1f} errors), ratio {o[k,0]:.1f}")
    Z=[(o[k,1]/o[k,2],v.LAB[k]) for k in range(m,len(o))]; print("   products by |t|:",[(round(a,1),b) for a,b in sorted(Z,key=lambda z:-abs(z[0]))[:5]])
