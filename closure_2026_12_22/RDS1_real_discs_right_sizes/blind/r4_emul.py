"""Is the lane's smooth stand-in for the bends good where reading S puts the truth?  Lane's quadratic against the lane's own bend program there."""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); from rds1_lib import *
X2=os.path.join(HERE,'../../_external_data/rds1_blind/'); z=np.load(X2+'r2_nodes.npz'); p=np.load(os.path.join(XD,'sharp_poly_canonical_table_0.2_0.5.npz')); dA=np.load(ED+'/fc_main.npz')['dA'][:,:,0,0].mean(1)
def poly(u): return np.concatenate([np.ones((1,)+u.shape[1:]),u]+[(u[i]*u[j])[None] for i in range(4) for j in range(i,4)])
be=np.polyfit(np.log10(Mb),np.log10(M0),1)[0]; R={k:[] for k in('live1','live2')}
for u in z['V'][:2]:
    f1,f2,fh,fc=10**(np.array([.2,.1,.2,.1])[:,None]*u); Mo=M0*f1**be*fh; c=(Mo/M0)**(1/3); b=bends_raw('canonical',.2,.5,Mb*f1,T50*f2,Mo,R0*c,rs0*c*fc,OB,KAP[.2])
    for k in R: R[k].append((np.exp((p[k]*poly(np.clip(u,-4,4))).sum(0)),b[k]))
med=np.median(np.abs(np.load(ED+'/fc_main.npz')['dA'][:,:,0,0]),1); lim=.5*largest(Mb,size(KAP[.2]),M0,R0,rs0)
for k,v in R.items():
    b0=np.exp(p[k][0]); f=(b0*dA)**2; ok=np.isfinite(f)&(med<lim)&np.all([np.isfinite(a)&np.isfinite(b) for a,b in v],0); f=np.where(ok,f,0); w=f/f.sum()
    for a,b in v: r=(a/b)[ok]; print(k,'stand-in over exact at likely truths (S): median %.3f, 5 to 95 per cent %.2f to %.2f; weighted by forecast^2: stand-in/table %.2f, exact/table %.2f; share of weight more than 20 per cent off %.2f'%(np.median(r),*np.percentile(r,[5,95]),(w*np.where(ok,a/b0,0)).sum(),(w*np.where(ok,b/b0,0)).sum(),w[ok][abs(r-1)>.2].sum()),flush=True)
