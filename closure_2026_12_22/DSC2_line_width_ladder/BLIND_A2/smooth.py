from core import *
# spread of Simba's dark mass at fixed star and hydrogen mass; how much of it is neighbours lying apart
s=Simba(); D=Discs(); i=np.arange(D.n); t=D.m; ix=s.idx(t[:,None],D.mh[:,None])[:,0,:]
r=D.r; lv=s.lvd2(ix,r[:,None]); x=s.ms[ix]-t[:,None]; y=s.mh[ix]-D.mh[:,None]
print('distance to 25th neighbour, by bin'); 
b=G*(1.12*10**D.m+1.28*10**D.lg)/r
V=0.5*np.log10(b[:,None]+10**lv)
for k,q in enumerate(D.ib):
    A=[];B=[];O=[]
    for j in q:
        X=np.c_[np.ones(25),x[j],y[j]]; c,*_=np.linalg.lstsq(X,V[j],rcond=None); A.append((V[j]-X@c)*np.sqrt(25/22)); B.append(V[j]-np.median(V[j])); O.append(c[0]-np.median(V[j]))
    print('%.2f n %4d rad25 %.3f offM %+.3f offH %+.3f  spread V raw %.3f detrended %.3f  centre shift if fitted %+.4f  median Mdark share of V2 %.2f'%(D.bc[k],len(q),np.median(np.hypot(x,y)[q].max(1)),np.median(x[q].mean(1)),np.median(y[q].mean(1)),mad(np.concatenate(B)),mad(np.concatenate(A)),np.median(O),np.median((10**np.median(lv,1)/(b+10**np.median(lv,1)))[q])))
