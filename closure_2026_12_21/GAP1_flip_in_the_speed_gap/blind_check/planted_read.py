from stacklib import *
E=[10.6,10.9,11.1,11.3,11.5,11.7]
for suf,what in(('_p1','N=1, no noise'),('_p6','N=6, no noise'),('_n1','N=1, real shapes turned at random'),('_n6','N=6, real shapes turned'),('_st','N=1 below 11.3, 12 above, real shapes turned')):
    if not os.path.exists(TMP+f'sum_W_south{suf}.npz'): continue
    W=Sample('W',suf); m=W.T['med']; print(what)
    for a,b in zip(E[:-1],E[1:]):
        mm=np.nan_to_num(m); st=W.stack((mm>=a)&(mm<b),m=m,boost=False)
        if suf in('_p1','_p6'):
            # noise-free: compare ring by ring, and solve for N with equal fractional weights
            g=np.arange(-1,2,.002); c=[np.sum((np.log(st.ds[RING]/st.model(x,'can_1000')[RING]))**2) for x in g]; n=float(suf[2]); print('  %.1f n %d ring ratio %s N %.3f'%(a,st.n,np.round(st.ds[RING]/st.model(np.log10(n),'can_1000')[RING],3),10**g[np.argmin(c)]))
        else:
            v=st.N('can_1000'); print('  %.1f n %d N %.2f [%.2f,%.2f] chi2 %.1f'%(a,st.n,v['N'],v['lo'],v['hi'],v['chi2']))
