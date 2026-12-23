"""Review, part 1: numbers behind the inference of the true pull and the shrinkage. Reads the lane's 600-disc error runs, no real-sky result."""
from b7_fit import *; XL=os.path.join(HERE,'../../../_external_data/rds1/')
Z=[np.load(XL+f'scatter_{k}.npz') for k in range(4)]; ix=np.concatenate([z['idx'] for z in Z]); O=np.concatenate([z['D'] for z in Z]); full=np.load(os.path.join(HERE,'../../../_external_data/syn14_warps/fc_main.npz'))['dA']
Mb=np.log10(d['Mb']); T=np.log10(B['Rd']*RATIO); dm=Mb-Mb.mean(); ds=T-np.polyval(np.polyfit(Mb,T,1),Mb); print('spread mass %.3f, size about relation %.3f'%(dm.std(),ds.std()),'kept part',1-(.2/dm.std())**2,1-(.1/ds.std())**2)
for c,name in enumerate(A0):
    siz=np.linalg.norm(full[:,:,c],axis=2).mean(1); tb=full[ix][:,:,c,0].mean(1); o=O[:,1,:,c].mean(1); s=siz[ix]; u=s>0
    def reg(q): w=1/s[q]**2; sb=(tb*o)[q]@w/((tb**2)[q]@w); return sb,(((o-sb*tb)[q]**2)@w)/((tb**2)[q]@w)
    print(name); ed=np.quantile(s[u],[0,.25,.5,.75,.9,1])
    for a,b in zip(np.r_[ed[:-1],ed[3]],np.r_[ed[1:],ed[-1]]):
        q=u&(s>=a)&(s<=b); sb,k=reg(q); print(' size %.1e-%.1e n %d: obs on true %.2f, err/spread k %.2f | lane true on table %.2f, with errors that scale with the true pull %.2f'%(a,b,q.sum(),sb,k,(1-k)/sb,sb/(sb*sb+k)))
    # direct: true on observed, grouped by OBSERVED strength (tables as truth), and weighted by forecast strength squared
    ao=abs(o); od=np.argsort(ao)
    for lo,hi in((.5,.75),(.75,.9),(.9,1),(.95,1)):
        q=od[int(lo*600):int(hi*600)]; print('  observed strength %.2f-%.2f: true on observed, plain %.2f, unweighted by size'%(lo,hi,(tb*o)[q].sum()/(o*o)[q].sum()))
    f=B[name+'_live']*d['ob']*d['dA'][:,:,c].mean(1); W=f*f*keepmask(c); W/=W.sum(); D=np.log10(abs(d['dA'][:,:,c].mean(1))+1e-20)
    print('  discs that carry the live forecast (weight f^2): mean lg mass off average %.2f, size off relation %.2f, lg pull off median %.2f, effective number %.0f; share of weight in top size quartile %.2f, top 1 per cent by size %.2f'%(W@dm,W@ds,W@(D-np.median(D)),1/(W@W),W[siz>np.quantile(siz,.75)].sum(),W[siz>np.quantile(siz,.99)].sum()), 'S shift of mass %.2f dex'%(-(W@dm)*(.2/dm.std())**2))
