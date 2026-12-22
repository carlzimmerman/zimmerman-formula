# whole arms, not only the turning points: distance and thickness per 5-deg bin of a simulated stream seen from the Sun (3 per cent distance errors added) against the PS1 bins
import sys; _c=sys.argv[:]; sys.argv=["x"]
from direct import *
def seen(x,seed=0,frac=0.03,lat=9.):
    rng=np.random.default_rng(seed); X=x-SUN; d=np.linalg.norm(X,axis=1); V=X@A_SGR.T; L=np.degrees(np.arctan2(V[:,1],V[:,0]))%360; Bt=np.degrees(np.arcsin(V[:,2]/d)); return (360-L)%360,Bt,d*(1+frac*rng.normal(size=len(d)))
def table(x,verbose=True,scale=1.0):
    lt,Bt,d=seen(x); d=d/scale; out={}
    for arm,(lo,hi,a,b) in dict(L=(30,110,30.,70.),T=(130,185,60.,130.)).items():
        z=np.load(WORK+"sky_%s.npz"%arm)['cen']; rows=[]
        for q in z:
            l0=q[0]; k=(np.abs(Bt)<9)&(np.abs(lt-l0)<=2.5)&(d>=a)&(d<=b)
            if k.sum()<8: rows.append((l0,q[1],q[3],q[6],q[4],int(k.sum()),np.nan,np.nan,np.nan)); continue
            c=fitmix(d[k],a,b,nstart=6); rows.append((l0,q[1],q[3],q[6],q[4],int(k.sum()),c[1],c[2],c[2]/math.sqrt(max(1,c[0]*k.sum()))))
        out[arm]=np.array(rows)
    if verbose:
        for arm in 'LT':
            print(arm," lt  nsky D_sky eD sig_sky | nsim D_sim sig_sim");
            for r in out[arm]: print("  %5.1f %4d %5.1f %4.1f %4.1f | %4d %5.1f %4.1f"%tuple(r[:8]))
    return out
def summary(o):
    L,T=o['L'],o['T']; r={}
    for n,t,lo,hi in (('L',L,40,95),('T',T,145,185)):
        k=(t[:,0]>lo)&(t[:,0]<hi)&np.isfinite(t[:,6]); r[n+'_rms']=float(np.sqrt(np.mean((t[k,6]-t[k,2])**2))); r[n+'_mean']=float(np.mean(t[k,6]-t[k,2])); r[n+'_sig_sky']=float(np.median(t[k,4])); r[n+'_sig_sim']=float(np.median(t[k,7])); r[n+'_bins']=int(k.sum())
    return r
if __name__=="__main__":
    for f in _c[1:]:
        z=np.load(WORK+f); print("=====",f); o=table(z['x'].astype(float)); print(summary(o))
