# best streams (shell gravity) measured in the Galactocentric way and exactly as the sky is (from the Sun, |B|<9, windows, 3% distance errors), for several bin starts; chi2 with the like-for-like numbers
import sys; _c=sys.argv[:]; sys.argv=["x"]
from direct import *
import compare_sky as cs_
DATA0=DATA['mine'][0]; ERR0=[math.hypot(a,b) for a,b in zip(DATA['mine'][1],ACC)]
def skynum(x,st=0.,seed=0,ltmax=None,nmin=8):
    lt,Bt,d=cs_.seen(x,seed); out=[]
    for lo,hi,a,b in ((30,110,30.,70.),(130,200 if ltmax is None else ltmax,60.,130.)):
        ph,rr,ee=[],[],[]
        for l in np.arange(lo+st,hi,5):
            q=d[(np.abs(Bt)<9)&(lt>=l)&(lt<l+5)&(d>=a)&(d<=b)]
            if len(q)<nmin: continue
            c=fitmix(q,a,b,nstart=6); Y=pos_from_lamtilde(np.array([l+2.5]),np.array([0.]),np.array([c[1]])); r_,p_=rphi(Y); ph.append(p_[0]);rr.append(r_[0]);ee.append(max(c[2]/math.sqrt(max(c[0]*len(q),1.)),0.05))
        out.append(turn(ph,rr,ee) if len(ph)>=4 else None)
    a,b=out; return np.array([a[0] if a else np.nan,b[0] if b else np.nan,abs((b[1]-a[1]+180)%360-180) if a and b else np.nan])
if __name__=="__main__":
    for f in _c[1:]:
        J=json.load(open(WORK+f)); pp=J['params']; p=mu0.copy()
        for i,n in enumerate(NAMES):
            if n in pp: p[i]=pp[n]
        v2=field("NFW2",M200=10**p[9],c=p[10]) if J['field']=="NFW2" else field(J['field']); w0,wl=target(p); R={k:[] for k in ("gc","median","half20","half30","sky0","sky2.5","sky0_185","sky2.5_185")}; S=[]
        for sd in range(6):
            o,inf=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],8000,50+sd,dtmyr=2.0); R["gc"].append(measure_sim(o)); R["median"].append(measure_sim(o,est='median')); R["half20"].append(measure_sim(o,half=20.)); R["half30"].append(measure_sim(o,half=30.))
            for st in (0,2.5): R["sky%g"%st].append(skynum(o['x'],st,sd)); R["sky%g_185"%st].append(skynum(o['x'],st,sd,ltmax=185))
            S.append(cs_.summary(cs_.table(o['x'],verbose=False)))
        print("==",f,J['field'],J['variant'],"chi2 fit %.2f"%J['chi2'])
        for k,v in R.items(): v=np.array(v); print("  %-11s"%k,np.round(np.nanmean(v,0),1),"sd",np.round(np.nanstd(v,0),1),"none",int(np.isnan(v[:,2]).sum()),"chi2 %.2f"%chi2(np.nanmean(v,0),p,DATA0,ERR0) if np.isfinite(v).any(0).all() else "")
        print("  whole arms (sim - sky, kpc):",{k:round(float(np.nanmean([s[k] for s in S])),2) for k in S[0]},flush=True)
