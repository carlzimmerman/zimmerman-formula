"""heavy-tailed misses; bootstrap; who carries the slope; two-sided tilt look"""
from sample import *
from scipy.optimize import minimize
from scipy.special import gammaln
s=build(); K=dict(LC=("law",A0["canonical"]),LA=("law",A0["alt"]),CO=("counted",),TU=("tuned",))
def tfit(k,s,nu=3.,free=False):
    y,x,sig2,U=ingredients(k,s)
    def f(p):
        sc=np.exp(p[0]); v=sig2+sc**2; r=y-U@p[1:5]-(p[5]+p[6]*x if free else 0)
        return -2*np.sum(gammaln((nu+1)/2)-gammaln(nu/2)-.5*np.log(nu*np.pi*v)-(nu+1)/2*np.log1p(r*r/(nu*v)))+np.sum(p[1:5]**2)
    p0=np.r_[np.log(.04),np.zeros(6 if free else 4)]; b=minimize(f,p0,method="BFGS"); return b.fun,b.x
for nu in (2.,3.,5.):
    L={n:tfit(k,s,nu) for n,k in K.items()}; F={n:tfit(k,s,nu,True) for n,k in K.items()}
    print("Student nu=%g: gap CO-LC %+.1f CO-LA %+.1f TU-LC %+.1f TU-LA %+.1f | scatter %.3f | free: "%(nu,L["CO"][0]-L["LC"][0],L["CO"][0]-L["LA"][0],L["TU"][0]-L["LC"][0],L["TU"][0]-L["LA"][0],np.exp(L["LC"][1][0])),{n:(round(v[1][5],3),round(v[1][6],3),round(L[n][0]-v[0],1)) for n,v in F.items()})
rng=np.random.default_rng(5); Q=[]
for i in range(400):
    j=rng.integers(0,len(s.r),len(s.r)); o=S(); o.__dict__.update({k:(v[j] if isinstance(v,np.ndarray) else v) for k,v in s.__dict__.items()})
    a,b,c=grade(K["LC"],o),grade(K["CO"],o),grade(K["LA"],o); Q.append((a["A"],a["B"],b["A"],b["B"],c["A"],b["L0"]-a["L0"],b["L0"]-c["L0"]))
Q=np.array(Q); print("bootstrap sd: LC A %.3f B %.3f; CO A %.3f B %.3f; LA A %.3f; gap CO-LC mean %.1f sd %.1f, below 6 in %.2f; CO-LA mean %.1f sd %.1f, below 6 in %.2f"%(*Q.std(0)[:5],Q[:,5].mean(),Q[:,5].std(),(Q[:,5]<6).mean(),Q[:,6].mean(),Q[:,6].std(),(Q[:,6]<6).mean()))
lm=np.log10(s.Ms+s.Mg)
for a,b in ((8,9.5),(9.5,10),(10,10.5),(10.5,11.5),(8,10.5),(9.5,11.5)):
    o=sub(s,(lm>=a)&(lm<b)); g={n:grade(k,o) for n,k in K.items()}; yy={n:np.median(ingredients(k,o)[0]) for n,k in K.items()}
    print("mass %.1f-%.1f n %d medians LC %+.3f LA %+.3f CO %+.3f TU %+.3f | gap CO-LC %+.1f"%(a,b,len(o.r),yy["LC"],yy["LA"],yy["CO"],yy["TU"],g["CO"]["L0"]-g["LC"]["L0"]))
# partial: does gas share or size matter after mass (both forecasts)?
fg=s.Mg/(s.Ms+s.Mg); sz=np.log10(s.Rd); z=lambda v:(v-v.mean())/v.std()
io=np.rad2deg(np.arccos(np.sqrt(np.clip((s.ba**2-.04)/.96,0,1)))); good=(io>45)&(s.gr>0)
for n,k in K.items():
    y=ingredients(k,s)[0][good]; X=np.stack([np.ones(good.sum()),lm[good]-10,fg[good]-.5,sz[good]-.5,np.log10(s.D[good]/50),np.log10(s.rkin[good]/s.r50[good])-.8],1)
    c,_,_,_=np.linalg.lstsq(X,y,rcond=None); e=y-X@c; C=np.linalg.inv(X.T@X)*e.var()*len(y)/(len(y)-6); print("  multi-fit %s n %d: mass %+.3f(%.3f) gas share %+.3f(%.3f) size %+.3f(%.3f) distance %+.3f(%.3f) reach %+.3f(%.3f) rms %.3f"%((n,len(y))+tuple(np.ravel([(c[i],C[i,i]**.5) for i in range(1,6)]))+(e.std(),)))
print("D26 arcmin pct",np.percentile(s.d26,[5,50,95]))
