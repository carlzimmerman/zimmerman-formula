"""published HI numbers against SHO23's rings and the smooth discs: Swaters et al. 2002 (arXiv:astro-ph/0204525), mean face-on HI surface density inside 3.2 optical disc lengths and the radius of 1 Msun/pc^2. Helium factor 1.33 taken out of ours. python e3_hi.py"""
import e3_core as E, e3_gas as Q, numpy as np, os, s39_try as Y
SW={"UGC00731":(46,191,5.5),"UGC01281":(46,206,3.0),"UGC04278":(45,193,4.1),"UGC04499":(22,143,7.2),"UGC05414":(30,146,6.0),"UGC05721":(14,225,11.7),"UGC05829":(39,188,6.7),"UGC06446":(28,182,5.5),"UGC07232":(15,112,7.8),"UGC07524":(135,527,3.9),"UGC07690":(12,140,8.8),"UGC12732":(35,272,4.7)}
if __name__=="__main__":
    o=[]; print("galaxy      mean Sigma_HI inside 3.2 h: published | rings, smooth | R(1 Msun/pc2) published kpc | rings, smooth | last radius, 3.2 h (kpc)")
    for n,(h,rh,s0) in SW.items():
        z=np.load(os.path.join(Q.OUT,f"e3gas_{n}.npz")); D=Y.F.NM[n]["D"]; k=D*1e3/206265; r=np.linspace(0,3.2*h*k,801); r=(r[1:]+r[:-1])/2; rm=lambda q:np.where(q<=z["R"][-1],z["ring"][np.clip(np.searchsorted(z["edges"],q)-1,0,len(z["R"])-1)],z["ring"][-1]*np.exp(-np.maximum(q-z["R"][-1],0)/(.2*z["R"][-1])))/1.33; sm=lambda q:z["s"]*Q.sg(z["p"],q,Q.K)/1.33
        me=lambda f:(f(r)*r).sum()/r.sum(); q=np.linspace(.01,3*rh*k,3000); ed=lambda f:q[np.flatnonzero(f(q)>=1)[-1]] if (f(q)>=1).any() else np.nan; v=(me(rm)/s0,me(sm)/s0,ed(rm)/rh/k,ed(sm)/rh/k); o.append(v); print(f"{n:10s} {s0:5.1f} | {me(rm):5.1f} {me(sm):5.1f} | {rh*k:5.1f} | {ed(rm):5.1f} {ed(sm):5.1f} | {z['R'][-1]:5.1f} {3.2*h*k:5.1f}")
    o=np.array(o); print("ratio to published, median and 16-84: mean rings, mean smooth, radius rings, radius smooth\n",np.median(o,0).round(2),np.percentile(o,[16,84],axis=0).round(2).tolist())
