"""SHO41 step 4: fold each published curve about its centre. Bins of 2 arcsec or a quarter disc length, whichever is wider, from 2 arcsec outward; only bins measured on both sides. Speed = half the difference between the two sides, so an error of the systemic speed drops out and an error of the centre drops out to first order.
Divided by (1 + z) and by the sine of the tilt. No law is used here. The noise is read from how much the two sides differ. python3 -I p41_curves.py -> cache/curves.pkl, noise numbers"""
import os,sys,pickle
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); import p41_data as D, p41_sample as SA
def side(r,v,e):
    w=1/(e**2+25.); m=(w*v).sum()/w.sum()
    if len(v)>=4: k=abs(v-np.median(v))<4*max(1.4826*np.median(abs(v-np.median(v))),5.); w=w*k; m=(w*v).sum()/w.sum()
    return (w*r).sum()/w.sum(),m,np.sqrt(1/w.sum()),int((w>0).sum())
def fold(x):
    a=D.rc(x["n"]); R,V,E=a.T; sg=np.sign((R*V).sum()); V=V*sg; h=SA.width(x); k=np.floor((abs(R)-2)/h).astype(int); o=[]
    for j in range(0,k.max()+1):
        p,q=(k==j)&(R>0),(k==j)&(R<0)
        if p.any() and q.any(): a=side(R[p],V[p],E[p]); b=side(-R[q],-V[q],E[q]); o.append(((a[0]+b[0])/2,(a[1]+b[1])/2,np.hypot(a[2],b[2])/2,(a[1]-b[1])/2,a[3]+b[3]))
    o=np.array(o); s=np.sin(np.radians(x["inc"]))*(1+x["z"]); return dict(n=x["n"],as_=o[:,0],R=o[:,0]*x["D"]/(1+x["z"])/D.AS,x=o[:,0]/x["Rd"],V=o[:,1]/s,e=o[:,2]/s,d=o[:,3]/s,m=o[:,4],sin=s)
if __name__=="__main__":
    Y=pickle.load(open(os.path.join(HERE,"cache","sample.pkl"),"rb")); C={x["n"]:fold(x) for x in Y}; pickle.dump(C,open(os.path.join(HERE,"cache","curves.pkl"),"wb")); pc=lambda v:np.percentile(v,[5,25,50,75,95]).round(3)
    print(len(C),"curves; bins",pc([len(c["R"]) for c in C.values()]),"published error of a folded bin over the largest speed",pc(np.concatenate([c["e"]/c["V"].max() for c in C.values()])))
    # how the two sides differ, after taking out a constant and a shift of the centre
    lag={}; rm=[]; zone={}
    for c in C.values():
        n=len(c["R"]); vm=np.median(np.sort(c["V"])[-3:]); 
        if n<6 or vm<40: rm.append((c["n"],np.nan)); continue
        g=np.gradient(c["V"],c["R"]); A=np.c_[np.ones(n),g*c["R"][-1]/vm]; q=np.linalg.lstsq(A,c["d"],rcond=None)[0]; r=(c["d"]-A@q)/vm*np.sqrt(n/(n-2)); rm.append((c["n"],r.std()))
        for i in range(n):
            b=min(int(c["x"][i]/.5),8); zone.setdefault(b,[]).append((r[i]**2-(c["e"][i]/vm)**2,r[i]**2))
            for j in range(i,n): l=c["x"][j]-c["x"][i]; lag.setdefault(int(round(l/.25)),[]).append(r[i]*r[j]-(i==j)*(c["e"][i]/vm)**2)
    q=np.array([v for _,v in rm]); print("side to side difference (half), share of top speed, per galaxy",np.nanpercentile(q,[5,25,50,75,90,95,99]).round(3)); print("by radius (R/Rd): rms, and rms beyond the published errors",{f"{b/2:.1f}":(round(np.sqrt(np.median([w for _,w in v])/.455),3),round(np.sqrt(max(np.mean([u for u,_ in v]),0)),3),len(v)) for b,v in sorted(zone.items())})
    print("correlation with separation in R/Rd:",{f"{l*.25:.2f}":round(np.mean(v)/np.mean(lag[0]),2) for l,v in sorted(lag.items()) if l<13}); pickle.dump(dict(rm),open(os.path.join(HERE,"cache","sides.pkl"),"wb"))
