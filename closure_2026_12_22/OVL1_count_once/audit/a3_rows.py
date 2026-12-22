"""Audit 3: G10a, X-COP and the Milky-Way-free rows with own formulae (data arrays from nwt33_lib, nothing else of the lane). nice -n 5 python3 -W ignore -B a3_rows.py"""
import os,sys,math
sys.dont_write_bytecode=True; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..","..","..","closure_2026_12_21","NWT_new_ways_to_a_theory","NWT33_wanted_share")); sys.argv=sys.argv[:1]
import numpy as np, nwt33_lib as N
G=6.6743e-11;MS=1.98847e30;KPC=3.0856775814913673e19; q=5.41/6.41; f=1/6.41; s0=(1-math.sqrt(1-f))**2
A0=dict(canonical=9.3603e-11,alt=1.1312e-10)
def felt(b,c,a0,s):
    law=lambda x:x/2+np.sqrt(x*x/4+a0*x); L=law(np.maximum(b-s*a0,0)); lock=b+c>=L; k=np.minimum(c+s*a0,.999999*a0); y=np.where(lock,b+c,k*a0/(a0-k)); h=5.41*np.maximum(y/np.maximum(c,1e-300)-1,0); return np.maximum(L,b+np.where(c>0,c*(.45+.38*(h+1.16)**.53),0))
def nfw(M,r,z):
    M=np.asarray(M,float); c=5.71*(M/(2e12/.7))**-.084*(1+z)**-.47; R=(3*M/(800*np.pi*N.RC(z)))**(1/3); m=lambda x:np.log1p(x)-x/(1+x); return q*M*m(np.minimum(r,R)*c/R)/m(c)
S=N.S_; R=S["R"][:,None]; b=S["GB"]; c=G*MS*nfw(S["L"],R,0.)/(R*KPC)**2; ng=len(S["i0"]); e=np.append(S["i0"],len(S["GO"]))
for ft,a0 in A0.items():
    for nm,s in(("first",0.),("second",s0)):
        r=S["GO"][:,None]-np.log10(np.maximum(felt(b,c,a0,s),1e-300)); num=den=0.
        for i in range(ng):
            w=S["W"][e[i]:e[i+1]]; x=np.where(w>0,r[e[i]:e[i+1]],0); a=(w*x*x).sum(0); d=w.sum(0); j=int(np.argmin(np.where(d>0,a/np.maximum(d,1e-300),0))) ; num+=a[j]; den+=d[j]
        v=[]
        for p in N.XC:
            t=N.XS[p["name"]]; r_=p["r_kpc"]; k=G*MS/(r_*KPC)**2; M=float(N.lump_hot(t["g5"])); v.append(math.log10(p["M_obs"]*k/float(felt(np.array([k*p["M_b"]]),np.array([k*nfw(M,r_,t["z"])]),a0,s)[0])))
        print(f"[{ft}] {nm}: G10a {math.sqrt(num/den):.4f}; X-COP mean {np.mean(v):+.4f}, scatter {np.std(v):.3f}, first cluster {N.XC[0]['name']} {v[0]:+.3f} ({len(v)} clusters)")
