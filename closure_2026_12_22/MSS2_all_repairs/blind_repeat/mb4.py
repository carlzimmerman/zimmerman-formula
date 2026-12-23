"""MSS2 blind, check MB4: speeds drawn from the law for N = 2.9 (red), 1.2 (blue) at every pair's own distance and mass, on the real
hosts with the real background shares and the real number profile (both taken from the real fit in memory; its widths and N are
neither printed nor kept). LVM1's motion side must give N back within 5 per cent, mean of 60 mocks, canonical.
Also: the new line-of-sight integral with a free orbit shape against the old one, and the two-body factor."""
import json, os, sys
import numpy as np
from multiprocessing import Pool
import copy_knd1 as K
N0=(1.2,2.9); _c={}
def setup():
    D=K.load(); red=D["hred"].astype(bool); o=K.measure(D,K.Cfg(needv=False),part2=False); pi=D["pi"].astype(int); R=D["pR"]; c=red[pi].astype(int)
    fl=np.array([1-o["raw"][x][0]/np.array([1e-9+t for t in tot(D,x,pi,R)]) for x in (0,1)]); ring=np.digitize(R,K.PR)-1
    sg=np.empty(len(R)); lN=np.log10(np.array(N0))[c]
    for x in (0,1):
        j=c==x; T=K.sigma_table(o["prof"][x],K.A0["canonical"]); sg[j]=K.vh(D["hM"][pi[j]],K.A0["canonical"])*np.sqrt(10**(lN[j]/2)*K.interp2(T,R[j],D["hM"][pi[j]]+lN[j]))
    return D,sg,fl[c,ring]
def tot(D,x,pi,R):      # weighted number in each ring, as the profile fit counts it
    red=D["hred"].astype(bool); inn=R<300; has=np.bincount(pi[inn],minlength=len(red))>0; m=np.ones(len(red))
    hw=K.host_weights(red,K.cells(D["hM"],D["hz"].clip(.0201,.1599)),m,has); j=(red[pi]==bool(x))&(hw[pi]>0)
    return np.bincount(np.digitize(R[j],K.PR)-1,hw[pi[j]],len(K.PR)-1)
def one(s):
    if not _c: _c["x"]=setup()
    D,sg,fl=_c["x"]; r=np.random.default_rng(s); n=len(sg); mem=r.random(n)>fl; g=r.normal(size=n)*sg
    dv=np.where(mem,g,r.uniform(-K.VW,K.VW,n)); dv=np.where(abs(dv)<K.VW,dv,K.VW*.999)
    return [K.measure(D,K.Cfg(needv=False,oldavg=a),None,dv,part2=False,foot=("canonical",))["canonical"]["N0"] for a in (False,True)]
if __name__=="__main__":
    for p in ((1.,3.),(1.8,2.6)):
        a,b=K.sigma_table(np.array(p),1e-10),K.sigma_table_beta(np.array(p),1e-10,150.,0.); print("integral with beta 0 against the old one, profile",p,"largest difference %.4f"%abs(b/a-1).max())
    print("two-body factor at mass ratio 0.05, 0.1, 0.2:",np.round([K.two_body(q) for q in (.05,.1,.2)],3))
    with Pool(K.S_.NP) as pl: B=np.array(pl.map(one,range(880000,880060),chunksize=5))
    for i,n in ((0,"R5 average"),(1,"old average")):
        m=B[:,i].mean(0); e=B[:,i].std(0)/60**.5; r=m/np.array(N0)
        print("MB4 %-12s red %.3f +- %.3f (put in 2.9, ratio %.3f)  blue %.3f +- %.3f (put in 1.2, ratio %.3f)  scatter %.2f / %.2f %s"%(n,m[1],e[1],r[1],m[0],e[0],r[0],B[:,i,1].std(),B[:,i,0].std(),("PASS" if (abs(r-1)<.05).all() else "FAIL") if i==0 else ""))
