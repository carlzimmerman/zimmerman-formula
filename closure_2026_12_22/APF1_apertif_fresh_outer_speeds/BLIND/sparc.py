"""control: SPARC outermost points with this program"""
from blind_lib import *
import os,sys
def load_sparc(ybul=0.5,qmax=2,incmin=30):
    c={k:[] for k in "name r ug us Ms Mg D sD V eV inc gasf".split()}; seen=False; nsep=0
    for l in open(GIV+"SPARC_Lelli2016c.mrt"):
        if l.startswith("-----"): nsep+=1; continue
        if nsep<4: continue
        p=l.split()
        if len(p)<18: continue
        n=p[0]; D,eD=float(p[2]),float(p[3]); inc,ei=float(p[5]),float(p[6]); L=float(p[7])*1e9; MHI=float(p[13])*1e9; Q=int(p[17])
        fn=GIV+"sparc_data/%s_rotmod.dat"%n
        if not os.path.exists(fn) or Q>qmax or inc<incmin: continue
        t=np.array([[float(q) for q in k.split()[:6]] for k in open(fn) if not k.startswith("#") and k.strip()])
        r,V,eV,vg,vd,vb=t[-1]
        Lb=0
        for k,v in dict(name=n,r=r,ug=abs(vg)*vg,us=0.5*vd*abs(vd)+ybul*vb*abs(vb),Ms=0.5*L,Mg=1.33*MHI,D=D,sD=eD/D/LN10,V=V,eV=eV,inc=inc,gasf=0).items(): c[k].append(v)
    s=S()
    for k,v in c.items(): s.__dict__[k]=np.array(v)
    return s
if __name__=="__main__":
    s=load_sparc(); print("n",len(s.r)); lm=np.log10(s.Ms+s.Mg)-10
    for k in (("law","canonical"),("law","alt"),("counted",),("tuned",),("moster",),("behroozi",)):
        kk=(k[0],A0[k[1]]) if k[0]=="law" else k
        y,x,sig2,U=ingredients(kk,s); f=fit(y,x,sig2,U); f2=fit(y,x,np.full(len(y),1e-9),U*0); p=np.polyfit(x,y,1)
        print("%-20s plain mean %+.3f sd %.3f slope %+.3f | A %+.3f(%.3f) B %+.3f(%.3f) s %.3f L0 %.1f L1 %.1f"%(k,y.mean(),y.std(),p[0],f["A"],f["eA"],f["B"],f["eB"],f["s"],f["L0"],f["L1"]))
