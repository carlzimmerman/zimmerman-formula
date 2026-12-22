"""Bowl response of each disc: w1 per m/s^2 of dA (before image losses). usage: bend.py footing [weight power]"""
import sys; from common import *; import stiff; from stiff import NODE,massmat,project
np.seterr(all="ignore")
s=np.load(DATA+"/sources.npz"); own,rows,dD,Mb,lm=s["own"],s["rows"],s["dD"],s["Mb"],s["lm"]
m=np.load(DATA+"/measurement/measurement/new_w1.npz"); hal=np.load(DATA+"/catalogue/catalogue/warp_halos.npy")[rows]
Re=m["th50"][rows].astype(float)/206264.806*dD; Rd=Re/0.941; Mbar=Mb[own]                       # Mpc
V=10**hal[:,9]; Gk=4.30091e-9; M200=V**3/(10*Gk*70); R200=Gk*M200/V**2; rs=10**hal[:,11]*1e-3
_x=np.concatenate([[0],np.geomspace(1e-5,1e4,6000)]); _f=_x**1.5*(1+_x)**-2.5
_c=np.concatenate([[0],np.cumsum(.5*(_f[1:]+_f[:-1])*np.diff(_x))])
def mu(x): return np.where(x<1e-3,x**2.5/2.5,np.interp(x,_x,_c))
def Mcold(i,r): return M200[i]*mu(r/rs[i])/mu(R200[i]/rs[i])
FB=Mbar/(Mbar+M200)
def response(foot,law=True,p=1.,sg=1.,rigid_only=False,idx=None):
    q=np.load(os.environ["SYN14R_OUT"]+"/stiff.npz"); P=project(p)[0]; idx=np.arange(len(own)) if idx is None else idx; out=np.zeros(len(idx)); zz=np.zeros((len(idx),len(NODE)))
    for a,i in enumerate(idx):
        y=GM*Mbar[i]*sg/Rd[i]**2/A0[foot]; ly=np.clip(np.log10(y),q["ly"][0],q["ly"][-1]); j=min(int(np.searchsorted(q["ly"],ly,side="right"))-1,len(q["ly"])-2); t=(ly-q["ly"][j])/(q["ly"][j+1]-q["ly"][j])
        lin=lambda K:(1-t)*K[j]+t*K[j+1]
        g=GM*Mbar[i]*sg/Rd[i]**2                                                # units: height in R_d
        KS=g*(q["KN"][0]+(lin(q["KL"]) if law else 0))
        if rigid_only: KS=0*q["KN"][0]
        MM,mv=massmat(lambda r:GM*Mcold(i,r*Rd[i])/(r*Rd[i])**3*Rd[i],1500)
        zz[a]=np.linalg.solve(KS+MM,mv*(1-FB[i])); out[a]=P@zz[a]
    return out,zz
if __name__=="__main__":
    out=os.environ["SYN14R_OUT"]; ok=lambda a:np.round(np.percentile(a,[1,16,50,84,99]),3)
    print("y0 = G M_b/(R_d^2 a0):",ok(GM*Mbar/Rd**2/A0["canonical"]),"  M_b/M_cold(<3R_e)",ok(np.array([Mbar[i]/Mcold(i,3*Re[i]) for i in range(len(own))])))
    sub=np.arange(0,len(own),8); r=rows[sub]; pap=(m["S2_mf_nopsf"]/m["S2_mf_proj"])[r]
    a,_=response("canonical",False,rigid_only=True,idx=sub); b,_=response("canonical",False,idx=sub); c,_=response("canonical",True,idx=sub)
    print("loss by Newton self-gravity alone, w1(with)/w1(without): mine",ok(b/a)," paper's nopsf/proj",ok(pap)," ratio disc by disc",ok(b/a/pap))
    print("law's stiffness on top: w1(law+Newton)/w1(Newton)",ok(c/b)," any negative w1 response:",(c<0).sum())
    for p in (.5,2.): print("fit weight light^%.1f instead of light^1: w1 times"%p,ok(response("canonical",True,p,idx=sub)[0]/c))
    print("w1 per 1e-12 m/s^2:",ok(c*1e-12))
