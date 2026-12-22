"""HFL1: the paper's template (elliptical NFW, Diemer & Joyce concentration) and the known-answer test K1. python3 hfl1_template.py [MUTATE]"""
import os,sys,warnings,numpy as np; warnings.filterwarnings("ignore")
from colossus.cosmology import cosmology; from colossus.halo import concentration
from scipy.optimize import minimize_scalar
HERE=os.path.dirname(os.path.abspath(__file__)); h=.67; ZL=[.3,.5,.7]; CO=cosmology.setCosmology("eu",dict(flat=True,H0=67.,Om0=.31,Ob0=.049,sigma8=.81,ns=.965)); MUT=sys.argv[1] if len(sys.argv)>1 else ""
PR=dict(red=[[(.200,.0485),(.141,.0365),(.165,.0425)],[(.178,.070),(.109,.0335),(.152,.0325)],[(.638,.277),(.051,.052),(.179,.0435)]],blue=[[(.138,.111),(.200,.1215),(.373,.189)],[(-.017,.139),(.006,.131),(.039,.2115)],[(-.335,.286),(.128,.1445),(.094,.226)]])   # printed f_h, mean error
def A_of(R,S2):
    """A = -S2 + 6 R^-4 Int_0^R R'^3 S2 dR' on a log grid"""
    L=np.log(R); w=S2*R**4; s=(np.log(abs(w[1])+1e-300)-np.log(abs(w[0])+1e-300))/(L[1]-L[0]); I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/max(s,.5)
    if MUT=="noinner": I=I*0
    return (-S2 if MUT!="sign" else S2)+6*I/R**4
def _s0(x):
    o=np.empty_like(x); a=x<1; b=~a; o[a]=(1-2/np.sqrt(1-x[a]**2)*np.arctanh(np.sqrt((1-x[a])/(1+x[a]))))/(x[a]**2-1); o[b]=(1-2/np.sqrt(x[b]**2-1)*np.arctan(np.sqrt((x[b]-1)/(1+x[b]))))/(x[b]**2-1); return o
_G=np.geomspace(1e-5,1e4,18001)*1.00000123; _L=np.log(_G); _S=_s0(_G); _M=np.concatenate([[0],np.cumsum(.5*((_S*_G**2)[1:]+(_S*_G**2)[:-1])*np.diff(_L))])+_S[0]*_G[0]**2/2; _D=2*_M/_G**2-_S; _T=A_of(_G,-np.gradient(_S,_L))/4
def nfw(M,z,r):
    """M200 in Msun/h, r in kpc/h physical -> DeltaSigma and template T in h Msun/pc^2, r200"""
    c=concentration.concentration(M,"200c",z,model="diemer19"); rc=CO.rho_c(z); r2=(3*M/(800*np.pi*rc))**(1/3); rs=r2/c; k=2*200/3*c**3/(np.log(1+c)-c/(1+c))*rc*rs/1e6; x=np.log(np.asarray(r)/rs); return k*np.interp(x,_L,_D),k*np.interp(x,_L,_T),r2
def load():
    P={}
    for l in open(os.path.join(HERE,"points.tsv")):
        if l[0]=="#": continue
        q=l.split(); P.setdefault((q[0],int(q[1]),int(q[2])),[]).append([float(q[3]),float(q[4]),float(q[5]),float(q[8]),int(q[7]),float(q[9])])
    B={}
    for k,v in P.items():
        a=np.array(v); u=(a[:,4]==1)&(a[:,0]>40)&(a[:,0]<250); n=int(u.sum()); r,s,e,ds=a[u,0],a[u,1],a[u,2],a[u,3]; z=ZL[k[1]]
        lm=minimize_scalar(lambda q:np.sum((np.log(nfw(10**q,z,r)[0])-np.log(ds))**2),bounds=(10.3,14.5),method="bounded").x; d,t,r2=nfw(10**lm,z,r); B[k]=dict(r=r,s=s,e=e,ds=ds,T=r*t/1e3,D=r*d/1e3,lm=lm,r200=r2,ok=np.isfinite(s),z=z,all=a)
    return B
def fit(b,S):
    """height of the template in a signal S (same units as the points)"""
    w=b["ok"]/b["e"]**2; S=np.where(b["ok"],S,0); return (w*S*b["T"]).sum()/(w*b["T"]**2).sum(),(w*b["T"]**2).sum()**-.5
def comb(v,e): v,e=np.array(v),np.array(e); w=1/e**2; return (w*v).sum()/w.sum(),w.sum()**-.5
if __name__=="__main__":
    B=load(); bad=0; R={}
    for k,b in B.items():
        f,e=fit(b,b["s"]); p=PR[k[0]][k[1]][k[2]]; n=int(b["ok"].sum()); chk=k[0]=="red" and n>=6; good=abs(f-p[0])<.5*p[1] and abs(e/p[1]-1)<.15; bad+=chk and not good; R[k]=(f,e)
        print(f"{k[0]:4s} z{k[1]} m{k[2]} points {n:2d} r {b['r'][0]:.0f}-{b['r'][-1]:.0f} logM200 {b['lm']:.2f} r200 {b['r200']:.0f} | read {f:+.3f} +- {e:.3f} | printed {p[0]:+.3f} +- {p[1]:.3f} | off {(f-p[0])/p[1]:+.2f} printed errors, error ratio {e/p[1]:.2f} {'K1 '+('ok' if good else 'FAIL') if chk else ''}")
    for t in ("red","blue"):
        for m in range(3): print(t,"mass column",m,"read %.3f +- %.3f"%comb([R[t,z,m][0] for z in range(3)],[R[t,z,m][1] for z in range(3)]),"printed %.3f +- %.3f"%comb([PR[t][z][m][0] for z in range(3)],[PR[t][z][m][1] for z in range(3)]))
        print(t,"all: read %.3f +- %.3f"%comb([R[t,z,m][0] for z in range(3) for m in range(3)],[R[t,z,m][1] for z in range(3) for m in range(3)]),"printed bins %.3f +- %.3f"%comb([PR[t][z][m][0] for z in range(3) for m in range(3)],[PR[t][z][m][1] for z in range(3) for m in range(3)]))
    print("K1",("PASS" if bad==0 else f"FAIL ({bad} bins)"))
