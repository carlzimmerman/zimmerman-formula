"""HFL3, after the fact, decides nothing: with the measured outer light, how flat must whatever else sits around red galaxies be under each law? HFL1's P2 arithmetic.
ROUND: the law's halo has FLAT-A's round signal and no stretch.
Last column: all-red f of law plus rest if the rest is stretched as ordinary cold halos are in simulations (red galaxies, misaligned; Schrabback et al. 2015, arXiv:1507.04301): f_x = 0.195, the value they compare with real red galaxies (their section 5), and 0.285, the raw value for their simulated galaxies, which are too round (4.3.8).
python3 hfl3_rest.py cache/tables3.npz F.json"""
import sys; sys.argv=sys.argv[:3]+["/dev/null"]; import hfl3_predict as P3, json, numpy as np; P1,P2,TP=P3.P1,P3.P2,P3.TP; FJ=json.load(open(P3.FJ)); FF=[FJ[k]["F"] for k in ("10.0-10.5","10.5-11.0","11.0-11.5")]
RF=np.geomspace(1.,900,500); L=np.log(RF); PICK=[0,2,3,6,7]; LAW=["FLAT-A","ROUND","P","S-gauss","S-poisson"]
def T_of(D): w=RF**4*D; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/3; return (4*D-np.gradient(D,L)-12*I/RF**4)/4
def law(z,m,foot,ups,F): 
    g=lambda v: np.concatenate([P1.model("red",z,m,foot,RF,ups=ups,var=v),P2.model("red",z,m,foot,RF,ups=ups,var=v)])[PICK]; hi,lo=(g("base"),g("out0.7")) if F>.7 else (g("out0.7"),g("A")); a,b=(1.,.7) if F>.7 else (.7,.3); return lo+(hi-lo)*(F-b)/(a-b)
for foot in ("canonical","alt"):
    for ups in (1.,1.7):
        R={}
        for z in range(3):
            for m in range(3):
                b=P3.B["red",z,m]; a=b["all"]; ok=(a[:,0]>28)&(a[:,0]<800); c=np.polyfit(np.log(a[ok,0]),np.log(a[ok,3]),4); lo=np.log(31.); s=np.polyval(np.polyder(c),lo); Do=np.exp(np.where(L>lo,np.polyval(c,L),np.polyval(c,lo)+s*(L-lo))); M=law(z,m,foot,ups,FF[m]); r=b["r"]; w=b["ok"]/b["e"]**2
                for l,n in enumerate(LAW):
                    Dl=M[0 if n=="ROUND" else l,1]/RF*1e3; Dx=Do-Dl; Dx=np.where(RF<31,np.maximum(Dx,0),Dx); Tx=np.interp(np.log(r),L,T_of(Dx))*r/1e3; S=np.where(b["ok"],b["s"]-np.interp(np.log(r),L,M[l,0]),0); k=(w*Tx**2).sum(); R[n,z,m]=((w*S*Tx).sum()/k,k**-.5,np.interp(np.log(43.),L,Dl/Do),np.interp(np.log(100.),L,Dl/Do),*(TP.fit(b,np.interp(np.log(r),L,M[l,0])+fx*Tx)[0] for fx in (0.,.195,.285)))
        W=np.array([[1/P3.PR["red"][z][m][1]**2 for m in range(3)] for z in range(3)])
        for n in LAW:
            q=np.array([[R[n,z,m] for m in range(3)] for z in range(3)]); tot=[(W*q[...,4+i]).sum()/W.sum() for i in (1,2)]; print(f"{foot:9s} stars x{ups} {n:9s} law alone f = {(W*q[...,4]).sum()/W.sum():.3f}, its share of the round signal at 43 and 100 kpc/h {np.median(q[...,2]):.2f} {np.median(q[...,3]):.2f} | the rest needs f_x by column "+", ".join("%.2f +- %.2f"%TP.comb(q[:,m,0],q[:,m,1]) for m in range(3))+" | all %.2f +- %.2f"%TP.comb(q[...,0].ravel(),q[...,1].ravel())+" | law plus simulated cold halo %.3f (raw value %.3f)"%tuple(tot))
