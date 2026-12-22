"""HFL5: what the galaxy's own light and the law's stretched halo add, bin by bin, with HFL3's inputs. python3 -B hfl5_law.py -> hfl5_law.json
f_in: the action's field cut off at R_3 of the bin's mean mass. For A = -S2 + 6 r^-4 Q, Q = Int_0^r r'^3 S2 dr': Q = r^6 Int_r^inf A r'^-3 dr'; with S2 = 0 beyond R_3, A stays as it is inside and is 6 Q(R_3)/r^4 outside. (Cut in projection; the ball cut in space has a little less.)
a, b: law without an edge plus a rest of stretch f_x gives a + b f_x (hfl3_rest.py's arithmetic)."""
import os,sys,json; sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); D3=os.path.join(HERE,"..","HFL3_outer_light_shape"); sys.path[:0]=[D3,os.path.join(HERE,"..","..","closure_2026_11_29","RGE1_euclid_lens_rows_adopted_rule")]
sys.argv=["x",os.path.join(D3,"cache/tables3.npz"),os.path.join(D3,"F.json"),"/dev/null"]; import numpy as np, hfl3_predict as P3, rge1_layout as LY; P1,TP=P3.P1,P3.TP
FJ=json.load(open(os.path.join(D3,"F.json"))); K=("10.0-10.5","10.5-11.0","11.0-11.5"); RF=np.geomspace(1.,900,500); L=np.log(RF); KPC=3.0856775814913673e19
def T_of(D): w=RF**4*D; I=np.concatenate([[0],np.cumsum(.5*(w[1:]+w[:-1])*np.diff(L))])+w[0]/3; return (4*D-np.gradient(D,L)-12*I/RF**4)/4
def law(z,m,foot,F):
    g=lambda v:P1.model("red",z,m,foot,RF,var=v); hi,lo=(g("base"),g("out0.7")) if F>.7 else (g("out0.7"),g("A")); a,b=(1.,.7) if F>.7 else (.7,.3); return lo+(hi-lo)*(F-b)/(a-b)
def cut(rS,R3):
    A=4*rS/RF; h=A*RF**-2.; tail=-h[-1]/((np.log(h[-1])-np.log(h[-40]))/(L[-1]-L[-40])); q=np.concatenate([np.cumsum((.5*(h[1:]+h[:-1])*np.diff(L))[::-1])[::-1],[0]])+tail; Q3=np.exp(np.interp(np.log(R3),L,np.log(RF**6*q))); return np.where(RF<=R3,A,6*Q3/RF**4)*RF/4
O={}
for foot in ("canonical","alt"):
    for z in range(3):
        for m in range(3):
            b=P3.B["red",z,m]; r=b["r"]; lm,w=P1.hist("red",z,m); mean=float(np.log10((w*10**lm).sum())); Y=LY.layout(foot,mean,(.3,.5,.7)[z]); R3=Y["xset"]*Y["rM"]/KPC*.67; o={"lgMb":mean,"R3_kpc_h":R3}; g=lambda s:float(TP.fit(b,np.interp(np.log(r),L,s))[0])
            for n in ("F","lo","hi"): M=law(z,m,foot,FJ[K[m]][n]); o["f_in_"+n]=g(cut(M[0,0],R3)); o["a_"+n]=g(M[0,0])
            M=law(z,m,foot,FJ[K[m]]["F"]); o["a_round"]=g(M[2,0]); a=b["all"]; ok=(a[:,0]>28)&(a[:,0]<800); c=np.polyfit(np.log(a[ok,0]),np.log(a[ok,3]),4); lo=np.log(31.); s=np.polyval(np.polyder(c),lo); Do=np.exp(np.where(L>lo,np.polyval(c,L),np.polyval(c,lo)+s*(L-lo))); Dx=Do-M[0,1]/RF*1e3; Dx=np.where(RF<31,np.maximum(Dx,0),Dx); o["b"]=g(T_of(Dx)*RF/1e3); O[f"{foot}|{z}|{m}"]=o; print(foot,z,m,{k:round(v,4) for k,v in o.items()},flush=True)
json.dump(O,open(os.path.join(HERE,"hfl5_law.json"),"w"),indent=0)
W=np.array([1/TP.PR["red"][z][m][1]**2 for z in range(3) for m in range(3)])
for foot in ("canonical","alt"):
    v=lambda k:np.array([O[f"{foot}|{z}|{m}"][k] for z in range(3) for m in range(3)]); av=lambda x:(W*x).sum()/W.sum(); print(foot,"all red: law without an edge %.3f (HFL3 printed 0.047 / 0.051), plus a rest of 0.195: %.3f (0.110 / 0.105); cut off at R_3: %.4f [%.4f, %.4f]"%(av(v("a_F")),av(v("a_F")+.195*v("b")),av(v("f_in_F")),av(v("f_in_lo")),av(v("f_in_hi"))))
