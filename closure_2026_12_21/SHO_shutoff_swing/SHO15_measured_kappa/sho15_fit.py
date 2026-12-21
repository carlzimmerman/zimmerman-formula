"""SHO15: both routes, bootstrap, every item of PLAN section 7, beside-list, H0 powers. Writes sho15_fit.json."""
import json,io,zipfile,sys
import numpy as np, sho15_core as c
raw=c.start(); base=c.prepare(raw); sel=c.selA(raw); R={}
def AB(emaxB=0.10,mA="base",mB="f",selA=None,**kw):
    g=c.prepare(raw,**kw); return [float(c.fitA(g,selA or sel,mA)), float(c.fitB(c.Pack(g,emaxB),mB)[0])]
# agreement with SHO7's likelihood code at one common setting
sys.path.insert(0,c.HERE+"/../SHO7_shape_test"); import sho7_core as s7
P7=s7.Pack(s7.load()[0]); L7=P7.m2lnL(s7.table("F1",1.0),np.log10(1.1e-10),P7.sig("f",.05)).sum()
P=c.Pack(c.prepare(raw,H0=73.0,law="usual")); R["sho7_check"]=[float(P.m2(np.log(1.1e-10),P.sig("f",.05)).sum()),float(L7)]
R["base"]=AB(); P=c.Pack(base); R["base_B_planned_weights"]=float(c.fitB(P,ref="obs")[0]); R["fB"]=float(c.fitB(P)[1])   # P.Vf now holds the fitted speeds
# ---- bootstrap with one common draw of galaxies
LA_,nmA,D,S2=c.gridA(base,sel,full=True)
T=LA_.sum(0); j=np.unravel_index(np.argmin(T),T.shape)[1]; R["s_int_A"]=float(c.SI[j]); R["nA"]=[len(nmA),int(sum(sel[n].sum() for n in nmA))]; R["nB"]=[P.N,len(P.R)]
f=np.linspace(0.02,0.10,17); la=np.log(10)*np.linspace(-10.5,-9.6,46)
GB=np.array([[P.m2(a,P.sig("f",q)) for q in f] for a in la]).transpose(2,0,1)
R["gridB"]=float(c.peak(GB.sum(0),la))
names=sorted(set(P.names)|set(nmA)); iA=[names.index(n) for n in nmA]; iB=[names.index(n) for n in P.names]
rng=np.random.default_rng(15); B=[]
for _ in range(2000):
    w=np.bincount(rng.integers(0,len(names),len(names)),minlength=len(names)).astype(float)
    B.append([c.peak(np.tensordot(w[iA],LA_,1),c.LA),c.peak(np.tensordot(w[iB],GB,1),la)])
B=np.array(B); q=np.percentile(B,[2.5,16,50,84,97.5],axis=0); R["boot_pct"]=q.tolist(); R["stat"]=((q[3]-q[1])/2).tolist(); R["corr"]=float(np.corrcoef(B.T)[0,1])
np.savez_compressed("bootstrap.npz",lna0=B.astype(np.float32))
R["per_galaxy_A"]=[[n,int(sel[n].sum())] for n in nmA]
# ---- systematics: list of (label, how, [runs])
b=np.array(R["base"]); sy={}
def two(l,a,b2): sy[l]=dict(kind="half",v=((np.array(a)-np.array(b2))/2).tolist(),runs=[a,b2])
def one(l,a): sy[l]=dict(kind="full",v=(np.array(a)-b).tolist(),runs=[a])
two("stellar mass-to-light x1.2/x0.8",AB(stars=1.2),AB(stars=0.8))
one("helium and metals 1.38",AB(gas=1.38/1.33))
two("gas flux scale x1.07/x0.93",AB(gas=1.07),AB(gas=0.93))
one("molecular gas 7% of stars",AB(stars=1.07))
two("distance scale x1.03/x0.97",AB(dist=1.03),AB(dist=0.97))
two("inclination +-1/3 quoted error",AB(incshift=1/3),AB(incshift=-1/3))
one("pressure support 8 km/s",AB(sigma=8.0))
e1=[AB(mA="equal",mB="abs5"),AB(mA="median",mB="none")]; s=np.array(e1)-b; sy["error model"]=dict(kind="larger",v=[float(s[np.argmax(abs(s[:,k])),k]) for k in (0,1)],runs=e1)
one("quality cut",AB(emaxB=0.20,selA=c.selA(raw,emax=0.10)))
one("law shape (usual relation)",AB(law="usual"))
one("disc geometry",AB(geo=True))
one("external field 0.03 a0",AB(e_ext=0.03))
R["sys"]=sy
R["all_onesided"]=AB(gas=1.38/1.33,stars=1.07,sigma=8.0,geo=True,e_ext=0.03)
# ---- beside
X={}
sub=lambda F,**k:{x["name"]:v for x in raw for v in [c.selA(raw,**k).get(x["name"])] if v is not None and F(x)}
for l,m in (("ladder distances",(2,3,5)),("Hubble-flow distances",(1,)),("Ursa Major",(4,))):
    F=lambda x:x["fD"] in m; s=sub(F); X[l]=[float(c.fitA(base,s)) if len(s)>3 else None,float(c.fitB(c.Pack(base,sub=F))[0]),len(s),c.Pack(base,sub=F).N]
X["quality 1 only"]=[float(c.fitA(base,sub(lambda x:x["Q"]==1))),float(c.fitB(c.Pack(base,Qmax=1))[0]),len(sub(lambda x:x["Q"]==1)),c.Pack(base,Qmax=1).N]
F=lambda x:x["b"].max()==0; X["no bulges"]=[float(c.fitA(base,sub(F))),float(c.fitB(c.Pack(base,sub=F))[0]),len(sub(F)),c.Pack(base,sub=F).N]
for l,k in (("A: gas share 0.5",dict(fgas=.5)),("A: gas share 0.7",dict(fgas=.7)),("A: gN < 2e-11",dict(gmax=2e-11)),("A: all radii",dict(rin=0))):
    s=c.selA(raw,**k); X[l]=[float(c.fitA(base,s)),None,len(s),0]
X["table distances (flow at H0=73)"]=AB(H0=73.0)+[len(nmA),P.N]
# free mass-to-light centre (route B)
u=np.linspace(0.7,1.6,10); r=[]
for z in u:
    p=c.Pack(c.prepare(raw,stars=z)); x=c.fitB(p); r.append([z,float(x[0]),float(p.m2(x[0],p.sig("f",x[1])).sum())])
i=int(np.argmin([z[2] for z in r])); X["B: free mass-to-light centre, 0.5 x %.2f"%r[i][0]]=[None,r[i][1],0,P.N]; R["ML_scan"]=r
# LITTLE THINGS curves in place of SPARC's (route A)
Z=zipfile.ZipFile(c.ROOT+"/campaign_fresh_gravity/CFG449_a0_rung_iorio_edd/data/iorio17_finalrot.zip"); lt=[]; r2=[]
for x in raw:
    z={"DDO154":"ddo154","DDO168":"ddo168","NGC2366":"ngc2366","UGCA444":"wlm"}.get(x["name"]); y=dict(x)
    if z and x["name"] in sel:
        t=np.loadtxt(io.StringIO(Z.read(f"finalrot/{z}_onlinetab.txt").decode()),comments="#"); a=x["R"]/(x["D"]*1e3)*206265
        y["V"]=np.interp(a,t[:,0],t[:,6]); y["e"]=np.where((a>=t[0,0])&(a<=t[-1,0]),np.interp(a,t[:,0],t[:,7]),0.0); lt.append(x["name"])
    r2.append(y)
g2=c.prepare(r2); s2={n:k&(next(x for x in g2 if x["name"]==n)["e"]>0) for n,k in sel.items()}; s2={n:k for n,k in s2.items() if k.sum()>0}
X["A: LITTLE THINGS curves for "+", ".join(lt)]=[float(c.fitA(g2,s2)),None,len(s2),0]
L={n:sel[n] for n in lt}; L2={n:s2[n] for n in lt if n in s2}; X["A: those galaxies alone, SPARC curves"]=[float(c.fitA(base,L)),None,len(L),0]; X["A: those galaxies alone, LITTLE THINGS curves"]=[float(c.fitA(g2,L2)),None,len(L2),0]
R["beside"]=X
# ---- H0 powers
W={}
for l,F in (("all",lambda x:True),("flow",lambda x:x["fD"]==1),("ladder",lambda x:x["fD"] in (2,3,5))):
    s=sub(F); v=[]
    for H in (65.0,70.0):
        g=c.prepare(raw,H0=H); v.append(np.array([c.fitA(g,s),c.fitB(c.Pack(g,sub=F))[0]])-np.log(c.unit("canonical",H)))
    W[l]=((v[1]-v[0])/np.log(70/65)).tolist()
R["H0_power"]=W; R["base_H0_73"]=AB(H0=73.0)
json.dump(R,open("sho15_fit.json","w"),indent=1)
print("fits done")
