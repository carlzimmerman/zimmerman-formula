import sys; sys.argv=["x"]; sys.dont_write_bytecode=True; sys.path.insert(0,"..")
from lhl1_pairs import *
L=load(); K0={"canonical":5.87,"alt":6.07}; r0=score("one",0.)
D0=L["Z"]["D"]
import ast,os
for q,t in ast.literal_eval(os.environ["ROWS"]):
    r=score(q,t)
    print(q,t,{f:(round(least(r,f,'kwh','T')[0],2),round(K0[f]+one(r,f,2.)-one(r0,f,2.),2),round(least(r,f,'kwh','J')[0],2)) for f in FT},"own08/13",[round(r["o"][f,("own",y)]["T"],2) for f in FT for y in (.08,.13)],"none",np.round(r["none"],2),flush=True)
    s=np.array([[at(L["S"][n,k],q,t) for k in WS.SD] for n in WS.DR]); d=D0[:,:,0]+np.log(L["S0"][:,:,0])-np.log(s)
    print("   ln DESI/sim main row: published",d[0,0].round(3),"mean13",d[0].mean(0).round(3),"err",D0[0,0,1].round(3), "rows",d[:,:,:].mean(1).round(2).tolist())
r=score("main",1.56)
for f in FT: print(f,"per stiffness kwh main sky: S,T,J",{c[1]:(round(x["S"],2),round(x["T"],2),round(x["J"],2)) for (g,c),x in r["o"].items() if g==f and c[0]=="kwh"}, "C",{m:v for (g,m),v in L["C"].items() if g==f})
R=json.load(open(EXT+"/lhl1/sky_0_0.json")) if 0 else None
# clock-predicted slowing in ring 1..4
for f in FT:
  for c in (("kwh",5.),("one",2.),("own",.08)):
    print(f,c,"ln slowed", (np.log(at(L["M"][f,"main",c,1.],"main",1.56))-np.log(at(L["M"]["canonical","main",("none",0),1.],"main",1.56)))[0].round(3))
