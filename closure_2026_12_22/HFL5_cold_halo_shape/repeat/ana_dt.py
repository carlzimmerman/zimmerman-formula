from meas import *; import pickle
R=pickle.load(open("out/D_100.pkl","rb")); n=len(R["x4"]); half=np.random.default_rng(100).random(n)<.5
for q in ("N_can","U_can","B_can"):
  for z in (.7,.5,.3):
    o=[]
    for t in ("","_dt1"):
        d=pickle.load(open(f"out/{q}_100{t}.pkl","rb")); X,g,_=d["snap"][z]; X=X.astype(float); g=g.astype(float); a=A0["can"]
        kw=dict(zip(("rm","mm"),stars_shells(Mb(z)))) if q[0]=="N" else {} if q[0]=="U" else dict(zip(("rm","mm"),B_shells(z,a)),outcut=R3(z),tfac=tt(z))
        f=measure(X,g,d["m"],z,half,**kw); o.append((np.sqrt(np.clip((f[0]*f[1].conj()).real.mean(1),0,None)).round(3),"gal",g.round(1)))
    print(q,z,"dt2",*o[0],"| dt1",*o[1],flush=True)
