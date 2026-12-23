import sys; sys.argv=["x"]; sys.dont_write_bytecode=True; sys.path.insert(0,"..")
from lhl1_simba import *; import lhl1_simba as Z
U=um(); S,nh,vs=simba(); nu=len(np.load(EXT+"/lhl1/um_cen.npz")["lm"]); 
for c in "PA":
    ks,ku=cls(S,c),cls(U,c); e=berr(S,ks); y,n=data(S,ks); b=np.digitize(U["x"][ku],XB)-1; o=U["orp"][ku]; w=np.where(o,QS["main"](U["d"][ku]),1.)
    m=model(U,ku,"main"); print("=====",c); 
    for u,nm in ((slice(None),"all bins"),(slice(1,None),"no 1"),(slice(2,None),"no 1,2"),(slice(0,2),"only 1,2"),(slice(0,1),"only 1")): print(nm,fit(y,m,e,u))
    print("chi2 at t=0,1,1.5,2:",[round(float((lambda d,w:((w*(d-(w*d).sum()/(w.sum()+400))**2).sum()+400*((w*d).sum()/(w.sum()+400))**2))(y-m[:,j],1/e**2)),1) for j in [50,150,200,250]])
    # drop lost altogether (Simba's survivors against UM's galaxies with halos)
    oth=.5*np.log(np.bincount(b[~o],U["u2"][ku][~o],4)/np.bincount(b[~o],minlength=4)); print("Simba/UM others",np.exp(y-oth).round(3),"+-",e.round(3))
    # survivor bias: missing satellites per central, UM q main less Simba, taken at recipe speed
    nS=n/nh; nU=np.bincount(b,w,4)/nu; nO=np.bincount(b[~o],minlength=4)/nu; lo=np.bincount(b[o],U["u2"][ku][o],4)/np.bincount(b[o],minlength=4)
    for q in ("main","one"):
        nQ=np.bincount(b,np.where(o,QS[q](U["d"][ku]),1.),4)/nu; miss=np.maximum(nQ-nS,0); print(q,"missing share of Simba+missing",(miss/(nS+miss)).round(2))
        for fr,sp in ((1.,1.),(.5,1.),(1.,1.5**2),(1.,.8**2)):
            s2=(np.exp(2*y)*nS+fr*miss*lo*sp)/(nS+fr*miss); print("   fraction of missing at speed %.2f of recipe: %.1f ->"%(sp**.5,fr), "s",np.sqrt(s2).round(3),"t,K,chi2",tuple(np.round(fit(.5*np.log(s2),model(U,ku,q),e),2)))
    # inner two bins only missing? distribution of |v|/Vc
    v=np.sqrt(3*S["u2"][ks]); bs=np.digitize(S["x"][ks],XB)-1; vu=np.sqrt(3*U["u2"][ku])
    for i in range(4): print("bin",i,"Simba |v|/Vc pct 10 25 50 75 90",np.percentile(v[bs==i],[10,25,50,75,90]).round(2),"UM others",np.percentile(vu[~o&(b==i)],[10,25,50,75,90]).round(2),"lost",np.percentile(vu[o&(b==i)],[10,25,50,75,90]).round(2))
    # medians based fit
    med=lambda x:np.median(x)
    # bootstrapped by host
    # mass split satellite
    for lo_,hi_ in ((9.95,10.2),(10.2,10.6),(10.6,10.9),(10.9,12.5)):
        k1=ks&(S["ls"]>=lo_)&(S["ls"]<hi_); k2=ku&(U["ls"]>=lo_)&(U["ls"]<hi_); 
        if k1.sum()<40 or k2.sum()<200: continue
        y1,n1=data(S,k1); print("sat mass",lo_,hi_,n1.astype(int),"t,K,chi2",np.round(fit(y1,model(U,k2,"main"),berr(S,k1)),2))
