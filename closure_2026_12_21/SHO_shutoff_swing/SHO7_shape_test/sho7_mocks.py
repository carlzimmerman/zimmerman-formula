"""SHO7 mocks (run before the real fit). Usage: sho7_mocks.py [--mutate]"""
import sys, json
from sho7_core import *
from multiprocessing import Pool
CASES={"A_white":(1.0,1.2e-10,0.0),"A_corr":(1.0,1.2e-10,0.7),"B_white":(0.637,9.36e-11,0.0),"B_corr":(0.637,9.36e-11,0.7)}
NM,NB,NBM=100,40,20
def run(c):
    a,a0,ar=CASES[c]; gal,_=load(); P=Pack(gal); rng=np.random.default_rng([7,list(CASES).index(c)]); out=[];cov=[]
    for m in range(NM):
        M=make_mock(P,a,a0,0.06,rng,ar); x,_=best(M); out.append(x)
        if m<NBM:
            b=np.array([best(M,x0=x,w=np.bincount(rng.integers(0,P.N,P.N),minlength=P.N))[0] for _ in range(NB)])
            cov.append([b[:,0].std(),b[:,1].std(),T_R1(b[:,0],b[:,1],"canonical").std()])
    return c,np.array(out),np.array(cov)
if __name__=="__main__":
    mut="--mutate" in sys.argv; p=0.5 if mut else 1.5; fails=0; res={}
    def chk(n,ok):
        global fails; fails+=not ok; print("PASS" if ok else "FAIL",n)
    print("exponent in R1 used for the check:",p)
    with Pool(4) as pool: R=pool.map(run,CASES,chunksize=1)
    for c,o,cov in R:
        a,a0,_=CASES[c]; tr=np.array([a,np.log10(a0),0.06]); mu=o.mean(0); sd=o.std(0,ddof=1); z=(mu-tr)/sd
        print(f"{c}: truth a={a} log a0={tr[1]:.4f}; mean {mu.round(4)}; scatter {sd.round(4)}; bias/sigma {z.round(2)}; bias/MCerr {(z*np.sqrt(NM)).round(1)}")
        T=T_R1(o[:,0],o[:,1],"canonical",p); T0=T_R1(a,np.log10(a0),"canonical",p)
        print(f"   T(canonical): truth {T0:+.4f}, mean {T.mean():+.4f}, scatter {T.std(ddof=1):.4f}; corr(a,log a0) {np.corrcoef(o[:,0],o[:,1])[0,1]:+.2f}; mean bootstrap sigma (a, la0, T) {cov.mean(0).round(4)}; at a edge {int((o[:,0]>1.98).sum()+(o[:,0]<0.07).sum())}")
        chk(f"{c} a and log a0 recovered within 1 sigma",bool(abs(z[0])<1 and abs(z[1])<1))
        res[c]=dict(truth=tr.tolist(),mean=mu.tolist(),sd=sd.tolist(),T_mean=float(T.mean()),T_sd=float(T.std(ddof=1)),T_truth=float(T0),boot_sigma=cov.mean(0).tolist())
        if c[0]=="B":
            chk(f"{c} R1 (true in this mock) recovered: |mean T| < 1 single-mock sigma",bool(abs(T.mean())<T.std()))
            Tw=T_R1(o[:,0],o[:,1],"canonical",0.5); n=abs(Tw.mean())/Tw.std(ddof=1)
            print(f"   wrong exponent 1/2: mean T {Tw.mean():+.4f} = {n:.1f} single-mock sigma, {n*10:.0f} MC errors")
            chk(f"{c} wrong exponent is caught (>2 sigma and >5 MC errors)",bool(n>2 and n*10>5))
    if not mut: json.dump(res,open(os.path.join(HERE,"mocks.json"),"w"),indent=1)
    print("failures:",fails); sys.exit(fails>0)
