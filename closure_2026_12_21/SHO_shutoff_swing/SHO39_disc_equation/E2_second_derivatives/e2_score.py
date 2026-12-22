"""step 5: set A. Terms added to the quasi-linear field at strengths c (at most five values each; FITTED). e2_score.py  -> parts/trials_E2.tsv"""
import sys,os,numpy as np, e2_lib as L, e2_basis as B, s39_try as Y
TAG=""; SM=len(sys.argv)>1 and sys.argv[1]=="smooth"      # extra pull from smoothed surface densities, added as a ratio
def tab(co):
    """co: {(prefactor,number): strength}"""
    def f(x):
        p=os.path.join(B.CA,f"E2basis{TAG}_{x['n']}.npz"); f.bad[x["n"]]=0
        if not os.path.exists(p): f.bad[x["n"]]=len(x["R"]); return x["T"]
        z=np.load(p); g=z["q"].copy(); zx=np.load(p.replace("E2basis","E2smooth")) if SM else z
        for k,c in co.items(): g=g+c*zx["x"][B.B.index(k)]*(z["q"]/zx["q"])
        gN=z["gN"]; from sho23_field import AN; import sho23_solver as S; a=(AN/S.ACC)[None,:,None]; ok=(g>0)&(gN>0); t=np.where(ok,np.log(np.where(ok,g,1)/np.where(ok,S.nu_s(np.maximum(gN,1e-9)/a)*gN,1)),np.nan); bad=~np.isfinite(t).all((0,1)); t[:,:,bad]=x["T"][:,:,bad]; f.bad[x["n"]]=int((bad&Y.C.used(x)).sum()); return t
    f.bad={}; return f
def go(co,**k): nm=("smooth " if SM else "")+"Q"+"".join(f" {c:+g} {p[0]}:{q}" for (p,q),c in co.items()); return Y.score(nm,tab(co),"E2 second derivatives",constants="strength(s) FITTED, pure number" if co else "none",log="E2",procs=1,**k)
if __name__=="__main__":
    if "lp" in sys.argv:
        B.B=[("low","m^2"),("low","m"),("lp","G2")]; tab.__globals__["TAG"]="lp"
        for co in ({("low","m^2"):-1.5},{("low","m^2"):-.5},{("low","m"):-.4},{("lp","G2"):1},{("lp","G2"):.5}): go(co,samples=("clean","beyond"))
        sys.exit()
    if SM:
        for co in ({("deep","D"):.25},{("deep","D"):.5},{("deep","D"):1},{("deep","D"):2},{("deep","D"):-.5},{("deep","m"):.5},{("deep","m"):-.5},{("deep","B"):.25},{("cut","D"):.5},{("cut","D"):1},{("deep","D^2"):1},{("deep","D vacuum"):1},{("deep","m k"):-1},{("deep","D"):2,("deep","m"):1}): go(co,samples=("clean","beyond"))
        sys.exit()
    if "rest" not in sys.argv: go({}); [go({k:c}) for k,cs in ((("deep","D"),(1,2,4)),(("deep","m"),(.5,1,-1)),(("deep","B"),(.5,1))) for c in cs]
    for co in ({("deep","D^2"):2},{("deep","D^2"):-2},{("deep","m k"):-1},{("deep","D vacuum"):2},{("cut","D"):2},{("deep","D"):2,("deep","m"):1},{("deep","D"):-.5},{("deep","D"):.25}): go(co,samples=("clean","beyond"))
