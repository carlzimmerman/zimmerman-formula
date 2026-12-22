"""The coordinator's own check of lane BRC4's biggest doubt: T2 (lens3.py's law code) with simulated surroundings inside the balls. Halos cut at R200. The surroundings' mass is the record's (NWT31R, step3lib.env3, isolated as Li et al.); no law code of BRC4 used. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"""
import sys,os,io,contextlib; Q=os.path.dirname(os.path.abspath(__file__)); REP=os.path.abspath(os.path.join(Q,"..","..",".."))+"/"; __file__=os.path.join(Q,"lens3.py"); s_=open(__file__).read(); exec(compile(s_[:s_.index('if __name__')],"lens3","exec"),globals())
NWT=[d for d in (REP+"closure_2026_12_21/NWT_new_ways_to_a_theory",REP+"closure_2026_12_22/NWT_new_ways_to_a_theory") if os.path.isdir(d+"/NWT31R_blind_review")][0]; sys.path.insert(0,NWT+"/NWT31R_blind_review")
with contextlib.redirect_stdout(io.StringIO()): import step3lib as L
def tabE(foot,sig,env,on=True):
    o=[]; ci=lambda s_,x: np.interp(np.log(x),np.log(s_[0]),np.cumsum(s_[1])-s_[1]/2,left=0)
    for lg in LGG:
        Mb=10**lg; sh=shells(m200(Mb),.3); rg=np.geomspace(.01,1,14)*sh[0][-1]; c=GK*ci(sh,rg)/rg**2
        e=np.geomspace(.3*sh[0][-1],4e4,81); E=env*np.asarray(L.env3("li",L.star(lg),e)); es=(np.sqrt(e[1:]*e[:-1]),np.diff(E)) 
        def full(h): a=np.concatenate([h[0],es[0]]); m=np.concatenate([h[1],es[1]]); k=np.argsort(a); return a[k],m[k]
        F_=full(sh) if env else sh; y=GK*Mb/rg**2+c+(T2(Mb,F_,foot,sig,rg) if on else 0); s2=answered(sh,rg,answer(y,c)); G2=full(s2) if env else s2
        o.append((GK*(Mb+ci(s2,RL)+(np.interp(np.log(RL),np.log(e),E,left=0) if env else 0))/RL**2+(T2(Mb,G2,foot,sig,RL) if on else 0))*RL**2/GK/Mb)
    return np.array(o)
for foot in FEET:
    print("[%-9s] Li et al.: "%foot+" | ".join("%s, surroundings x %g: %.1f"%(n,v,li(tabE(foot,sg or .05,v,bool(sg)))[0]) for n,sg in (("no law",0),("sigma 0.05",.05),("sigma 0.02",.02)) for v in (0.,.25,1.)),"| KRR alone at x 0: %.1f"%krr(tabE(foot,.05,0.),foot),flush=True)
