"""SHO15 mocks: recovery of a known a0 by both routes, and the two mutations of PLAN section 10 (--mutate)."""
import json,sys
import numpy as np, sho15_core as c
MUT="--mutate" in sys.argv; raw=c.start(); sel=c.selA(raw); base=c.prepare(raw); N=100
def mock(a0,rng):
    """raw-like galaxies (table units) whose observed speeds come from the law with a0"""
    out=[]
    for x,b in zip(raw,base):
        t=rng.standard_normal(4); y=dict(x)
        gN=np.maximum(b["g"]+0.5*np.exp(.1*c.LN10*t[0])*b["d"]+0.7*np.exp(.1*c.LN10*t[1])*b["b"],1e-6)/b["R"]*c.ACC
        d=np.exp(np.sqrt(np.log1p((x["eD"]/x["D"])**2))*t[2]); i=np.radians(x["inc"]); it=max(i+np.radians(x["einc"])*t[3],0.05)
        V=np.exp(0.5*(c.lng(gN,0,0,np.log(a0),"simple")[0]+np.log(b["R"]*d/c.ACC)))*abs(np.sin(it))/np.sin(i)
        z=rng.standard_normal(len(V))
        for j in range(1,len(z)): z[j]=.7*z[j-1]+np.sqrt(1-.49)*z[j]
        y["V"]=np.maximum(V+z*np.sqrt(x["e"]**2+(.06*V)**2),2.0); out.append(y)
    return out
st=json.load(open("sho15_fit_firstrun.json" if "--planned" in sys.argv else "sho15_fit.json"))["stat"]; REF="obs" if "--planned" in sys.argv else "model"; res={}; fail=0; rng=np.random.default_rng(151)
print("route  truth    mean shift ln a0   MC error   scatter   real stat error   shift/stat   word")
for a0 in (0.9e-10,1.2e-10):
    r=[]
    for _ in range(N):
        g=c.prepare(mock(a0,rng),gas=1/1.33 if MUT else 1.0)
        for x,q in zip(g,raw): x["ecut"]=q["e"]/q["V"]              # same points as the real fit
        r.append([c.fitA(g,sel)-np.log(a0),c.fitB(c.Pack(g),ref=REF)[0]-np.log(a0)])
    r=np.array(r); m,s=r.mean(0),r.std(0,ddof=1); res[str(a0)]=dict(mean=m.tolist(),sd=s.tolist())
    for k,n in enumerate("AB"):
        ok=abs(m[k])<st[k]/3; fail+=not ok
        print(f"  {n}   {a0:.1e}   {m[k]:+.4f}           {s[k]/N**.5:.4f}     {s[k]:.4f}    {st[k]:.4f}            {m[k]/st[k]:+.2f}       {'PASS' if ok else 'FAIL'}")
# wrong density: truth set with the dark-energy density at kappa = 0.5
k=c.kap(np.log(0.5*c.unit("canonical")),"alt" if MUT else "canonical"); d=np.log(k/0.5); ok=abs(d)<min(st)/3; fail+=not ok
print(f"  density: kappa 0.5 set with rho_DE is read back as {k:.4f} (shift {d:+.4f}, limit {min(st)/3:.4f})  {'PASS' if ok else 'FAIL'}")
print("mutation m1 (helium factor dropped) and m2 (critical density)" if MUT else "controls",":",fail,"of 5 tests fail")
if not MUT and REF=="model": json.dump(res,open("sho15_mocks.json","w"))
sys.exit(1 if fail else 0)
