"""SHO23 blind mocks. make: draws hidden a0, solves the non-linear equation directly for every galaxy, writes speeds and a sealed file. analyse (or MUTATE): fits the speeds.
open (or MUTATE open): compares with the sealed values. Usage: sho23_mocks.py [MUTATE] make|analyse|open"""
import sys,os,json,hashlib
import numpy as np
MUT="MUTATE" in sys.argv[1:2]; step=sys.argv[-1]; NM=12; SEAL="sho23_sealed.json"; SP="sho23_mock_speeds.npz"
def gen(j):
    import sho23_field as F, sho23_solver as S
    c=F.c; i,x,b,a0s,seed=j; rng=np.random.default_rng([seed,i]); m=F.Model(x); out=[]
    for a0 in a0s:
        for _ in range(NM):
            t=rng.standard_normal(4); U=.5*np.exp(.1*c.LN10*t[0]); B=.7*np.exp(.1*c.LN10*t[1]); M=m.Mg+U*m.Md+B*m.Mb; a=a0/S.ACC
            m.P,res,_=m.g.aqual(M,a,P=m.P); gx=m.g.gplane(m.P,x["R"]); gs=m.gc[0]+U*m.gc[1]+B*m.gc[2]; ok=(gx>0)&(gs>0)
            T=np.where(ok,np.log(np.where(ok,gx,1)/np.where(ok,S.nu_s(np.maximum(gs,1e-9)/a)*gs,1)),0)
            gN=np.maximum(b["g"]+U*b["d"]+B*b["b"],1e-6)/b["R"]*c.ACC; d=np.exp(np.sqrt(np.log1p((x["eD"]/x["D"])**2))*t[2]); i0=np.radians(x["inc"]); it=max(i0+np.radians(x["einc"])*t[3],.05)
            V=np.sqrt(gN*S.nu_s(gN/a0)*np.exp(T)*b["R"]*d/c.ACC)*abs(np.sin(it))/np.sin(i0); z=rng.standard_normal(len(V))
            for k in range(1,len(z)): z[k]=.7*z[k-1]+np.sqrt(1-.49)*z[k]
            out.append(np.maximum(V+z*np.sqrt(x["e"]**2+(.06*V)**2),2.0))
    return x["name"],np.array(out,np.float32)
if __name__=="__main__":
    if step=="make":
        import sho23_field as F
        from multiprocessing import Pool
        r=np.random.default_rng(int.from_bytes(os.urandom(8),"big")); a0s=np.exp(r.uniform(np.log(.75e-10),np.log(1.5e-10),3)).tolist(); seed=int(r.integers(1<<31))
        json.dump(dict(a0=a0s,seed=seed),open(SEAL,"w")); print("sealed file sha256",hashlib.sha256(open(SEAL,"rb").read()).hexdigest(),flush=True)
        u=F.used(F.rows()); b=F.c.prepare(u)
        with Pool(3) as p: o=dict(p.imap_unordered(gen,[(i,x,b[i],a0s,seed) for i,x in enumerate(u)]))
        np.savez_compressed(SP,**o); print("speeds written for",len(o),"galaxies"); sys.exit(0)
    import sho23_core as K
    res="sho23_mock_fits"+("_MUTATE" if MUT else "")+".json"
    if step=="analyse":
        raw=K.load(); Z=np.load(SP); sel=K.selA(raw); kinds=[("m1 round relation",dict(field="round")),("m2 no helium",dict(gas=1/1.33))] if MUT else [("analysis",{})]; R={n:[] for n,_ in kinds}
        for k in range(3*NM):
            m=[dict(x,V=Z[x["name"]][k].astype(float)) for x in raw]
            for n,kw in kinds:
                g=K.prepare(m,**kw)
                for y,x in zip(g,raw): y["ecut"]=x["e"]/x["V"]
                R[n].append([float(K.fitA(g,sel)),float(K.fitB(K.Pack(g))[0])])
        json.dump(R,open(res,"w")); print("fitted",{n:len(v) for n,v in R.items()}); sys.exit(0)
    s=open(SEAL,"rb").read(); print("sealed file sha256",hashlib.sha256(s).hexdigest()); a0=np.log(json.loads(s)["a0"]); R=json.load(open(res)); st=json.load(open("sho23_fit.json"))["stat"]; fail=0
    for n,v in R.items():
        d=np.array(v).reshape(3,NM,2)-a0[:,None,None]; print(n)
        for i in range(3): print(f"  hidden a0 {np.exp(a0[i]):.3e}: mean shift of ln a0  A {d[i,:,0].mean():+.4f}  B {d[i,:,1].mean():+.4f}")
        for r,t in enumerate("AB"):
            q=d[...,r]; m=q.mean(); ok=abs(m)<st[r]/3; fail+=not ok
            print(f"  {t}: pooled shift {m:+.4f} +- {q.std(ddof=1)/q.size**.5:.4f}, scatter {q.std(ddof=1):.4f}, real statistical error {st[r]:.4f}, ratio {m/st[r]:+.2f} (limit 0.33)  {'PASS' if ok else 'FAIL'}")
    print(fail,"fail"); sys.exit(1 if fail else 0)
