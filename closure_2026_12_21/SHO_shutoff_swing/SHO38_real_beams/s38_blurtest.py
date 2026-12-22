"""SHO38: checks of the blurring matrix. 1: derivative against finite differences; 2: affine expansion against the exact reading of curves with A = 0 and A = 1; 3: against random clouds; 4: ring average against major axis."""
import sys,numpy as np,s38_core as C,s38_mocks as M
bad=0; mut="MUTATE" in sys.argv; rng=np.random.default_rng(5); names=["NGC2403","DDO154","NGC3198","UGC04499","NGC4157","F583-1","NGC7331","UGC00128","IC2574","NGC4013"]; px=M.proxy()
def ok(t,c): 
    global bad; bad+=not c; print("PASS" if c else "FAIL",t)
D={h:[] for h in ("mean","peak","envelope")}; E={h:[] for h in D}; F={h:[] for h in D}; Q={h:[] for h in D}; S={h:[] for h in D}
for nm in names:
    x=C.NAME[nm]; k=C.used(x); R=x["R"][k]*206.265/x["D"]; v0=C.neutral(x,k); bm=px[nm]["beam"][0]
    for h in D:
        B,c=C.blur(R,x["inc"],bm,x["gas"][k],h,v0)
        if mut: B=2*np.eye(len(R))-B; c=-c
        f0=B@v0+c
        for i in rng.choice(len(R),min(3,len(R)),replace=False):
            e=np.zeros(len(R)); e[i]=.01*v0[i]; d=(C.blur(R,x["inc"],bm,x["gas"][k],h,v0,vv=v0+e)-C.blur(R,x["inc"],bm,x["gas"][k],h,v0,vv=v0-e))/(2*e[i]); D[h].append(abs(d-B[:,i]).max())
        g=C.G(x,k=k)
        for A in (0.,1.):
            v=g.true(np.zeros(4),A,C.L0)[0]; q=C.blur(R,x["inc"],bm,x["gas"][k],h,v); ex=q[0]@v+q[1]; E[h].append(np.log((B@v+c)/ex)); S[h].append(np.log(ex/v))
            z=np.mean([M.clouds(x,k,v,dict(beam=np.full(len(x["R"]),bm),how=np.full(len(x["R"]),h),opt=np.zeros(len(x["R"]),bool),scale=np.ones(len(x["R"]))),np.random.default_rng(j),n=20000) for j in range(3)],0); F[h].append(np.log((B@v+c)/z))
            if A==0: r=C.blur(R,x["inc"],bm,x["gas"][k],h,v,az=(0.,25.,45.)); Q[h].append(np.log((r[0]@v+r[1])/ex))
for h in D:
    e,f,s,q=[np.concatenate(u[h]) for u in (E,F,S,Q)]; inn=s<np.quantile(s,.25)
    print(f"{h:9s} blurring lowers the inner quarter of points by median {100*np.median(s[inn]):+.1f} %; ring average minus major axis median {100*np.median(q):+.2f} %, inner quarter of points {100*np.mean(np.sort(q)[:len(q)//4]):+.1f} %")
    ok(f"{h}: derivative against finite differences, median of largest difference {np.median(D[h]):.4f}",np.median(D[h])<.02)
    ok(f"{h}: expansion against exact reading at A = 0 and 1, rms {100*np.sqrt(np.mean(e**2)):.2f} %, largest {100*abs(e).max():.1f} %",np.sqrt(np.mean(e**2))<.012)
    ok(f"{h}: against random clouds, mean {100*np.mean(f):+.2f} %, rms {100*np.sqrt(np.mean(f**2)):.2f} %",abs(np.mean(f))<.006 and np.sqrt(np.mean(f**2))<.025)
print("failures",bad); sys.exit(bad>0)
