"""SHO41, after the opening: decides nothing. python3 -I s41_choices.py PROCS -> s41_choices.out
1 the three choices of the frozen fit that the independent repeat did not make (I1_independent), taken out one by one, for all galaxies together and for the halves of weak and strong pull
2 which split do the data ask for? The round relation and the action's field fitted with all common numbers free separately in the two halves of each of the five frozen splits, and in random halves
3 the split by pull crossed with each of the other four: four groups, each with its own common numbers"""
import os,sys,json,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); sys.dont_write_bytecode=True; import p41_fit as F,p41_run as R; P=F.P
half=lambda a,b:(lambda g:a<=R.low(g)<b); H=[None,half(0,1.45),half(1.45,99)]; Q1=dict(free=F.FREE,pri=dict(q=1e-3),start=dict(q=1-F.Q0),zero=dict(q=1-F.Q0)); N1=dict(F.NOISE,reach=1.)
CASE={"as frozen":({},{}),"ripple factor held at 1":({},Q1),"flow distances as published (H0 75)":(dict(flow=False),{}),"smooth misfit tied over 1 length, not 2":(dict(noise=N1),{}),"first two":(dict(flow=False),Q1),"all three":(dict(flow=False,noise=N1),Q1)}
SP=list(R.SPLIT); PAIR=[(SP[2*i],SP[2*i+1]) for i in range(5)]; NAMES=sorted(g.n for g in P.load("locked"))
def rnd(seed,k): r=np.random.default_rng(900+seed).permutation(len(NAMES)); s={NAMES[i] for i in r[k::2]}; return lambda g:g.n in s
def job(a):
    if a[0]=="case":
        _,c,k,l=a; b,s=CASE[c]; M=F.build("locked",pick=H[k],**b); r=F.solve(M,l,A=None,exact=True,**s); return a,dict(n=M.n,size=r["G"]["A"],err=r["err"]["A"],a0=float(np.exp(r["G"]["la"])*1e10),full=F.solve(M,l,A=1,**s)["F"],round=F.solve(M,"round",A=0,**s)["F"])
    if a[0]=="cross":
        _,p,q,l=a; f,g=R.SPLIT[p],R.SPLIT[q]; M=F.build("locked",pick=lambda x:f(x) and g(x)); r=F.solve(M,l,A=None,exact=True); f=F.solve(M,"round",A=0)["F"]; return a,(M.n,r["G"]["A"],r["err"]["A"],f-F.solve(M,l,A=1)["F"],f)
    _,name,k=a; M=F.build("locked",pick=R.SPLIT[name[k]] if a[0]=="split" else rnd(name,k)); o=dict(n=M.n,round=F.solve(M,"round",A=0)["F"],action=F.solve(M,"action",A=1)["F"])
    if a[0]=="split":
        for l in ("action","settling"): r=F.solve(M,l,A=None,exact=True); o["s"+l]=(r["G"]["A"],r["err"]["A"])
    return a,o
def mean(v): v=np.array(v); w=1/v[:,1]**2; return f"{(v[:,0]*w).sum()/w.sum():+.2f} +- {w.sum()**-.5:.2f}"
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time(); J=[("case",c,k,l) for c in CASE for k in (0,1,2) for l in ("action","settling")]+[("split",p,k) for p in PAIR for k in (0,1)]+[("random",i,k) for i in range(10) for k in (0,1)]+[("cross",p,q,l) for o in PAIR if o!=PAIR[1] for q in o for p in PAIR[1] for l in ("action","settling")]
    with get_context("fork").Pool(int(sys.argv[1])) as p: D=dict(p.imap_unordered(job,J,chunksize=1))
    out=open(os.path.join(HERE,"s41_choices.out"),"w"); w=lambda *a:print(*a,file=out); w("After the opening. Decides nothing. A = size of the action's own disc field, B = of the settling rule; 0 = round relation, 1 = that law. 'Ahead' = gain over the round relation in -2 ln L at full strength.\n\n1. The frozen fit without the choices that the independent repeat did not make")
    for c in CASE:
        d=lambda k,l:D["case",c,k,l]; w(f"{c}: a0 {d(0,'action')['a0']:.2f}; own common numbers for the halves of weak and strong pull improve the round relation by {d(0,'action')['round']-d(1,'action')['round']-d(2,'action')['round']:.1f}")
        for l,t in (("action","A"),("settling","B")): w(f"   {t} one set {d(0,l)['size']:+.2f} +- {d(0,l)['err']:.2f} | weak pull {d(1,l)['size']:+.2f} +- {d(1,l)['err']:.2f}, strong {d(2,l)['size']:+.2f} +- {d(2,l)['err']:.2f}, mean {mean([(d(k,l)['size'],d(k,l)['err']) for k in (1,2)])} | ahead: one set {d(0,l)['round']-d(0,l)['full']:+.1f}, halves {sum(d(k,l)['round']-d(k,l)['full'] for k in (1,2)):+.1f}")
    m=json.load(open(os.path.join(HERE,"parts","run_locked.json")))["law"]; w("\n2. All common numbers free separately in the two halves of a split (7 more numbers: a0 and six for the stars and gas): how much better do the laws fit, in -2 ln L?")
    for p in PAIR: a,b=(D["split",p,k] for k in (0,1)); w(f"{p[0]} | {p[1]}: {a['n']} and {b['n']} galaxies; round relation {m['round']['F']-a['round']-b['round']:+.1f}, action's field {m['action']['F']-a['action']-b['action']:+.1f}, action's field ahead {a['round']+b['round']-a['action']-b['action']:+.1f}; mean A {mean([a['saction'],b['saction']])}, mean B {mean([a['ssettling'],b['ssettling']])}")
    v=np.array([[m[l]["F"]-D["random",i,0][l]-D["random",i,1][l] for l in ("round","action")] for i in range(10)]); w(f"ten random halves: round relation {v[:,0].mean():+.1f} ({v[:,0].min():.1f} to {v[:,0].max():.1f}), action's field {v[:,1].mean():+.1f} ({v[:,1].min():.1f} to {v[:,1].max():.1f})"); w("\n3. The split by pull crossed with each of the others: four groups, each with its own common numbers (21 more). How much better the round relation fits, weighted mean of the four sizes, and how far each law is ahead of the round relation")
    for o in PAIR:
        if o==PAIR[1]: continue
        c={l:[D["cross",p,q,l] for q in o for p in PAIR[1]] for l in ("action","settling")}; w(f"by pull and by '{o[0]}' ({', '.join(str(x[0]) for x in c['action'])} galaxies): round relation {m['round']['F']-sum(x[4] for x in c['action']):+.1f}; A {mean([x[1:3] for x in c['action']])}, action's field {sum(x[3] for x in c['action']):+.1f}; B {mean([x[1:3] for x in c['settling']])}, settling rule {sum(x[3] for x in c['settling']):+.1f}")
    out.close(); print(f"{time.time()-t0:.0f} s")
