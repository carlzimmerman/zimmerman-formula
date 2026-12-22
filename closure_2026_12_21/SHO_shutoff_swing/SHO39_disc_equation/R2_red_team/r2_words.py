"""R2 tables for questions 1 and 4 from parts/sim_*.jsonl"""
import json,glob,os,itertools,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); REAL=dict(A=30.55,B=32.83,X=19.26)
NAME=[("plain","round, no effects"),("pub","round + published effects"),("push","round + effects pushed for the rule"),("pubhet","round + published, noise differs per galaxy"),("pubn2","round + published, noise .11/.99")]+[(f"pub{f}",f"round + published x {f}") for f in (2,3,4,6,9)]+[(f"push{f}",f"round + pushed x {f}") for f in (1.5,2,2.5,3,4,6,9)]+[("pushng","pushed, without the reversed gradient"),("pushnb","pushed, without the one-sided bars"),("pushnn","pushed, without both")]+[(f"target{f}",f"round + aimed mix x {f}") for f in (1,2,3,4)]+[("act","action, no effects"),("actpub","action + published effects"),("actpush","action + pushed effects"),("rule","the rule itself")]
S={}
for f in glob.glob(os.path.join(H,"parts","sim_*.jsonl")): S[os.path.basename(f)[4:-6]]=[q for q in map(json.loads,open(f)) if "g" in q]
bad=sum("fail" in l for f in glob.glob(os.path.join(H,"parts","sim_*.jsonl")) for l in open(f)); print("failed samples:",bad)
print("gain of the frozen rule over the round relation, clean sample: mean (lowest to highest), n, samples at or above the real gain | all three together, of all combinations of the independent sets")
for c,n in NAME:
    if c not in S: continue
    o=f"{n:46s}"; v={s:np.array([q["g"]["rule"] for q in S[c] if q["s"]==s]) for s in "ABX"}; p=1.
    for s in "ABX":
        if len(v[s]): o+=f" | {s} {v[s].mean():+6.1f} ({v[s].min():+.0f} to {v[s].max():+.0f}) sd {v[s].std(ddof=1) if len(v[s])>1 else 0:.0f}, {(v[s]>=REAL[s]).sum()}/{len(v[s])}"; p*=(v[s]>=REAL[s]).mean()
    print(o,f"| all three {p:.3g}; best sum {sum(v[s].max() for s in 'ABX' if len(v[s])):+.0f} (real +83)")
G=json.load(open(os.path.join(H,"parts","parts_gal.json"))); r=np.random.default_rng(5); print("\nper-galaxy gains: real scatter against simulated")
for s in "ABX":
    e=np.array([v[1] for v in G[s]]); sg=r.choice([-1,1],(200000,len(e)))@e; print(f"   {s}: sum {e.sum():+.1f}, scatter per galaxy {e.std(ddof=1):.2f}; random signs: sd {sg.std():.1f}, chance of at least the real gain {(sg>=e.sum()-1e-9).mean():.4f}",end="")
    for c in ("plain","pub","push"):
        if c in S and any(q["s"]==s for q in S[c]): z=[np.std(q["each"],ddof=1) for q in S[c] if q["s"]==s]; m=np.mean([q["g"]["rule"] for q in S[c] if q["s"]==s]); f=e.std(ddof=1)*len(e)**.5; b=(sg+m>=e.sum()).mean(); print(f"; {c}: scatter {np.mean(z):.2f}, chance with that mean and the real scatter {b:.2g}",end="")
    print()
ef=np.concatenate([[v[1] for v in G[s]] for s in "ABX"]); print("   all three, random signs:",(r.choice([-1,1],(200000,len(ef)))@ef>=ef.sum()).mean())
print("\nselection: best of the 12 members on simulated A, then its gain on simulated B; and the best of three finalists on B")
for c in ("plain","pub","push"):
    a={q["k"]:q["g"] for q in S.get(c,[]) if q["s"]=="A" and "m0" in q["g"]}; b={q["k"]:q["g"] for q in S.get(c,[]) if q["s"]=="B" and "m0" in q["g"]}
    if not a or not b: continue
    g=[]; h=[]
    for i,j in itertools.product(a,b): m=max(range(12),key=lambda t:a[i][f"m{t}"]); g.append(b[j][f"m{m}"])
    h=[max(b[j][t] for t in ("rule","round cloud","hollow round cloud")) for j in b]; am=[max(a[i][f"m{t}"] for t in range(12)) for i in a]
    print(f"   {c:6s} best of 12 on A {np.mean(am):+.1f} (max {max(am):+.1f}); chosen member on B {np.mean(g):+.1f} (max {max(g):+.1f}, at or above +32.8: {np.mean(np.array(g)>=32.83):.3f}); best finalist on B {np.mean(h):+.1f} (max {max(h):+.1f}); {len(a)} x {len(b)}")
print("\ncross-check: gain of the action's field over the round relation in the same samples (real: A -62.5, B -27.4, X -0.2), mean (lowest to highest); joint: samples with the rule's gain at or above the real one AND the action at or below the real one")
RA=dict(A=-62.54,B=-27.44,X=-.2)
for c,n in NAME:
    if c in S: print(f"{n:46s}"+"".join(f" | {s} {np.mean(v):+6.1f} ({min(v):+.0f} to {max(v):+.0f}) joint {sum(q['g']['rule']>=REAL[s] and q['g']['action']<=RA[s] for q in S[c] if q['s']==s)}/{len(v)}" for s in "ABX" for v in [[q["g"]["action"] for q in S[c] if q["s"]==s]] if v))
M=[a+" "+b+f" {t:g}" for a in ("phi","s") for b in ("exp","sq") for t in (.01,.02,.04)]; R=[19.3,23.6,9.1,25.1,24.4,-6.7,14.3,27.0,16.9,24.2,31.7,0.]
print("\nthe 12 members on set A: real (s39_settle.out), then simulated means"); print("   ".join(M)); print("real  "," ".join(f"{v:+6.1f}" for v in R))
for c in ("plain","pub","push"):
    a=[[q["g"][f"m{t}"] for t in range(12)] for q in S.get(c,[]) if q["s"]=="A" and "m0" in q["g"]]; print(f"{c:6s}"," ".join(f"{v:+6.1f}" for v in np.mean(a,0)),"chosen:",{M[i]:int((np.argmax(a,1)==i).sum()) for i in set(np.argmax(a,1))})
