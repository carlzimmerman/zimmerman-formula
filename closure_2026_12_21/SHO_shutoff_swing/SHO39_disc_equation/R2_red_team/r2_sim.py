"""R2 question 1 and 4: simulated sets. r2_sim.py run NAME [NAME ...] | print      one line per sample in parts/sim_CASE.jsonl; done samples are skipped"""
import r2_core as Q,json,os,sys,time
from multiprocessing import get_context
O1=Q.ONE; PUSH=[O1[k] for k in ("gas beyond the last point","line of sight through the layer","stars 1.5 x thicker","dispersion 16 to 6 km/s","gradient -.02 (dwarf sign)")]+list(Q.LOW.values())+[Q.RND["warps"],Q.RND["streaming 4.5 %"],Q.RND["gradient scatter .05"]]
# CASE: truth, effects, factor (0 = no beam left in), noise, samples, also the 12 members and 3 finalists
CASE={"plain":("round",(),0,"lane",24,1),"pub":("round",Q.PUB,1,"lane",24,1),"push":("round",PUSH,1,"lane",24,1),"pubhet":("round",Q.PUB,1,"het",16,0),"pubn2":("round",Q.PUB,1,(.11,.99),16,0),
"act":("action",(),0,"lane",16,0),"actpub":("action",Q.PUB,1,"lane",16,0),"actpush":("action",PUSH,1,"lane",16,0),"rule":("rule",(),0,"lane",24,0)}
for f in (1.5,2,2.5,3,4,6,9): CASE[f"push{f:g}"]=("round",PUSH,f,"lane",12,0)
for f in (2,3,4,6,9): CASE[f"pub{f:g}"]=("round",Q.PUB,f,"lane",12,0)
CASE["pushng"]=("round",[e for e in PUSH if e is not O1["gradient -.02 (dwarf sign)"]],1,"lane",16,0); CASE["pushnb"]=("round",[e for e in PUSH if e not in Q.LOW.values()],1,"lane",16,0); CASE["pushnn"]=("round",[e for e in PUSH if e not in Q.LOW.values() and e is not O1["gradient -.02 (dwarf sign)"]],1,"lane",16,0)
TARGET=[O1[k] for k in ("molecular gas 7 %","gas beyond the last point","line of sight through the layer","stars 1.5 x thicker")]+list(Q.LOW.values())+[Q.RND["warps"],Q.RND["streaming 4.5 %"],Q.RND["gradient scatter .05"]]          # chosen after the first table: raise the rule, keep the action down
for f in (1,2,3,4): CASE[f"target{f}"]=("round",TARGET,f,"lane",12,0)
_b={}
def job(a):
    c,s,k=a; t,e,f,nz,_,full=CASE[c]; full=full and s in "AB" and k<=12; b=_b.setdefault(f,Q.halfbeam(f)) if f else None
    try:
        V=Q.speeds(s,t,k,e,f or 1.,b,noise=nz); laws=None if not full else {"rule":Q.RULE,**{n:v for n,v in Q.FIN.items() if n!="settling cloud"},**{"m%d"%i:m for i,m in enumerate(Q.MEM)}}; r=Q.test(s,V,laws=laws)
        o=dict(s=s,k=k,g={n:round(v[0],2) for n,v in r.items() if n not in ("names","p")},each=[round(v,2) for v in r["rule"][1]],p=r["p"])
    except Exception as x: o=dict(s=s,k=k,fail=repr(x))
    return c,o
if __name__=="__main__":
    J=[]
    for c in sys.argv[1:]:
        f=os.path.join(Q.H,"parts",f"sim_{c}.jsonl"); d={(q["s"],q["k"]) for q in map(json.loads,open(f))} if os.path.exists(f) else set(); J+=[(c,s,k) for k in range(1,CASE[c][4]+1) for s in "ABX" if (s,k) not in d]
    t=time.time()
    with get_context("fork").Pool(3) as p:
        for c,o in p.imap_unordered(job,J): open(os.path.join(Q.H,"parts",f"sim_{c}.jsonl"),"a").write(json.dumps(o)+"\n")
    print(len(J),"samples",round(time.time()-t),"s")
