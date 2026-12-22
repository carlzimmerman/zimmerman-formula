"""SHO39: the verdict words of ADDENDUM_A12 (part 1) and ADDENDUM_A13, worked out by the letter from the stored numbers. Fits nothing.
s39_words.py [show]     exit 0 if every word is the one in the tables of RESULT.md, which it reads.   S39_MUTATE=1: broken inputs, must exit 1"""
import json,os,sys
os.chdir(os.path.dirname(os.path.abspath(__file__))); import s39_final as Z, s39_cand as K
MUT=os.environ.get("S39_MUTATE")=="1"; FN=("free","can","alt"); q=lambda a,b:(a*a+b*b)**.5
def fin(s,z,fn,est):
    if MUT and z=="clean": z="inside above 65"                       # broken: edge-on discs in place of the clean ones
    r=json.load(open(f"parts/final_{s}_{Z.TASK.index((z,1,fn))}.json")); return (r["A"],r["err"]) if est=="common" else (r["own"]["mean"],r["own"]["err"])
def col(h,s,fn,est="common"):
    b=s=="B"; k=2 if b else 3
    if h=="H1": a,c=fin(s,"inside above 65",fn,est),fin(s,"inside up to 65",fn,est); return (a[0]-c[0])/q(a[1],c[1])>=k
    if h=="H2": a=fin(s,"clean",fn,est); return abs(a[0])<=2*a[1] and (1-a[0])>=k*a[1]
    if h=="H3": a=fin(s,"beyond",fn,est); return a[0]<=-k*a[1]
    d=json.load(open(f"parts/dip_{s}.json"))[fn]; t=dict(zip(d["node"],zip(d["lnV"],d["err"])))
    if h=="H4": return t[.5][0]<=-k*t[.5][1]
    return all((abs(x)<=.05 or abs(x)<=2*e) and abs(x)<3*e for n,(x,e) in t.items() if n>=.8)
def word(h,fn):
    if not col(h,"B",fn):
        if h=="H2":
            a=fin("B","clean",fn,"common")
            if abs(a[0]-1)<=2*a[1] and a[0]>2*a[1]: return "REVERSED"
        return "NOT CONFIRMED"
    return "CONFIRMED" if col(h,"AB",fn) else "WEAK"
def hyp(h):
    w=word(h,"free"); fr=any(word(h,f)!=w for f in FN[1:]) or (h in("H1","H2","H3") and col(h,"B","free","own")!=col(h,"B","free"))
    a=fin("AB","clean","free","common"); return w+((", SOLID" if .75-a[0]>=3*a[1] else ", SOFT") if h=="H2" and w=="CONFIRMED" else "")+(", FRAGILE" if fr else "")
def cand(s,f,z,la="free"):
    r=json.load(open(f"parts/cand_{s}_{K.TASK.index((f,z,la,.03,False,1))}.json"))
    if MUT and f=="settling cloud": r["over_round"]=-r["over_round"]
    return r
def meets(f,la):
    c=cand("B",f,"clean",la); ok=min(c["over_round"],c["over_action"])>=9
    for z in("clean inside","beyond"):
        r=cand("B",f,z,la); ok&=abs(r["left"][0])<=2*r["left"][1] and abs(r["left_own"]["mean"])<=2*r["left_own"]["err"]
    return ok
def finalist(f):
    if not meets(f,"free"): return "NOT FOUND"
    c=cand("B",f,"clean"); fr=not all(meets(f,l) for l in FN[1:]) or c["round3"]<=0 or c["z_round"]<2
    return "FITS, NOT A THEORY"+(", FRAGILE" if fr else "")
SYS=q(.28,0)**2-.21**2                                                # SHO38 beyond two lengths: total error .28, of which .21 from resampling
def part1(s):
    r=json.load(open(f"parts/part1_{s}.json"))["beyond|0.5|free"]; A,e=r["A"]; t=(e*e+SYS)**.5; Q,eq=r["q"]
    d0,d1=abs(A)/t,abs(A-1)/t
    return "DAMPED" if Q<=1-3*eq and min(d0,d1)<=2 else "NOT DAMPED" if min(d0,d1)>=3 else "UNCLEAR"
GOT={h:hyp(h) for h in("H1","H2","H3","H4","H5")}|{f:finalist(f) for f in K.FIN}|{"part 1, set "+s:part1(s) for s in("A","B","AB")}
def told(k,T):
    """the word RESULT.md gives: the last bold words of the table row"""
    import re
    if k.startswith("part 1"): row=next(l for l in T if l.startswith("| A12 part 1")); m=re.search({"A":r"\| A: ([A-Z ]+) \|","B":r"\| B: ([A-Z ]+) \|","AB":r"A and B: \*\*([A-Z ]+)\*\*"}[k.split()[-1]],row); return m and m.group(1)
    row=[l for l in T if l.startswith("| "+k+(" " if k[0]=="H" and k[1:].isdigit() else ("," if k!="settling cloud" else " (")))]; return re.findall(r"\*\*([^*]+)\*\*",row[0])[-1] if len(row)==1 else None
T=open("RESULT.md").read().splitlines(); WANT={k:told(k,T) for k in GOT}
bad=[k for k in GOT if GOT[k]!=WANT.get(k)]
for k,v in GOT.items(): print(f"{k:20s} {v}"+("   <-- RESULT.md says "+str(WANT.get(k)) if k in bad else ""))
print("all words agree with RESULT.md" if not bad else f"{len(bad)} words differ"); sys.exit(1 if bad else 0)
