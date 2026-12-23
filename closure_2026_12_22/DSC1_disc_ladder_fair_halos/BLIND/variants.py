from lad import *
import sys
S=load_S();P=load_P();A=load_A();GG=load_G()
cat=lambda *x:budget(pd.concat(x,ignore_index=True))
base=cat(S,P,A)
def run(a,foot,n=40,seed=5,stmul=1.0,conc='std',**k):
    a=a.copy()
    if stmul!=1: 
        for c in('ms','b_disc','b_bul'): a[c]*=stmul
    out={};ws=[]
    ML=mk('law',foot)
    for m in MODELS[1:]:
        g,hi,lo,w,rl,rh,L,H,o=ladders(a,ML,mk(m,foot,conc=conc),n=n,seed=seed,**k); out[m]=(round(g,1),w,round(hi,1),round(lo,1)); ws.append(w)
        if m=='count': rt=L.rungs_table(rl)
        out[m+'_rungs']={r:(v['miss'],v['own'],v['z'],v['word']) for r,v in H.rungs_table(rh).items()}
    out['law_rungs']={r:(v['miss'],v['own'],v['z'],v['word']) for r,v in rt.items()}
    out['lane']=lane(ws); return out
def far5(a,foot,m):
    k=set()
    for M in(mk('law',foot),mk(m,foot)):
        F=Fit(a,M);r=F.fit(); z=abs(F.y-F.X@r['th'])/np.sqrt(F.s2+r['sc'][F.idx]**2); k|=set(np.argsort(-z)[:5])
    return a.drop(index=list(k)).reset_index(drop=True)
R={}
def go(tag,a,**k):
    R[tag]={}
    for foot in A0:
        o=run(a,foot,**k); R[tag][foot]=o; print(tag,foot,len(a),{m:o[m][0] for m in MODELS[1:]},[o[m][1] for m in MODELS[1:]].count('LAW NEARER'),o['lane'],flush=True)
def go7(tag,a):
    R[tag]={}
    for foot in A0:
        o={};ws=[]
        for m in MODELS[1:]:
            b=far5(a,foot,m); g,hi,lo,w,*_=ladders(b,mk('law',foot),mk(m,foot),n=40,seed=5); o[m]=(round(g,1),w,round(hi,1),round(lo,1)); ws.append(w)
        o['lane']=lane(ws); R[tag][foot]=o; print(tag,foot,{m:o[m][0] for m in MODELS[1:]},ws.count('LAW NEARER'),o['lane'],flush=True)
clean=lambda x:x[x.name!='AHCJ021623.5+320013'].reset_index(drop=True)
which=sys.argv[1]
f=(lambda x:x) if which=='frozen' else clean
go('base',f(base)); 
P1=load_P(40,80,None);P10=load_P(40,80,10);P11=load_P(dscale=74.6/67.4)
go('v1 all APF1',f(cat(S,P1,A))); go('v2 no giants',f(cat(S,P))); go('v3 speed-picked',f(cat(S,P,A,GG)))
go('v4 x0.8',f(base),stmul=0.8); go('v5 x1.25',f(base),stmul=1.25); go('v6 one scatter',f(base),one_scatter=True)
go7('v7 no far five',f(base)); go('v8 no SPARC',f(cat(P,A))); go('v9 Duffy',f(base),conc='duffy'); go('v10 P 40-80',f(cat(S,P10,A))); go('v11 H0 67.4',f(cat(S,P11,A)))
json.dump(R,open('variants_%s.json'%which,'w'),indent=0,default=float)
