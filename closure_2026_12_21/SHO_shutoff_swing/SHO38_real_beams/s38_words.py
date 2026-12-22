"""SHO38: total errors and words by the rules of ADDENDUM_A11. s38_words.py real | mock:N"""
import sys,json,numpy as np
src=sys.argv[1]; P=lambda p:json.load(open(f"parts/{src.replace(':','')}_{p}.json")); est=P("est"); L={}; Y={}
for i in range(4): L.update(P(f"lead{i}")); Y.update(P(f"sys{i}"))
MODE=("a0 free","canonical a0","alt a0"); SAM=list(L)
def items(z,i,lead):
    y=Y[z]; q=L[z] if lead else y; m=(L[z]["A"] if lead else y["main"])[i]; f=lambda k:q[k][i]; s=lambda k:y[k][i]; M=y["main"][i]; hr=lambda *v:(max(v)-min(v))/2; d=abs(L[z]["A"][i]-est[z]["A"][i])
    return {"corrected curves blurred at half strength":abs(f("C half")-m),"beam +- 20 % (uncorrected)":abs(f("U x1.2")-f("U x0.8"))/2,"other ways of reading (uncorrected)":hr(m,f("U mean"),f("U peak"),f("U envelope")),"class X put back":abs(f("X back")-m),
        "mass-to-light gradient +- 0.025":abs(s("gradient high")-s("gradient low"))/2,"quasi-linear equation":abs(s("quasi-linear equation")-M),"star thickness":abs(s("stars thicker")-s("stars thinner"))/2,"gas thickness":abs(s("gas thicker")-s("gas thinner"))/2,"pressure support":abs(s("pressure support")-M),"molecular gas":abs(s("molecular gas")-M),"law shape":abs(s("law shape")-M),
        "noise model":hr(M,s("noise r 0.90"),s("noise f 0.10"),s("noise f 0.20")),"estimators differ":d/2 if d>.15 else 0.}
R={}
for z in SAM:
    for i in range(3):
        for e,b in (("lead",L[z]),("SHO37",est[z])): t=items(z,i,e=="lead"); R[z,i,e]=(b["A"][i],b["e"][i],float(np.sqrt(b["e"][i]**2+sum(v*v for v in t.values()))))
print("sample, estimator: A +- resampling (total error) [distance from 0, from 1 in total errors] for "+", ".join(MODE))
for z in SAM:
    for e in ("SHO37","lead"): print(f"{z:18s} {e:6s} n {est[z]['n']:3d} pts {est[z]['points']:4d}  "+"  ".join(f"{a:+.2f} +- {b:.2f} ({t:.2f}) [{a/t:+.1f}, {(a-1)/t:+.1f}]" for a,b,t in (R[z,i,e] for i in range(3))))
def word(i):
    d=lambda z,h:[abs(R[z,i,e][0]-h)/R[z,i,e][2] for e in ("SHO37","lead")]; W="whole"; S="S and C alone"; I,O="inside 2 lengths","beyond 2 lengths"
    for z in (W,I,O):
        if min(d(z,0)+d(z,1))>=3: return "NEITHER ("+z+")"
    for w,h,o in (("ROUND-FAVOURED",0,1),("FIELD-FAVOURED",1,0)):
        if min(d(W,o))>=3 and max(d(W,h))<2 and min(d(S,o))>=2 and max(d(S,h))<2 and max(d(I,h)+d(O,h))<3: return w
    return "NOT DECIDED"
print("WORDS: "+"; ".join(f"{m}: {word(i)}" for i,m in enumerate(MODE)))
print("error items, a0 free (SHO37's estimator / lead's):"); K=list(items("whole",0,False))
print(f"{'':44s}"+"".join(f"{z:>20s}" for z in SAM))
for k in K: print(f"   {k:41s}"+"".join(f"{items(z,0,False)[k]:12.2f} /{items(z,0,True)[k]:5.2f} " for z in SAM))
print("beside, no word: "+"; ".join(f"{k} {est[k]['A'][0]:+.2f} +- {est[k]['e'][0]:.2f} (n {est[k]['n']}, {est[k]['points']} pts)" for k in est if k not in SAM))
print("A with no blurring at all / without the gradient: "+"; ".join(f"{z} {Y[z]['no blur at all'][0]:+.2f} / {Y[z]['no gradient'][0]:+.2f}" for z in SAM))
sp=P("split"); q={"whole":(est["whole"]["A"],est["whole"]["e"]),**{k:(v["A"],v["e"]) for k,v in sp.items()}}; print("A10's rule (distance from 1/2, resampling only): "+"; ".join(f"{k} {(v[0][0]-.5)/v[1][0]:+.1f}" for k,v in q.items()))
s=[(v[0][0]-.5)/v[1][0] for v in q.values()]+[(L["whole"]["A"][0]-.5)/L["whole"]["e"][0]]; print("A10 word:","ROUND-FAVOURED" if max(s)<=-3 else "FIELD-FAVOURED" if min(s)>=3 else "NOT DECIDED")
