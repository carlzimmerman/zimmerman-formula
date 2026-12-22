"""HFL5, after the fact (K6 and K7 were missed): would any word change if R were off by as much as the missed checks allow? python3 -B hfl5_after.py > hfl5_after.out
R scales with the stretch of a run, so each case multiplies the stretch of every run of one kind (N, LIT, B, U) by the factor printed by hfl5_k678.py. The words are the frozen ones, made by hfl5_shape.main() unchanged."""
import re,io,os,contextlib, hfl5_shape as H
K=open(os.path.join(H.HERE,"hfl5_k678.out")).read(); S=open(os.path.join(H.HERE,"hfl5_shape.out")).read(); full=dict(re.findall(r"^(\S+(?: canonical| alt)?)\s+R (\S+) \+-",S,re.M)); full={k.replace(" ","_"):float(v) for k,v in full.items()}
n160={k[0]:float(b)/float(a) for k,a,b in re.findall(r"K7 (\S+)\s+n160\s+R (\S+) -> (\S+)",K)}; n160["L"]=1.; half={0:{},1:{}}
for lab,a,b in re.findall(r"R of (\S+)\s+rounder half (\S+), flatter half (\S+)",K):
    k=lab.replace("_noreact",""); k="N" if k=="N_canonical" else k; half[0][k]=float(a)/full[k]; half[1][k]=float(b)/full[k]
load=H.load; JF=os.path.join(H.HERE,"hfl5_shape.json"); KEEP=open(JF,"rb").read()     # main() writes this file; it is put back at the end
def words(fac):
    def L(n):
        f,nu,i=load(n); p=n.split("_"); s=1. if p[0]=="D" else fac(p[0],p[1]); return f*s,nu,i
    H.load=L; o=io.StringIO()
    with contextlib.redirect_stdout(o): H.main()
    H.load=load; open(JF,"wb").write(KEEP); return {m[0].strip():(m[1],m[2]) for m in re.findall(r"^((?:canonical|alt).*?)\s+all red (\S+ \[\S+ \S+\]).*?errors: ([^|]*?) \|",o.getvalue(),re.M)}
base=words(lambda k,f:1.); ch=0
for nm,fac in (("twice the points",lambda k,f:n160[k[0]]),("R of the 8 rounder halos",lambda k,f:half[0]["N" if k=="N" else f"{k}_{f}"]),("R of the 8 flatter halos",lambda k,f:half[1]["N" if k=="N" else f"{k}_{f}"])):
    w=words(fac); print(nm)
    for k in base:
        if " D," in k: continue
        c=w[k][1]!=base[k][1]; ch+=c; print(f"  {k:40s} {base[k][0]} -> {w[k][0]}  {base[k][1]}"+(f" -> {w[k][1]}   CHANGES" if c else ""))
print("words that change:",ch)
