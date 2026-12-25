"""WBM16: do q and H come back on average?  python3 -B wbm16_many.py same|poor|extra SEEDS...   prints case, seed, q, error, H, error, counting error, true q, true H (wbm16_count.py fake, many times)."""
import sys, io, contextlib, re, numpy as np
sys.path.insert(0,"."); a=[int(x) for x in sys.argv[2:]]; case=sys.argv[1]; sys.argv=["x"]; import wbm16_count as C
sk=C.skies(C.O2); C.skies=lambda w: sk
p3,p4=C.part3,C.part4; C.part3=lambda T,**k: p3(T,**dict(k,nb=250)); C.part4=lambda T,SK,old=None,**k: p4(T,SK,old,**dict(k,nb=250))
for s in a:
    b=io.StringIO()
    with contextlib.redirect_stdout(b): C.fake(s,case)
    t=b.getvalue(); q=re.search(r"q = ([\d.]+) \+- ([\d.]+)",t).groups(); h=re.search(r"H = ([\d.]+) \+- ([\d.]+) \(counting ([\d.]+)",t).groups(); tr=re.search(r"TRUE q ([\d.]+).*TRUE H ([\d.]+)",t).groups(); print(case,s,*q,*h,*tr,flush=True)
