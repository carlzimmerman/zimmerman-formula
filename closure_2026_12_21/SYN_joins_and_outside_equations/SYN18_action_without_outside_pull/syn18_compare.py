"""SYN18: my numbers against the blind repeat's (repeat/blind.out). Line 3 per cent. -> syn18_compare.out"""
import sys,re,numpy as np
sys.dont_write_bytecode=True
from syn18_point import HERE,value,law_extra
O=open(HERE+"/syn18_compare.out","w"); BAD=0
def ck(ok,m):
    global BAD; BAD+=not ok; m=("PASS " if ok else "FAIL ")+m; print(m); print(m,file=O)
FU={k:np.load(f"{HERE}/func_{k}.npz")["F"] for k in ("Q1","A1")}; x=np.exp(np.arange(-8,7,2.))
Q=np.array([.768822,.765273,.755876,.731955,.676016,.584649,.571597,.595446]); A=np.array([.000559,.004117,.029643,.184035,.623004,.928145,.989726,.998526])      # blind.out, tasks 1 and 2
q=value("Q",FU["Q1"],x)/law_extra(x); a=value("A",FU["A1"],x); ck(abs(q/Q-1).max()<.03,f"form Q's function at eight pulls: largest difference {abs(q/Q-1).max():.1e}"); ck(abs(a/A-1).max()<.03,f"form A's function at eight pulls: largest difference {abs(a/A-1).max():.1e}")
B={.1:[-.06971,-.04348,-.01863,-.00422,.01108,.01367],1.:[-.05606,-.03509,-.01564,-.00360,.01036,.01312],10.:[-.02756,-.01787,-.00937,-.00253,.00826,.01158]}; RB=(.5,1,2,3,5,8)
t=open(HERE+"/syn18_disc_test.out").read(); RR=[float(v) for v in re.search(r"R/Rd\s+(.*)",t).group(1).split()]; w=0
for y,b in B.items(): v=[float(u) for u in re.search(rf"filter 1 y0=\s*{y:.2f} (.*)",t).group(1).split()]; w=max(w,max(abs(10**(2*(v[RR.index(r)]-c))-1) for r,c in zip(RB,b)))
ck(w<.03,f"ideal discs, 18 points, total pull: largest difference {w:.1e} (my table has three decimals)")
t=open(HERE+"/syn18_two.out").read(); w=0
for (y,H,D),c in {(.01,1,10):-3.263,(.01,10,30):-.756,(1,1,10):-4.858,(1,10,10):-7.195,(1,10,30):-1.141,(1,10,100):-.134}.items(): v=float(re.search(rf"\n\s+{y:.2f}\s+{H:.1f}\s+{D} \|\s+(\S+)",t).group(1)); w=max(w,abs(v-c))
ck(w<.03,f"change when a host is added, six cases: largest difference {w:.3f} percentage points"); f=[float(a) for a in re.findall(r"m/M =\s+\S+: (\S+) on m, ",t)]; w=max(abs(a-b) for a,b in zip(f,(1.00013,.99997,.99984))); ck(w<.03,f"two-body force over the formula: largest difference {w:.1e}")
a=[float(v) for v in re.findall(r"[-\d.]+\d",open(HERE+"/syn18_kz_simple.out").read().split("]: canonical",1)[1].split(";")[0])][:2]; b=open(HERE+"/repeat/blind_kz.out").read(); b=[float(v) for v in re.findall(r"extra vertical ([\d.]+)",b)[:2]]
ck(max(abs(x/y-1) for x,y in zip(a,b))<.03,f"the deciding row's number on a simple disc, extra pull toward the plane: mine {a[0]:.2f} / {a[1]:.2f}, blind {b[0]:.2f} / {b[1]:.2f} Msun/pc^2"); print("ALL PASS" if not BAD else f"{BAD} FAIL",file=O)
