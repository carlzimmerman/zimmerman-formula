"""HOD3B, after the vote, no vote: where do two calm parts meet at 900 km/s or more, and how deep is the push there? S 2, LETTER, seed 1. A copy of the program that also writes each such meeting. python3 -B hod3b_where.py -> hod3b_where.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from hod3b_lib import *; import numpy as np, subprocess, ctypes as C
D = BIG + "/where"; os.makedirs(D, exist_ok=True); h = open(BIG + "/meet.h").read(); a = "x->below+=fast;"; b = "if(w2<F2){"
assert h.count(b) == 1; h = h.replace(b, "if(LG_){if(fast){if(nF_<200000){LF_[3*nF_]=ym;LF_[3*nF_+1]=w2;LF_[3*nF_+2]=r[i];}nF_++;}else{nS_++;if(ym<=0)nS0_++;}}" + b).replace("#include <stdint.h>", "#include <stdint.h>\nstatic int LG_=1;static long nF_=0,nS_=0,nS0_=0;static double LF_[600000];")
open(D + "/meet.h", "w").write(h); open(D + "/shell.c", "w").write(open(BIG + "/shell.c").read() + "\nlong getf(double*o,long*s){long n=nF_;memcpy(o,LF_,(n<200000?n:200000)*24);s[0]=nS_;s[1]=nS0_;nF_=nS_=nS0_=0;return n;}\n")
subprocess.check_call(["/usr/bin/clang", "-O3", "-mcpu=native", "-w", "-shared", "-o", D + "/shell.so", D + "/shell.c"]); M.lib = C.CDLL(D + "/shell.so"); V2 = M.VK ** 2; L = []
def out(lab, K, stored):
    o = np.zeros(600000); s = (C.c_long * 2)(); M.lib.getf.restype = C.c_long; n = M.lib.getf(M.ptr(o), s); q = o[:3 * n].reshape(-1, 3); y, w = q[:, 0] / V2, np.sqrt(q[:, 1] / V2); p = np.percentile(np.sqrt(y), [50, 90, 99, 100])
    L.append(f"{lab}: same as the stored run {np.abs(K / stored - 1).max():.1e}; {n} meetings of two calm parts at 900 km/s or more; no push at all there: {np.mean(y <= 0):.3f}; root of the depth, km/s, median, 90, 99 per cent, largest {p[0]:.0f} {p[1]:.0f} {p[2]:.0f} {p[3]:.0f} (floor above 900 needs 636); radius, median {np.median(q[:, 2]):.0f} kpc; slower meetings {s[0]}, no push there {s[1] / max(s[0], 1):.3f}"); print(L[-1], flush=True)
for k in KD:
    for e in E3: K = M.cluster(k, "alt", e, **M.SETTING, s_v=2.)[0]; out(f"{k} {e}", K, np.load(name(k, "alt", e, "S2L_s1"))["K"])
t, Mt = GP.body(1)[:2]; K = M.cluster("XCOP", "alt", .4, table=t, Mt=Mt, Rb0=2000., R=GP.GRID, z=.02, **M.SETTING, s_v=2.)[0]; out("group 1 0.4", K, np.load(gname("S2L_s1", 1, "alt", .4))["K"])
L.append(END); open(HERE + "/hod3b_where.out", "w").write("\n".join(L) + "\n")
