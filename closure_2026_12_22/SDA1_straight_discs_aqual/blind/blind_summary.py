"""Collects raw/*.tsv into blind_pulls.tsv and prints the numerical-error table."""
import numpy as np, glob, os
def rd(t):
    fn="raw/%s.tsv"%t
    return {int(l.split()[0]):np.array(l.split()[1:],float).reshape(-1,3) for l in open(fn)} if os.path.exists(fn) else {}
n=np.linalg.norm; ang=lambda a,b:np.degrees(np.arccos(np.clip(a@b/n(a)/n(b),-1,1)))
R={t[4:-4]:rd(t[4:-4]) for t in sorted(glob.glob("raw/*.tsv"))}
grids=[t for t in R if t.startswith("g")]; Q64,Q96=R.get("int64s0",{}),R.get("int96s1",{})
pc=lambda v:"median %.3f, 16-84 %% %.3f to %.3f, min %.3f max %.3f (n %d)"%(np.median(v),*np.percentile(v,[16,84]),np.min(v),np.max(v),len(v))
if __name__=="__main__":
    b=R["g129r0"]
    print("QUMOND integral, two resolutions: |diff|/|pull| max %.4f median %.4f"%(lambda v:(max(v),np.median(v)))([n(Q64[j][0]-Q96[j][0])/n(Q96[j][0]) for j in Q96])) if Q96 else None
    Q=Q96 if len(Q96)==24 else Q64
    print("stress windows, g129r0: largest |diff|/|pull| %.4f"%max(n(b[j][1]-b[j][k])/n(b[j][1]) for j in b for k in (2,3)))
    for t in grids:
        g=R[t]; J=sorted(set(g)&set(b)); d=[n(g[j][2]-b[j][2])/n(b[j][2]) for j in J]; m=[n(g[j][2])/n(b[j][2]) for j in J]; q=[n(g[j][0])/n(Q[j][0]) for j in J if j in Q]
        print("%-9s n %2d AQUAL against g129r0: |vector diff| median %.4f 84%% %.4f max %.4f (disc %d); size ratio median %.4f | QUMOND grid/integral median %.4f, 16-84 %.4f %.4f"%(t,len(J),np.median(d),np.percentile(d,84),max(d),J[int(np.argmax(d))],np.median(m),np.median(q),*np.percentile(q,[16,84])))
    use=[t for t in ("g129r0","g129r1","g129r2") if len(R.get(t,{}))==24]
    f161,f97=R.get("g161r0",{}),R.get("g97r0",{})
    out=[];
    for j in sorted(b):
        v=np.array([R[t][j][2] for t in use]); A=v.mean(0); sc=np.sqrt(((v-A)**2).sum(1).sum()/max(len(v)-1,1)); q=Q[j][0]
        h=[2*np.arcsinh(6000)/(N-1) for N in (97,129,161)]
        ric=n(f161[j][2])+(n(f161[j][2])-n(b[j][2]))/((h[1]/h[2])**2-1) if j in f161 else np.nan
        out.append([j,n(A),n(q),n(A)/n(q),ang(A,q),A[0]/q[0],A[0],A[1],A[2],q[0],q[1],q[2],sc/n(A),ric,len(use),b[j][4][2]])
    out=np.array(out); hd="disc AQUAL_a0 QUMOND_a0 ratio angle_deg ratio_x Ax Ay Az Qx Qy Qz grid_scatter AQUAL_mesh_limit n_grids net_over_total_mass"
    with open("blind_pulls.tsv","w") as f:
        f.write("# pulls in a0 (9.3603e-11 m/s2); AQUAL = mean over n_grids orientations of a 129^3 grid, stress; QUMOND = integral; grid_scatter = 1 sigma vector scatter between orientations over the size\n"+"\t".join(hd.split())+"\n")
        for o in out: f.write("%d\t"%o[0]+"\t".join("%.6g"%c for c in o[1:])+"\n")
    np.set_printoptions(precision=4,suppress=True,linewidth=170)
    for o in out: print("%2d A %.5f Q %.5f ratio %.3f angle %5.2f ratio_x %6.3f |Qx|/Q %.2f scatter %.4f mesh-limit/A %.4f net %.2f"%(o[0],o[1],o[2],o[3],o[4],o[5],abs(o[9])/o[2],o[12],o[13]/o[1],o[15]))
    print("size ratio  ",pc(out[:,3])); print("angle deg   ",pc(out[:,4])); print("x ratio     ",pc(out[:,5]))
    print("x, sum Ax Qx / sum Qx^2 %.3f; near-empty far field left out (|net/total|>.1): size %s"%((out[:,6]*out[:,9]).sum()/(out[:,9]**2).sum(),pc(out[np.abs(out[:,15])>.1,3])))
