"""Blind repeat, part E step 2: the record's grader (PD1 sparc(), redshift 0, truncation on) with the stored PRE, zero, and my T."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*4)); sys.dont_write_bytecode=True; S=sys.argv[1]
sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_05","FCG1_frame_convention_sparc_group_members")); import numpy as np, pd1_lib as L
N=len(L.GALS); Z=[dict(np.load(os.path.join(S,f"T_{i:03d}.npz"))) for i in range(N)]; P0=dict(L.PRE)
def tab(f,k,fix=()): return [np.array([np.interp(L.lU,L.lN,Z[i][f"{f}_{k}"][:,j]) for j in range(Z[i][f"{f}_{k}"].shape[1])]) if L.GALS[i]["name"] not in fix else P0[f][i] for i in range(N)]
for f in L.FOOTS:
    B=L.footing_bg(f); a0=L.A0[f]; t=L.share_table(B,a0,0.0)
    for nm,p in (("stored PRE",P0[f]),("PRE = 0",[0*x for x in P0[f]]),("peaks k=1",tab(f,1)),("peaks k=0",tab(f,0)),("k=1, stored PRE for UGC02953 and UGC06787",tab(f,1,("UGC02953","UGC06787")))):
        L.PRE={**L.PRE,f:p}; r=L.sparc(f,a0,t); print(f"{f:10s}{nm:44s} all rms {r['all']['rms']:.4f} mean {r['all']['mean']:+.4f} | massive rms {r['massive']['rms']:.4f} mean {r['massive']['mean']:+.4f}",flush=True)
