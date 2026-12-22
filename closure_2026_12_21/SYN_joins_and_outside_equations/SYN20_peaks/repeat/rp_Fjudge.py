"""Blind repeat, part F step 2: SHO39's judge() on my tables; and two known tables (the action's own field, and the settling rule) as a control of the use of judge()."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*4)); sys.dont_write_bytecode=True; S=sys.argv[1]
D=os.path.join(ROOT,"closure_2026_12_21","SHO_shutoff_swing","SHO39_disc_equation"); sys.path.insert(0,D); import numpy as np, s39_cand as K
def peaks(x): t=np.load(os.path.join(S,"F_"+x["n"]+".npy")); assert t.shape==x["T"].shape; return np.where(np.isfinite(t),t,x["T"])
for z in ("clean","all"):
    for nm,t in (("peaks k=1",peaks),("settling cloud (control)",K.FIN["settling cloud"])):
        r=K.judge(K.F.names("AB"),z,t); a,b=r["over_round"],r["over_action"]
        print(f"{z:6s}{nm:26s} n {r['n']} pts {r['pts']} | over round {a:+.1f} +- {abs(a/r['z_round']):.1f} (z {r['z_round']:+.2f}, without best three {r['round3']:+.1f}) | over action {b:+.1f} +- {abs(b/r['z_action']):.1f} (z {r['z_action']:+.2f}, {r['action3']:+.1f}) | gains in {r['better']} | size if free {r['size'][0]:+.2f} +- {r['size'][1]:.2f} | own {r['size_own']['mean']:+.2f} +- {r['size_own']['err']:.2f} | leftover T {r['left'][0]:+.2f} +- {r['left'][1]:.2f} | a0 {r['a0']:.2f} q {r['q']:.2f} | best {r['best']}",flush=True)
