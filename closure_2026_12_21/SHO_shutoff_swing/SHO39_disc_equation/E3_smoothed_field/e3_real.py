"""set A only. python e3_real.py GROUP : solve the group's members in every set-A mass model and score them (log E3)"""
import e3_core as E, sys, time, numpy as np, s39_try as Y
GR=dict(fixed=[(f"E3_smooth_l{l}",E.fixed(l),f"l = {l} kpc") for l in (.1,.3,1.,3.)]+[("E3_quasilinear",E.fixed(0),"l = 0, control")],
 sides=[("E3_smooth4_l0.3",E.fixed(.3,4),"l = 0.3 kpc, kernel applied 4 times"),("E3_response_l0.3",E.fixed(.3,read=False),"l = 0.3 kpc, no action"),("E3_read_l0.3",E.fixed(.3,resp=False),"l = 0.3 kpc, no action")],
 sharp=[(f"E3_sharp_l{l}",E.fixed(l,a=1.5),f"l = {l} kpc, short-wave gain 1.5 chosen") for l in (.3,1.,3.)],
 pot=[(f"E3_pot_c{c}",E.local("pot",c),f"c = {c}, number") for c in (.1,.2,.3,.45)],
 mix=[(f"E3_mix_c{c}",E.local("mix",c),f"c = {c}, number") for c in (.05,.1,.2,.3)],
 grad=[(f"E3_grad_c{c}",E.local("grad",c),f"c = {c}, number") for c in (.1,.2)],
 rM=[(f"E3_rM_c{c}",E.local("rM",c),f"c = {c}, number") for c in (.1,.3)],
 low=[(f"E3_low_l{l}",E.local("low",l),f"l = {l} kpc below a0") for l in (.1,.3,1.)])
if __name__=="__main__":
    for n,e,c in GR[sys.argv[1]]:
        with np.errstate(all="ignore"): tab=Y.tables(n,e,procs=1)
        Y.score(n,tab,"E3 "+sys.argv[1],constants=c,log="E3"); sys.stdout.flush()
