"""SYN20, looked at after the frozen rows, decides nothing: the peaks law under SHO39's judge, set by set and with its robustness versions.
python3 -B syn20_after.py run <part> <parts> ; python3 -B syn20_after.py show -> syn20_after.out ($SYN20_SCRATCH/like.npz from syn20_discs.py build). A, B: SHO39's halves; X: galaxies without a stated beam, treated as in s39_x.py.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,numpy as np
from syn20_lib import HERE,REPO
SC=os.environ["SYN20_SCRATCH"]; arg=sys.argv[1:]; sys.argv=sys.argv[:1]; H=REPO+"/closure_2026_12_21/SHO_shutoff_swing/SHO39_disc_equation"; sys.path.insert(0,H)
V=[(st,z,la,.03,1,1) for st in ("A","B","X","AB") for z in ("clean","all") for la in ("free","can","alt")]+[(st,z,"free",.03,1,1) for st in ("B","AB") for z in ("clean inside","beyond")]+[(st,"clean","free",.03,2,1) for st in ("B","AB")]+[(st,"clean","free",0.,1,1) for st in ("B","AB")]+[(st,"clean","free",.03,1,0) for st in ("B","AB")]+[("AB","beyond",la,.03,1,1) for la in ("can","alt")]
nm=lambda k:SC+f"/after_{k:02d}.json"
if arg[0]=="run":
    import s39_cand as K, s39_fit as F; Z=np.load(SC+"/like.npz")
    B0=F.build
    for k in range(int(arg[1]),len(V),int(arg[2])):
        st,z,la,gam,noise,p=V[k]; F.build=B0 if st!="X" else (lambda *a,**q:B0(*a,**q,cls="X",blur=False))
        tab=lambda x:(lambda E:np.where(np.isfinite(E),E*np.log(10),x["T"]))(Z[f"{x['n']}|{p}"])
        json.dump(K.judge([n for n in F.names(st) if n+"|1" in Z.files],z,tab,dict(free=None,can=F.L0,alt=F.LALT)[la],gam,False,noise),open(nm(k),"w"),default=float)
        if noise==2:                                             # the second noise model replaces a method for good: restore by leaving
            os.execv(sys.executable,[sys.executable,"-B",os.path.abspath(__file__),"run",str(k+int(arg[2])),arg[2]]) if k+int(arg[2])<len(V) else sys.exit()
else:
    O=open(HERE+"/syn20_after.out","w"); w=lambda t:(print(t),print(t,file=O)); w(__doc__.split("\n")[0]); w("gain in 2 ln L of this law over the round relation, and over the action's own field")
    for k,(st,z,la,gam,noise,p) in enumerate(V):
        r=json.load(open(nm(k))); w(f"   {st:3s} {z:12s} a0 {la:4s}{' second noise model' if noise==2 else ''}{' no star gradient' if gam==0 else ''}{' POWER 0' if p==0 else ''}: over round {r['over_round']:+6.1f} = {r['z_round']:+.1f} errors ({r['round3']:+.1f} without its best three), gains in {r['better']}/{r['n']}; over action {r['over_action']:+6.1f} = {r['z_action']:+.1f} errors; size of its disc effect if free {r['size'][0]:+.2f} +- {r['size'][1]:.2f}; a0 {r['a0']:.2f}; best {', '.join(r['best'])}")
