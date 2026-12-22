"""E5 task 1, second look: how few galaxies carry the preference? Leaves out UGC00731 alone, the 3 galaxies that pull most toward the action, and 3 from each side; a0 free. Then the five galaxies with the largest gas corrections."""
import e5_pref as P, json,os
F=P.F; b=json.load(open(P.OUT)); print("round better than action (-2 ln L), size of T")
for z in P.SM:
    e=b[f"base|free|{z}"]["each"]; s=sorted(e,key=lambda n:e[n]); print(z,"most toward round:",[(n,round(-e[n],1)) for n in s[:4]],"most toward action:",[(n,round(-e[n],1)) for n in s[::-1][:4]],"median",round(-float(P.np.median(list(e.values()))),2),"galaxies for round",sum(v<0 for v in e.values()),"of",len(e))
    for lab,out in (("less UGC00731",["UGC00731"]),("less 3 on the action's side",s[-3:]),("less 3 on each side",s[:3]+s[-3:]),("less CamB NGC3741 NGC6789 UGC04483 UGCA442",["CamB","NGC3741","NGC6789","UGC04483","UGCA442"])):
        r=P.row(z,gal=[n for n in P.A if n not in out]); print(f"   {lab:45s} {r['n']} gal {r['round_over_action']:+6.1f} +- {r['sd']:.1f}  size {r['size'][0]:+.2f} +- {r['size'][1]:.2f}",flush=True)
