"""Second reader, third look. Can the free share of the common flattening hide MOND's mark? The authors' sky() run once more on the real stars, on Newton skies and MOND skies, with something added to the shapes just before the fits (and to the common flattening, since that is made from the same stars):
 A: MOND's own mark (M-N of case cb) added to the real shapes, ring by ring; the common flattening raised by its mean. Does U rise by 1?
 B: an extra flattening of 0.026 in the middle ring ONLY (what is really too much there), none in the heart. Does the share then take a false piece out of the heart?"""
import os,sys,inspect,json; import numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../TID3_does_the_outside_pull_stretch_star_clusters"); sys.path.insert(0,D); sys.argv=["r3"]; os.chdir(D)
import tid3_common as T
s=inspect.getsource(T.sky); a="    def fit(O_, q, B, sets=ALL, only=None):"; assert s.count(a)==1
add='''    O=O.copy(); w0=W[k]; av=lambda z:float((np.nan_to_num(z[k])*w0).sum()/w0.sum())
    if WHAT=="A":
        d=M[CASE]-N
        for j,q_ in ((4,0),(5,1)): O[:,j]+=d[:,j]; U[:,q_]+=av(d[:,j])
    if WHAT=="B": O[:,5]+=.026; U[:,1]+=.026
'''
i=s.index("    res = dict(curve"); s=s[:i]+"    return dict(fit=fit(O,k,2,(CASE,)))\n"; s=s.replace(a,add+a); ns=dict(vars(T)); exec(s,ns)
for kind,seed,case,what in [("real",0,"cb",""),("real",0,"cb","A"),("real",0,"cr","A"),("real",0,"qb","A"),("cb",201,"cb",""),("cb",201,"cb","B"),("cb",202,"cb",""),("cb",202,"cb","B"),("cr",201,"cr",""),("cr",201,"cr","B"),("newton",201,"cb",""),("newton",201,"cb","B")]:
    ns["WHAT"]=what; ns["CASE"]=case; f=ns["sky"](kind,seed)["fit"][case]
    print("%-7s %3d case %s %-2s "%(kind,seed,case,what)+"  ".join("%s %+.2f"%(n,f[n][0])+(" (share %+.2f)"%f[n][2] if n.endswith("+") else "") for n in ("K","K+","B","B+","C","C+")),flush=True)
