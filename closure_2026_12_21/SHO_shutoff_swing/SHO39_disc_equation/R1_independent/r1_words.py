"""A13's words for the finalists on set B from each of my runs (data conditions; then the three ways to be FRAGILE)."""
import re
def rd(f):
    o={}; z=None
    for l in open(f"r1_{f}.out"):
        m=re.match(r"== (\S+):",l); z=m[1] if m else z
        m=re.match(r"  (\w+) +(a0 free|canonical|alternative) +over round +(\S+) =(\S+) err, w/o 3 best +([^,]+),.*over action +(\S+) =.*leftover (\S+)\+-(\S+) own (\S+)\+-(\S+)",l)
        if m: o[z,m[1],m[2]]=[float(x) for x in m.groups()[2:]]
    return o
def cond(o,q,t):
    c=o["clean",q,t]; bad=[]
    if min(c[0],c[3])<9: bad.append("gain")
    for z in ("inside65","beyond"):
        r=o[z,q,t]
        for n,(a,s) in (("common",r[4:6]),("own",r[6:8])):
            if abs(a)>2*s: bad.append(f"leftover {z} {n} {a:+.2f}+-{s:.2f}")
    return bad
for q in ("settle","hollow","ball"):
    for f in ("B","B_n2","B_ownT","B_ring","B_plus","B_q7","B_plus_q7","B_lin","B_lin_n2","B_lin_plus_q7"):
        o=rd(f); b=cond(o,q,"a0 free"); c=o["clean",q,"a0 free"]; fr=[]
        if c[1]<2: fr.append(f"gain {c[1]:.1f} errors")
        if c[2]<=0: fr.append("best three")
        fr+=[t+": "+", ".join(cond(o,q,t)) for t in ("canonical","alternative") if cond(o,q,t)]
        print(f"{q:7s}{f:14s} {c[0]:+6.1f}  "+("NOT FOUND ("+"; ".join(b)+")" if b else "FITS, NOT A THEORY"+(", FRAGILE ("+"; ".join(fr)+")" if fr else "")))
