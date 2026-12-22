"""W1: survival tests of BRIEF section 6 rule 4 for the best rule: without its three best galaxies, without the mass-to-light gradient, at each footing's a0, and who carries it. python3 w1_break.py BASE RHO_W"""
import os,sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); a=sys.argv; sys.argv=[a[0],a[1]]; import w1_capview as Q; Y,np=Q.Y,Q.np
b,w=a[1],float(a[2]); tab=Q.make(w); N=Y.F.names("A"); r={}
def show(l,z,q): print(f"{l:34s} {z:13s} over round {q['gain']:+.1f}, over action {q['over_action']:+.1f}, size {q['size'][0]:+.2f} +- {q['size'][1]:.2f}, leftover T {q['left'][0]:+.2f} +- {q['left'][1]:.2f}, a0 {q['a0']:.2f}",flush=True)
for z in ("clean","clean inside","beyond"):
    r[z]=Y.one(z,tab,nb=200); show(f"{b}, ceiling {w:g}",z,r[z]); e=sorted(r[z]["each"].items(),key=lambda q:-q[1]); print("   best:",[(n,round(v,1)) for n,v in e[:6]]," worst:",[(n,round(v,1)) for n,v in e[-4:]]," better in",sum(v>0 for _,v in e),"of",len(e)); g=[n for n in N if n not in [n for n,_ in e[:3]]]; show("  without its three best",z,Y.one(z,tab,gal=g,nb=200)); show("  gradient 0",z,Y.one(z,tab,gam=0.,nb=200))
    for f,la in (("canonical",Y.F.L0),("alt",Y.F.LALT)): show("  a0 "+f,z,Y.one(z,tab,la=la,nb=200))
