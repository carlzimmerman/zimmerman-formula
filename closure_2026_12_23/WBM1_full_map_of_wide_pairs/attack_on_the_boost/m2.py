from mock import *
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(4)
    brk=lambda q,ab: (lambda a: np.where(a>ab,(a/ab)**-q,1.))
    C=[("e law 1.0->draw check",dict(elaw=TH)),("e Hwang22: 1.0@2k ->1.3@30k",dict(elaw=HW)),("e rounder wide: 1.7->0.9 (WBJ3 R)",dict(elaw=RD)),("e 1.7->1.2 (WBJ3 U)",dict(elaw=RU)),("e 1.3 everywhere",dict(elaw=E13)),("e 1.0->0.5",dict(elaw=R5)),("e 1.3->0.0 (extreme)",dict(elaw=R0)),
    ("a max 60->1000 kAU, a^-1.6",dict(amax=1000.)),("a max 1000, a^-2.6 beyond 10",dict(amax=1000.,ap=BK)),("a^-2.6 beyond 10, max 60",dict(ap=BK)),
    ("pm err x1.2",dict(inf=1.2)),("pm err x1.5",dict(inf=1.5)),("pm err x2",dict(inf=2.)),("pm err 1.5 G<13 only",dict(inf=IB)),("pm err 1.5 G>15 only",dict(inf=IF)),("no pm noise",dict(noise=0.)),("plx err x2",dict(plxn=2.)),("no plx noise",dict(plxn=0.)),
    ("triples 0.373",dict(trip=.373))]
    for s in("near","far"):
        b=run(P,s,{}); line(s+" base",b); 
        for n,k in C: line("  "+n,run(P,s,k),b)
