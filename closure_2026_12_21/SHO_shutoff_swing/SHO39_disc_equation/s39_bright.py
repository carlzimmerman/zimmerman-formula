"""SHO39, set A: is the inner deficit of discs seen nearly edge-on carried by the bright ones, as published for 1821 optical curves (Giovanelli and Haynes, astro-ph/0204414: starts near 70 degrees, strong in bright discs, absent in faint ones, outer slope unchanged)?"""
import os,sys,numpy as np, s39_fit as F, s39_ord as O, s39_vars as W
C=F.C; T=W.T; N=F.names("A"); L={}
import os; sys.path.insert(0,os.path.join(F.HERE,"..","SHO15_measured_kappa")); import sho15_core as c
for l in open(os.path.join(c.DATA,"SPARC_Lelli2016c.mrt")):
    w=l.split()
    if len(w)>=18 and w[1].isdigit():
        try: L[w[0]]=float(w[7])
        except ValueError: pass
deg=lambda n:np.degrees(F.NM[n]["inc"]); med=np.median([L[n] for n in N]); print(f"median 3.6 micron luminosity {med:.1f} e9 Lsun; galaxies above 65 degrees: {sum(deg(n)>65 for n in N)}, above 70: {sum(deg(n)>70 for n in N)}")
for lab,sel in (("above 65, bright half",lambda n:deg(n)>65 and L[n]>=med),("above 65, faint half",lambda n:deg(n)>65 and L[n]<med),("up to 65, bright half",lambda n:deg(n)<=65 and L[n]>=med),("up to 65, faint half",lambda n:deg(n)<=65 and L[n]<med),("above 70",lambda n:deg(n)>70),("up to 70",lambda n:deg(n)<=70)):
    for z in ("inside","beyond"):
        S=F.build([n for n in N if sel(n)],tabs=[T,O.ord_("10")],cut=F.ZONE[z])
        if len(S)<5: print(f"   {lab:24s} {z}: too few"); continue
        r=F.fit(S,la=F.LALT,A=[None,1.],q=None); q=F.fit(S,la=F.L0,A=[None,1.],q=None); a=F.fit(S,la=F.LALT,A=[0.,1.],q=None); print(f"   {lab:24s} {z:7s} A {r['val'][0]:+.2f} +- {r['err'][0]:.2f} (alt), {q['val'][0]:+.2f} +- {q['err'][0]:.2f} (canonical), gain over round {a['f']-r['f']:.0f} (alt), {r['n']} gal {r['pts']} pts")
