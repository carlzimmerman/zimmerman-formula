"""Very small lam: full patch with its falling kept; motion solved order by order; late orders fitted by 2 and 4 modes (w2/k2).
Rows with density x1e-12 take the matter away (flux kept by hand) so that only the push and gravity are left."""
from s1_table import *
import sys
for lam,E,L,th,f in (('1e-9','0.3',100,45,1),('1e-9','0.3',10,45,1),('1e-15','0.3',10,45,1),(0,'0.3',10,45,1),(0,'0.3',100,45,1),(0,'0.3',10,45,'1e-12'),(0,'0.3',10,80,'1e-12'),(0,10,1,45,'1e-12'),(0,1,10,60,'1e-12')):
    K=2*mp.pi/(mp.mpf(L)*kpc); p=P(E,th,lam=lam,rc=3e6*float(f),rs=1e6*float(f)); r1,r2,al=rule(p,K,E)
    for g in 'AB':
        b=series(g,p,K,nmax=32); n=24
        print(f'lam {lam} E {E} L {L} angle {th} density x{f} {g}: rule {s(r1+r2)} (lam part {s(r1)}); ratio b4/b2 {s(-b[4]/b[2]/K**2)}, b26/b24 {s(-b[n+2]/b[n]/K**2)}; fits', [[s(mp.re(x)/(K*c)**2) for x in prony(b,m,at)] for m,at in ((2,10),(4,4),(4,12))],flush=True)
