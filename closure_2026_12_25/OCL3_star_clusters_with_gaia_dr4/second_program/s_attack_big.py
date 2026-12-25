"""Attacks, all chosen AFTER the main reading (information only; no word rests on them)."""
from s_read import *
import s_tool as T
c0=clusters(); S0=stars(c0,True); c1=clusters(seen=True); S1=stars(c1,True)
def A_of(c,J,note=''):
    out=[]
    for a in T.A0: out.append(fitA(c,J,a)[0][0])
    S,eS,lw=slopes(c,J,25); print(f'{note:52s} n {len(c):4d} A {out[0]:.3f} / {out[1]:.3f} width {10**S[0]:.3f} slopes mass {S[1]:+.2f}+-{eS[0]:.2f} size {S[2]:+.2f}+-{eS[1]:.2f} dist {S[3]:+.2f}+-{eS[2]:.2f}',flush=True); return S,lw
print('spread (dex) of log mass, size, distance: FRESH',design(c0)[:,1:].std(0).round(3),'SEEN',design(c1)[:,1:].std(0).round(3))
# 2 big clusters: law and Newton lie closer; is the tool or the mass scale off there too?
for n,se in(('FRESH big',False),('SEEN big',True)):
    c=clusters(seen=se,big=True); s=stars(c,True)
    # at most 400 stars each, drawn evenly, to spare the machine
    s=s[s.groupby('id').cumcount(ascending=True)<10**9].sample(frac=1,random_state=1); s=s[s.groupby('id').cumcount()<400].sort_values('id',kind='stable').reset_index(drop=True)
    c,s,J,Z=prepare(c,s=s); A_of(c,J,n)
