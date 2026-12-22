"""set A tables: quasi-linear member and the extra term at sK = +10 (the field is linear in sK). Run: python3 e1_tab.py NAME (Q, p75q0, p75q75)"""
import sys; from e1_lib import *; import s39_try as Y
EQ={"Q":lambda g,M,a0:g.qumond(M,a0),"p75q0":member(10.,.75,0.),"p75q75":member(10.,.75,.75)}
if __name__=="__main__": n=sys.argv[1]; Y.tables("E1_"+n,EQ[n],procs=1)
