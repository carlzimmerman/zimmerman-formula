#!/usr/bin/env python3
"""NWT31R step 3c: the KRR harness's counted neighbours (B2_ISO1), written as matrices WITHOUT the split at r_ta. The harness gives a neighbour inside the lens's r_ta its baryons only, as a point
('counted once', right for a law whose lump is shared); a rule in which every galaxy has its own lump needs all of them. Harness built read-only through NWT14's nwt14_response.py.
-> cache/nb_full.npz. nice -n 10 python3 -B nb_full.py     Information only; adopts nothing; footings never pooled."""
import os, sys, math
HERE0=os.path.dirname(os.path.abspath(__file__)); N14=os.path.join(HERE0,"..","NWT14_inverse_profile"); sys.dont_write_bytecode=True; sys.path.insert(0,N14)
from nwt14_response import *
src=open(os.path.join(N14,"nwt14_response.py")).read(); a=src.index("    RG, RMID, RS, UU"); b=src.index("    dall, dimf = 0.095"); import textwrap; exec(compile(textwrap.dedent(src[a:b]),"n14","exec"),globals())
nn=NCNT["B2_ISO1"]; print("neighbour masses lg M*",np.round(np.log10(MJ),2)); print("SC (Mpc)",np.round(SC[[0,-1]],3),len(SC))
dnb=0.095+0.5*NS["FIMF"]["central"]; NBF=[];
for ib in range(4):
    row=[]
    for j in range(len(MJ)):
        no=nn[ib][:,j]; row.append(esd((FP@no)[:,None]*CP[:1]+np.einsum("rsp,s->rp",FT,no)@dC,RN) if np.any(no) else np.zeros((15,n)))
    NBF.append(row)
cum=np.array([[np.cumsum(nn[ib][:,j]) for j in range(len(MJ))] for ib in range(4)]); mb=MJ*10**dnb
for ib in range(4): lg=BINS[ib]["lmG_med"]+0.095+BINS[ib]["fe"]*NS["FIMF"]["central"]; print(f"bin {ib+1} lens lg M_b {lg:.2f}: excess neighbour baryons / lens baryons inside "+", ".join(f"{r} Mpc {sum(cum[ib,j][min(np.searchsorted(SC,r),len(SC)-1)]*mb[j] for j in range(len(MJ)))/10**lg:+.2f}" for r in (.3,.5,1.,1.5,2.,3.)))
np.savez(os.path.join(HERE0,"cache","nb_full.npz"),NBF=np.array(NBF,np.float32),lgn=np.log10(MJ)+dnb,cum=cum,SC=SC,mb=mb)
