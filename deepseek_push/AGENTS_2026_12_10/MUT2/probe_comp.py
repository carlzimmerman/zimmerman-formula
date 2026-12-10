import os,sys,json,math
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import mut2_core as M, mut1_core as M1
P=M1.P
P("comp-profile probe for G13a (conserving, exact neutrality); information only")
tests=[dict(family="GA",w=0.6,rs=2.0,rc=4.0),dict(family="GA",w=0.6,rs=2.5,rc=4.0),
       dict(family="GA",w=0.6,rs=1.0,rc=4.0),dict(family="PL",p=0.0,q=3,rs=2.5,rc=4.0),
       dict(family="PL",p=0.0,q=3,rs=2.0,rc=3.0),dict(family="BS",rc0=0.05,rs=2.5,rc=4.0),
       dict(family="GA",w=0.2,rs=2.0,rc=4.0),dict(family="GA",w=1.0,rs=2.0,rc=4.0)]
for t in tests:
    for A in (0.5,1.0,1.5,2.0):
        ch=dict(t,A=A)
        g=dict(C="Q",F="simple",E="na",W=[0,0],s=1,X="comp",chg=ch,
               kin={"family":"lawF"},pot={"family":"none"},matter={"conformal":1.0,"disformal":0.0},
               charge=dict(sector="one_modulus",profile="comp",**t,A=A),scr=None)
        try:
            cc=M1.charge_card(g,"canonical")
        except Exception as e:
            P("  error",t,A,repr(e)); continue
        feas=A*cc["bmax"]<=1.0
        P("  %-42s A %.2f  Zout %+.2f/%+.2f  Zmid %+.2f/%+.2f  Bmax %.3g feas %s  G13 %s" % (
            str(t),A,cc["Z"]["h0672"],cc["Z"]["h0686"],cc["Zmid"]["h0672"],cc["Zmid"]["h0686"],
            cc["bmax"],feas,"PASS" if cc["g13_pass"] else "fail"))
