"""MSS2 blind: which star mass, label, brightness and rule for "lone" a run uses. MSS2_CFG picks the row."""
import os
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.abspath(os.path.join(H,"..","..","..","_external_data","mss2_blind"))
_d=np.load(os.path.join(OUT,"repaired.npz")); CFG=os.environ["MSS2_CFG"]; NP=int(os.environ.get("MSS2_NP","2"))
#            star mass  label    M_r      lone  hosts kept
T=dict(pub =("lm",     "q",     "absr0", "mag", None),    # as published, old rule
       main=("lm_new", "qn",    "absr",  0.5,   None),    # all repairs
       old =("lm_new", "qn",    "absr",  "mag", None),    # counted row: old rule for lone (and for companions)
       idx =("lm_new", "red_i", "absr",  0.5,   "has"),   # counted row: index label for every host
       f0  =("lm_new", "qn",    "absr",  0.5,   "f0"),    # counted row: flag 0 hosts only
       dex07=("lm_new","qn",    "absr",  0.7,   None),    # counted row of RBS1
       gr  =("lm_new", "gr85",  "absr",  0.5,   None),    # the lanes' row: g - r > 0.85 in place of the spectrum
       cat =("lm_new", "q",     "absr",  0.5,   None),    # reported: catalogue's own label for flag -1
       dex10=("lm_new","qn",    "absr",  1.0,   None),    # reported
       r1  =("lm",     "qn",    "absr0", "mag", None),    # label repaired alone
       r2  =("lm_cat", "q",     "absr0", "mag", None),    # star mass repaired alone (its colour: the catalogue's)
       r4  =("lm",     "q",     "absr0", 0.5,   None))    # rule for lone alone
m,l,b,RULE,h=T[CFG]; LM=_d[m]; ABSR=_d[b]; GR=_d["gr0" if b=="absr0" else "gr"]; Q=(GR>0.85) if l=="gr85" else _d[l].astype(bool)
LMW=LM; QW=_d["qn"].astype(bool) if l=="red_i" else Q; HOST=np.ones(len(LM),bool) if h is None else _d["has"] if h=="has" else _d["fl"]==0
SEED=0 if os.environ.get("MSS2_SEED0") else 7340000             # own seeds; 0 only to repeat the earlier published numbers
def near(j,i): return ABSR[j]<ABSR[i]+1 if RULE=="mag" else LM[j]>LM[i]-RULE       # breaks loneliness
def comp(j,i): return ABSR[j]>=ABSR[i]+1 if RULE=="mag" else LM[j]<=LM[i]-0.5      # may be a companion
