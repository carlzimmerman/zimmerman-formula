"""SHO40: the words of FROZEN_CRITERIA.md, by the letter, from the stored numbers of the one run.   s40_words.py [SET to stand in for B, for the rehearsal: A]"""
import sys,os,json,io,contextlib,numpy as np, s40_core as C
sets=sys.argv[1] if len(sys.argv)>1 else "B"; C.guard(sets); from s40_test import st,words
J=lambda f:json.load(open(os.path.join(C.H,"parts",f)))
with contextlib.redirect_stdout(io.StringIO()): T1,T2=words(sets)
s=J(f"second_{sets}.json")["clean|a0 free"]; T3="REPEATED" if s["D"]>0 and s["G"]>0 else "NOT REPEATED"; print(f"T1 (tipped cloud against the settling rule, set {sets}): {T1}\nT2 (data conditions of A12, set {sets}): {T2}\nT3 (second fit, clean, a0 free: over settling {s['D']:+.1f}, over round {s['G']:+.1f}): {T3}")
if sets=="B":
    o=[J("t_X_0.json"),J("new.json")["clean|free"]]; e=np.concatenate([st(q,"round","tipped")["e"] for q in o]); d=np.concatenate([st(q,"settling","tipped")["e"] for q in o]); z=lambda v:v.sum()/(v.std()*np.sqrt(len(v))); g=e.sum()
    T4="SUPPORTS" if g>=9 and z(e)>=2 else "AGAINST" if g<=-9 and z(e)<=-2 else "UNDECIDED"; print(f"T4 (set X and the 33 new galaxies, {len(e)} galaxies, clean, a0 free: over round {g:+.1f} = {z(e):+.1f} errors, without best three {np.sort(e)[:-3].sum():+.1f}; over settling {d.sum():+.1f} = {z(d):+.1f} errors): {T4}")
W="FAILS" if T2.startswith("NOT") or T1=="LOSES" else "HOLDS AND BEATS THE SETTLING RULE" if T1=="BEATS" and T3=="REPEATED" else "HOLDS"; print("WORD OF THE LANE:",W+(", FRAGILE" if "FRAGILE" in T2 and W!="FAILS" else ""))
