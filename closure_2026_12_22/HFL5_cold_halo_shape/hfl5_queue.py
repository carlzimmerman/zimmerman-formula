"""HFL5: the whole batch in one go: seeds until 16 halos are accepted, then every run of the criteria. python3 -B hfl5_queue.py main|brackets|k7 (each part leaves out what is there)"""
import sys,os,glob,numpy as np,hfl5_sim as S, hfl5_flat as FL
part=sys.argv[1]
def accepted():
    o=[]
    for k in range(1,200):
        f=os.path.join(S.C,f"D_{k}.npz")
        if not os.path.exists(f): S.runD(k)
        if bool(np.load(f)["ok"]): o.append(k)
        if len(o)==16: return o
A=accepted(); print("accepted halos",A,flush=True); six=A[:6]
def go(nm):
    if os.path.exists(os.path.join(S.C,nm+".npz")): return
    p=nm.split("_"); opt=tuple(p[3:]); q=a=None
    if "flat" in opt: q,a=FL.field(p[0],p[1]),FL.axis(p[2])
    S.rung(p[0],p[1],int(p[2]),opt,q,a)
if part=="main":
    for k in A: [go(f"{n}_{k}{o}") for n,o in (("N_canonical",""),("B_canonical",""),("B_alt",""),("U_canonical","_noreact"),("U_alt","_noreact"))]
    for k in six: go(f"U_canonical_{k}")                                          # as frozen, action = reaction: the galaxy does not stay in its halo (DEPARTURES 7)
if part=="brackets":
    for k in six: [go(f"{n}_{k}_{o}") for n,o in (("B_canonical","flat"),("U_canonical","noreact_flat"),("B_canonical","early"),("B_canonical","heavy"),("B_canonical","edge0.75"),("B_canonical","edge1.33"),("U_canonical","noreact_early"),("U_canonical","noreact_heavy"),("U_canonical","noreact_lump0.5"),("U_canonical","noreact_nolimit"))]
if part=="k7":
    for k in A[:3]:
        if not os.path.exists(os.path.join(S.C,f"D_{k}_n160.npz")): S.runD(k,160,"_n160")
        [go(f"{n}_{k}_{o}") for n,e in (("B_canonical",""),("U_canonical","noreact_"),("N_canonical","")) for o in (e+"dt0.5",e+"eps0.5",e+"n160")]
