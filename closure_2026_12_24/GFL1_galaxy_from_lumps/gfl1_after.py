"""GFL1, a look after the voting runs, no vote (DEPARTURES D4): the control with points of half the weight less the main control at the voting radii, by start and footing; and how the cold mass inside 155 kpc still changes.
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from gfl1 import *
for s in (2,3,4):
    if not os.path.exists(path("canonical",s,"nopush_half")): continue
    for f in FT: print(s,f," ".join("%+.3f"%a for a in dd(go(f,s,"nopush_half",False),f)-dd(go(f,s,"nopush",False),f)))
for f,r in (("canonical","nopush"),("canonical","main"),("alt","main")):
    for s in (2,3,4):
        o=go(f,s,r,False); i=o["r"].index(EDGE["canonical",MB]); t=[(z["t"],z["c"][i]) for z in o["hist"]+o["last"]]; print(f,r,s,"cold inside 155 kpc over now, at 8 11 12.8 Gyr:",[round(float(np.interp(a,*zip(*t))/t[-1][1]),2) for a in (8,11,12.8)],"spread of d at R in last 1 Gyr: %.3f"%np.ptp([dd(o,f,c=z["c"])[-1] for z in o["last"][-21:]]))
print(END)
