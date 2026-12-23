"""SYN24, after the rules, decides nothing: other limits on one return time. python3 -B syn24_other_limits.py
Bullet Cluster: if the holder ties the cold part to ordinary matter, which there is mostly gas, then the share given back to the gas since the core passage is 1-exp(-t/tau).
Randall et al. 2008 (arXiv:0704.0261, section 3.2 and table 2): share of its mass the small cluster has lost 0.16 +- 0.07, if both clusters began with the same mass to light; t about 0.15 Gyr (Mastropietro and Burkert 2008, arXiv:0711.0967)."""
import math
for n in (1,2,3):
    f=.16+.07*n; print(f"Bullet, {n} error{'s' if n>1 else ''}: at most {f:.2f} given back -> tau at least "+", ".join(f"{t/-math.log(1-f):.2f} Gyr (t {t})" for t in (.12,.15,.2)))
off=25+2*29; print(f"offset of the mass from the galaxies, at most {off} kpc at 2 errors; gas now 102 kpc away: a pull towards the gas for a time t moves the middle of the mass by about 102 t/(2 tau) -> tau at least {.15*102/2/off:.2f} Gyr")
# young tidal dwarfs in own turns: CFG763's own objects, errors and line (chi2 within 3.84 of the best), with tau = k r/V at each dwarf's edge
import os
D=os.path.abspath(os.path.dirname(os.path.abspath(__file__))+"/../../../campaign_fresh_gravity/CFG763_formation_clock"); src=open(D+"/cfg763.py").read().split("TAUS =")[0].replace('open(os.path.join(HERE, f"cfg763{TAG}.out"), "w")','open(os.devnull,"w")').replace('print(s, flush=True)','pass'); g={"__file__":D+"/cfg763.py","__name__":"x"}; exec(compile(src,"cfg763","exec"),g)
for ft,a0 in g["C4"].A0.items():
    pre=[]
    for o in g["OBJ"]: law=(lambda M,R:g["v_law"](M,R,a0)) if o["Mhost"] is None else (lambda M,R,o=o:g["v_law"](M,R,a0,o["Mhost"],o["Dp"])); pre.append(g["pred_err"](g["v_newton"],o["M"],o["eM"],o["R"],o["eR"])+g["pred_err"](law,o["M"],o["eM"],o["R"],o["eR"]))
    def chi(x,own,low):
        q=0
        for o,(vn,en,vl,el) in zip(g["OBJ"],pre): t=max(o["t"]-o["et"],.05) if low else o["t"]; tau=x*o["t_orb"]/2/math.pi if own else x; f=1-math.exp(-t/tau); q+=(o["V"]-math.sqrt(vn**2+f*(vl**2-vn**2)))**2/(o["eV"]**2+(en+f*(el-en))**2)
        return q
    T=[10**(k/100) for k in range(-200,301)]; first=lambda own,low:next(x for x in T if chi(x,own,low)<=min(chi(y,own,low) for y in T)+3.84)
    print(f"{ft}: young tidal dwarfs, tau at least {first(0,1):.2f} Gyr (ages at the low end; CFG763's number) or {first(0,0):.2f} (ages as given); in own turns k at least {first(1,1):.1f} or {first(1,0):.1f}")
