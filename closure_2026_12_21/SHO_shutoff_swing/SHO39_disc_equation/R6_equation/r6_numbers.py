"""R6: scales of equation H and of its relatives, from l = 2 kpc settled in t = 10 Gyr"""
import numpy as np
K=1.02271; t=10.; l=2.; D=l*l/4/t; print(f"D = {D:g} kpc^2/Gyr = {D*(3.0857e19)**2/3.15576e16:.2g} m^2/s")
for v,w in ((300,"galaxy through space"),(200,"dwarf round its host, or star round its galaxy"),(20,"star against its neighbours")): print(f"   moving at {v} km/s ({w}): extra field ahead dies over 2D/v = {2*D/(v*K)*1e3:.2g} pc")
print("   isolated Sun: law starts at sqrt(GM/a0) = %.3f pc"%(np.sqrt(1.32712e20/9.3603e-11)/3.0857e16))
for R in (10,30,100,1000): print(f"   mass that arrives now is felt at {R} kpc after R^2/(4D) = {R*R/4/D:.3g} Gyr; to do it in 10 Gyr D must be {R*R/4/t/D:.3g} times larger")
print(f"wave version: speed l/t = {l/t/K:.2g} km/s, a galaxy at 300 km/s is {300*K*t/l:.0f} times faster")
for R,V in ((2,60),(8,220),(20,120)): N=V*K*t/(2*np.pi*R); print(f"field fed by the moving matter: at {R} kpc, {V} km/s, {N:.0f} turns in 10 Gyr, sideways part {2*np.pi*N:.0f} times the radial one")
for a in (1,3,6,10): print(f"   disc age {a} Gyr: change-over at {l*np.sqrt(a/t):.2f} kpc (equation H) against the orbit rule, radius proportional to V x age")
