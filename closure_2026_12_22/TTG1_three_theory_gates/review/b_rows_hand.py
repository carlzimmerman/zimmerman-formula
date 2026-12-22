#!/usr/bin/env python3
"""b_rows_hand.py -- reviewer B, PART 1 (blind). Law's extra pull ADDED to a normal cold halo: hand sizes (toy galaxies, a cluster, the Milky Way)."""
import numpy as np
G=6.6743e-11; Ms=1.989e30; kpc=3.0857e19; H0=2.184e-18
def law(gb,a0): return gb*(0.5+np.sqrt(0.25+a0/gb))
def nfw(r,M200,c):
    rho=3*H0**2/(8*np.pi*G); R=(3*M200*Ms/(4*np.pi*200*rho))**(1/3)/kpc; rs=R/c; m=lambda x:np.log(1+x)-x/(1+x)
    return G*M200*Ms*m(r/rs)/m(c)/(r*kpc)**2
for a0 in (9.3603e-11,1.1312e-10):
    print('a0',a0)
    for nm,Mb,M200,c,rr in (('dwarf 1e9',1e9,8e10,12,(3,6)),('mid 1e10',1.2e10,3e11,10,(8,15)),('big 1e11',1.0e11,2.5e12,8,(15,40)),('Milky Way 6.5e10',6.5e10,1.0e12,9,(15,20,25))):
        o=[]
        for r in rr:
            gb=G*Mb*Ms/(r*kpc)**2; g=law(gb,a0); h=nfw(r,M200*(1-0.156),c)
            o.append(f'r {r}: law alone V {np.sqrt(g*r*kpc)/1e3:.0f}, cold+ordinary V {np.sqrt((gb+h)*r*kpc)/1e3:.0f}, all three V {np.sqrt((g+h)*r*kpc)/1e3:.0f} km/s, pull over the law {np.log10((g+h)/g):+.2f} dex')
        print(' ',nm,'|',' | '.join(o))
    M5=6e14; R5=1.25e3
    for f in (1,0.5):
        r=np.array([0.5,1.0])*R5; gt=G*M5*Ms*np.array([0.5,1.0])**1.0/(r*kpc)**2; gb=0.14*gt; ex=law(gb,a0)-gb
        print(f'  cluster 6e14, cold x{f}: pull over the needed one at 0.5, 1 R500: ',np.round(np.log10((gb+f*(gt-gb)+ex)/gt),3),'dex')
