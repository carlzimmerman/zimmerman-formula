"""AFTER THE READING, exploratory, no word rests on it. Where is the stream strong, where weak: by distance, stars used, halves of the sky."""
# after the reading: why is the stream weaker in the clusters OCL1 had not read (mostly farther)? One strength for both, in bins of distance, star number, share of faint light, and so on.
import sys; import os; LANE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,LANE)
from tid1_flow import *
c,m=flowload(); C=c.set_index('id'); A=flowasked('fore'); z=np.load(os.path.join(BIG,'flow_read.npz')); U=C.loc[z['id']]; G,E,n=z['G'],z['E'],z['n']; AA=A.loc[z['id']]; D=U.distance_50.values; r=np.nan_to_num(U.radial_velocity_error.values,nan=5.)/D; M=(U.age.values>8)&(D<2000); f=np.degrees(np.arccos(abs(np.cos(phi(U))))); x=(U.R/U.RJ).values
F=z['id']; q=1/(E[:,0]**2+.008**2)
def line(lab,k,**o): b,d=Stack(G[k],E[k],AA[k],r[k],**o).read(80); print('%-34s n %3d F %+.2f+-%.2f H %+.2f+-%.2f growth %+.1f | total info on F %.0f'%(lab,k.sum(),b[0],d[0],b[1],d[1],1e3*b[2] if len(b)>2 else np.nan,(q*AA.fll.values**2)[k].sum()))
for a,b in ((0,500),(500,800),(800,1100),(1100,1400),(1400,1700),(1700,2000),(2000,2500),(2500,3000)): line('distance %d-%d'%(a,b),(U.age.values>8)&(D>=a)&(D<b))
for a,b in ((20,40),(40,80),(80,160),(160,5000)): line('stars %d-%d'%(a,b),M&(n>=a)&(n<b))
s=U.seen.values
for a,b in ((0,800),(800,1000)): line('seen, distance %d-%d'%(a,b),M&s&(D>=a)&(D<b)); line('not seen, distance %d-%d'%(a,b),M&~s&(D>=a)&(D<b))
line('north side l 0-180',M&(U.l.values<180)); line('south side l 180-360',M&(U.l.values>=180))
line('inside the Sun circle',M&(U.r_galcen.values<8178) if 'r_galcen' in U else M&(np.cos(np.radians(U.l.values))>0)); line('outside',M&(np.cos(np.radians(U.l.values))<0))
