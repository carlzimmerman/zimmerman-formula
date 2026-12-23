"""LHL2 review: number against speed of the lost galaxies in the window W1. LHL1's own scoring, unchanged, over a table of t for 'one' (all kept) and 'main'."""
import sys,os; sys.dont_write_bytecode=True; H=os.path.dirname(os.path.abspath(__file__)); U=os.path.dirname(os.path.dirname(H)); sys.argv=['x']; sys.path[:0]=[U+'/LHL1_lost_halos_in_the_pairs']; import lhl1_pairs as Q
AL=(("main",.8821,.1078),("blindalpha",.861,.095)); 
for q in ('one','main','half'):
    for t in (-.25,-.1,0,.1,.19,.26,.49,.6,.77,.85,1,1.56):
        s=Q.score(q,t,AL); print(q,t,*[f+' %.2f'%Q.least(s,f,'kwh','T')[0] for f in ('canonical','alt')],flush=True)
    if q=='none': break
